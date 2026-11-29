#include "barnes-hut/thread.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <threads.h>

#include "barnes-hut/def.h"
#include "barnes-hut/octree.h"
#include "barnes-hut/options.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/rng.h"
#include "barnes-hut/types.h"

static constexpr size_t thread_pool_alignment = 4096;
static constexpr size_t pool_mask = thread_pool_alignment - 1;

static void thread_pool_run(struct thread_pool *pool, enum thread_state task);
static void thread_pool_wait_done(struct thread_pool *pool);
static void thread_pool_notify_done(struct thread_pool *pool);

struct batch {
	struct particle *start;
	struct particle *end;
};

static bool thread_pool_next_batch(struct thread_pool *pool,
	struct particle particles[], struct batch *batch);
static bool thread_pool_next_subtree(struct thread_pool *pool,
	uint8_t *sub_tree);

/* Worker thread */

static error_t thread_pool_worker_main(void *arg);
static void thread_pool_worker_build(struct thread_pool_worker *worker,
	struct particle particles[], struct octant *root, scalar_t len);
static void thread_pool_worker_recenter(struct thread_pool_worker *worker,
	struct octant *root);
static void thread_pool_worker_simulate(struct thread_pool_worker *worker,
	size_t len, struct particle particles[static len], struct octant *root);
static void thread_pool_worker_exit(struct thread_pool_worker *worker);

/* Notify */

static error_t thread_notify_init(struct thread_notify *notify);
static void thread_notify_wait(struct thread_notify *notify, int expected);
static void thread_notify_wake_one(struct thread_notify *notify);
static void thread_notify_wake_all(struct thread_notify *notify);

/* Utility */

struct thread_ctx {
	struct thread_pool *pool;
	unsigned idx;
};

static inline size_t thread_pool_step_size(size_t total_size,
	size_t worker_count);
static inline void *thread_ctx_compose(struct thread_pool *pool, unsigned idx);
static inline struct thread_ctx thread_ctx_decompose(void *ctx);

/* Progress printing */

#ifdef OPTION_PRINT_PROGRESS
struct progress_bar {
	size_t step, local_progress;
};
#else
struct progress_bar {
	char _;
};
#endif /* OPTION_PRINT_PROGRESS */

static void progress_bar_reset(void);
static struct progress_bar progress_bar_init(void);
static void progress_bar_destroy(struct progress_bar *bar);
static void progress_bar_print(struct progress_bar *bar,
	const struct thread_pool_worker *worker);

extern struct thread_pool *
thread_pool_init(struct particle particles[static particle_count],
	size_t threads)
{
	unsigned error_thread = 0;
	error_t error;

	/* Calculate the (dynamic) thread pool memory size. */
	size_t thread_pool_size = sizeof(struct thread_pool) +
		(threads * sizeof(struct thread_pool_worker *));

	thread_pool_size = (thread_pool_size <= thread_pool_alignment)
		? thread_pool_alignment
		: (thread_pool_size / thread_pool_alignment) * thread_pool_alignment;

	struct thread_pool *pool = aligned_alloc(thread_pool_alignment,
		thread_pool_size);
	if (pool == nullptr)
		return nullptr;

	/* Initialize the pool constants. */
	pool->particles = particles;
	pool->step_task_size = thread_pool_step_size(particle_count, threads);
	pool->worker_count = threads;

	/* Initialize the main thread worker. */
	pool->main_worker.pool = pool;
	pool->main_worker.thread = thrd_current();
	pool->main_worker.is_ready = false;
	pool->main_worker.state = THREAD_IDLE;
	pool->running_count = (uint32_t)(threads - 1);

	/* Initialize the NUMA task distribution nodes. */
	const size_t particles_per_node = particle_count / numa_node_count;
	const size_t remainder = particle_count -
		(particles_per_node * numa_node_count);
	pool->task_nodes[0] = (struct thread_pool_task_node) {
		.work_idx = 0,
		.start = 0,
		.end = particles_per_node + remainder,
	};

	for (unsigned i = 1; i < numa_node_count; i++) {
		const size_t start = pool->task_nodes[i - 1].end;
		pool->task_nodes[i] = (struct thread_pool_task_node) {
			.work_idx = 0,
			.start = start,
			.end = start + particles_per_node,
		};
	}

	memset(&pool->workers, 0, sizeof(struct thread_pool_worker *) * threads);
	pool->workers[0] = &pool->main_worker;

	/* Create all worker threads. */
	for (unsigned i = 1; i < threads; i++) {
		error = thrd_create(&pool->workers[i]->thread, thread_pool_worker_main,
			thread_ctx_compose(pool, i));
		if (error) {
			error_thread = i;
			goto error_destroy_threads;
		}
	}

	/* Wait until all worker threads have initialized their state. */
	thread_pool_wait_done(pool);

	return pool;

error_destroy_threads:
	for (unsigned i = 1; i < error_thread; i++) {
		while (atomic_load(&pool->workers[i], acquire) == nullptr)
			cpu_relax();
		thread_pool_worker_exit(pool->workers[i]);
		thrd_join(pool->workers[i]->thread, &error);
	}

error_destroy_pool:
	free_aligned_sized(pool, thread_pool_alignment, thread_pool_size);
	return nullptr;
}

extern void
thread_pool_destroy(struct thread_pool *pool)
{
	error_t error;

	for (unsigned i = 1; i < pool->worker_count; i++) {
		thread_pool_worker_exit(pool->workers[i]);
		thrd_join(pool->workers[i]->thread, &error);
	}

	// free worker pool memoy
	/*
	 * TODO:
	 * - join all worker threads
	 * - propagate any errors?
	 */
}

// FIXME: need to pin the main thread somewhere ..

extern scalar_t
thread_pool_build(struct thread_pool *pool,
	const struct particle particles[static particle_count], scalar_t radius)
{
	struct octant *root = octant_tree_init(particles, radius);
	const scalar_t len = radius * 2.0;

	for (unsigned i = 0; i < pool->worker_count; i++)
		pool->workers[i]->len = len;

	pool->task_nodes[0].work_idx = 1; // FIXME: atomic store?
	thread_pool_run(pool, THREAD_BUILD);

	for (unsigned i = 0; i < pool->worker_count; i++)
		if (pool->workers[i]->error != 0)
			return FP_NAN; // FIXME: return int/error

	// FIXME: (parallel?) update center?
	pool->work_idx = 0;
	thread_pool_run(pool, THREAD_RECENTER);

	/* Recenter the uppermost level. */
	(void)octant_recenter(root);
}

static void
thread_pool_run(struct thread_pool *pool, enum thread_state task)
{
	// set run count
	// for each worker: set task and wake
}

static void
thread_pool_wait_done(struct thread_pool *pool)
{
	int running_count;

	while (true) {
		running_count = atomic_load_explicit(&pool->running_count,
			memory_order_acquire);
		if (running_count == 0)
			return;

		futex_wait(&pool->running_count, running_count);
	}
}

static void
thread_pool_notify_done(struct thread_pool *pool)
{
	const int running_count = atomic_fetch_sub_explicit(
								  &pool->running_count.state, 1,
								  memory_order_release) -
		1;
	assert(running_count >= 0, "...");
	if (running_count == 0)
		thread_notify_wake_one(&pool->running_count);
}

static bool
thread_pool_next_batch(struct thread_pool *pool, struct particle particles[],
	struct batch *batch)
{
	const size_t task_size = pool->step_task_size;
	const size_t start = atomic_fetch_add_explicit(&pool->work_idx, task_size,
		memory_order_relaxed);

	if (start > particle_count)
		return false;

	const size_t end = (start + task_size < particle_count) ? start + task_size
															: particle_count;

	*batch = (struct batch) {
		.start = particles + start,
		.end = particles + end,
	};

	return true;
}

static bool
thread_pool_next_subtree(struct thread_pool *pool, uint8_t *sub_tree)
{
	const size_t next = atomic_fetch_add_explicit(&pool->work_idx, 1,
		memory_order_relaxed);
	if (next >= octant_children * octant_children)
		return false;

	*sub_tree = (uint8_t)next;

	return true;
}

/* Worker thread */

static error_t
thread_pool_worker_main(void *arg)
{
	struct thread_ctx ctx = thread_ctx_decompose(arg);
	struct thread_pool *pool = ctx.pool;
	unsigned idx = ctx.idx;

	struct thread_pool_worker worker;

	error_t error = thread_notify_init(&worker.state);
	if (error)
		goto out;

	worker.pool = pool;
	worker.state = THREAD_IDLE;
	worker.is_ready = false;

	/* Register the initialized worker with the pool. */
	struct thread_pool_worker *atomic *ptr = &pool->workers[idx];
	atomic_store(&pool->workers[idx], &worker, memory_order_release);
	pool->workers[idx] = &worker;
	thread_pool_notify_done(pool);

	// atomic release-store
	// futex_wake_one

	// then loop forever, waiting for tasks
	while (true) {
		const int state = atomic_load_explicit(&worker.state.state,
			memory_order_acquire);
		if (state == THREAD_IDLE) {
			thread_notify_wait(&worker.state, THREAD_IDLE);
			continue;
		} else if (state == THREAD_EXIT)
			break;

		assert(worker.is_ready, "");
		if (state == THREAD_RANDOMIZE)
			;
		else if (state == THREAD_SORT)
			;
		else if (state == THREAD_BUILD)
			// publish the "local" extent!
			thread_pool_worker_build(&worker, worker.particles, worker.root,
				worker.len);
		else if (state == THREAD_SIMULATE)
			;
		else
			__builtin_unreachable();
	}

out:
	thread_pool_notify_done(pool);
	return (error);
}

static void
thread_pool_worker_randomize(struct thread_pool_worker *worker, size_t len,
	struct particle particles[static len], scalar_t radius)
{
	struct rng_state rng;

	rng_seed(&rng, options->seed + worker->id);
	for (size_t i = 0; i < len; i++)
		particle_randomize(&particles[i], radius, options->mass, options->flat,
			&rng);
}

static void
thread_pool_worker_build(struct thread_pool_worker *worker,
	struct particle particles[], struct octant *root, scalar_t len)
{
	struct progress_bar progress = progress_bar_init();

	struct batch batch;
	while (thread_pool_next_batch(worker->pool, particles, &batch)) {
		struct particle *particle;
		for (particle = batch.start; particle < batch.end; particle++) {
			octant_insert_threadsafe(root, &particle->pm, len, nullptr);
			progress_bar_print(&progress, worker);
		}
	}

	progress_bar_destroy(&progress);
}

static void
thread_pool_worker_recenter(struct thread_pool_worker *worker,
	struct octant *root)
{
	uint8_t sub_tree;
	while (thread_pool_next_subtree(worker->pool, &sub_tree))
		octant_recenter_subtree(root, sub_tree);
}

static void
thread_pool_worker_simulate(struct thread_pool_worker *worker, size_t len,
	struct particle particles[static len], struct octant *root)
{
	struct progress_bar progress = progress_bar_init();

	struct batch batch;
	while (thread_pool_next_batch(worker->pool, particles, &batch)) { }

	progress_bar_destroy(&progress);
}

static void
thread_pool_worker_exit(struct thread_pool_worker *worker)
{
	atomic_store_explicit(&worker->state, THREAD_EXIT, memory_order_release);
	futex_wake(&worker->state, 1);
}

/* Notify */

static error_t
thread_notify_init(struct thread_notify *notify)
{
	error_t error;

	if ((error = cnd_init(&notify->cnd)))
		return error;

	if ((error = mtx_init(&notify->mtx, mtx_plain))) {
		cnd_destroy(&notify->cnd);
		return error;
	}

	return 0;
}

static void
thread_notify_wait(struct thread_notify *notify, int expected)
{
	if (atomic_load_explicit(&notify->state, memory_order_relaxed) != expected)
		return;

	mtx_lock(&notify->mtx);
	if (atomic_load_explicit(&notify->state, memory_order_relaxed) == expected)
		cnd_wait(&notify->cnd, &notify->mtx);
	mtx_unlock(&notify->mtx);
}

static void
thread_notify_wake_one(struct thread_notify *notify)
{
	mtx_lock(&notify->mtx);
	cnd_signal(&notify->cnd);
	mtx_unlock(&notify->mtx);
}

static void
thread_notify_wake_all(struct thread_notify *notify)
{
	mtx_lock(&notify->mtx);
	cnd_broadcast(&notify->cnd);
	mtx_unlock(&notify->mtx);
}

/* Utility */

static inline size_t
thread_pool_step_size(size_t total_size, size_t worker_count)
{
	static constexpr size_t min_count = 4096;
	static constexpr size_t tasks_per_worker = 128;

	const size_t count_per_worker = total_size /
		(worker_count * tasks_per_worker);

	if (count_per_worker < min_count)
		return (min_count);
	else
		count_per_worker;
}

static inline void *
thread_ctx_compose(struct thread_pool *pool, unsigned idx)
{
	// assert(idx < thread_pool_alignment);
	uintptr_t composed = (uintptr_t)pool;
	composed |= (uintptr_t)idx;

	return (void *)composed;
}

static inline struct thread_ctx
thread_ctx_decompose(void *ctx)
{
	uintptr_t addr = (uintptr_t)ctx;
	struct thread_ctx thread_ctx = {
		.pool = (struct thread_pool *)(addr & ~pool_mask),
		.idx = (unsigned)(addr & pool_mask),
	};

	return thread_ctx;
}

/* Progress */

#ifdef OPTION_PRINT_PROGRESS
static atomic size_t global_progress = 0;
#endif /* OPTION_PRINT_PROGRESS */

static void
progress_bar_reset(void)
{
#ifdef OPTION_PRINT_PROGRESS
	atomic_store_explicit(&global_progress, 0);
#endif /* OPTION_PRINT_PROGRESS */
}

static struct progress_bar
progress_bar_init(void)
{
#ifdef OPTION_PRINT_PROGRESS
	const size_t steps = (particle_count / 10'000 == 0)
		? 1
		: particle_count / 10'000;
	return (struct progress_bar) {
		.step = step,
		.local_progress = 0,
	};
#else
	return (struct progress_bar) { };
#endif /* OPTION_PRINT_PROGRESS */
}

static void
progress_bar_destroy(struct progress_bar *bar)
{
#ifdef OPTION_PRINT_PROGRESS
	if (options->verbose && bar->local_progress != 0)
		atomic_fetch_add_explicit(&global_progress, bar->local_progress,
			memory_order_relaxed);
#else
	(void)bar;
#endif /* OPTION_PRINT_PROGRESS */
}

static void
progress_bar_print(struct progress_bar *bar,
	const struct thread_pool_worker *worker)
{
#ifdef OPTION_PRINT_PROGRESS
	if (!options->verbose)
		return;

	bar->local_progress += 1;
	if (bar->local_progress < bar->step)
		return;

	atomic_fetch_add_explicit(bar->global_progress, bar->local_progress,
		memory_order_relaxed);
	bar->local_progress = 0;

	if (worker->idx != 0)
		return;

	static constexpr char fill = '#'; // '█'
#else
	(void)bar;
	(void)worker;
#endif /* OPTION_PRINT_PROGRESS */
}
