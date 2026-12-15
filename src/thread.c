#include "barnes-hut/thread.h"

#include <errno.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <tgmath.h>
#include <threads.h>
#include <unistd.h>

#include "barnes-hut/def.h"
#include "barnes-hut/futex.h"
#include "barnes-hut/numa.h"
#include "barnes-hut/octree.h"
#include "barnes-hut/options.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/rng.h"
#include "barnes-hut/types.h"

enum thread_state : uint32_t {
	THREAD_IDLE = 0,
	THREAD_EXIT = 1,
};

enum thread_task : uint32_t {
	THREAD_TASK_RANDOMIZE = 2,
	THREAD_TASK_SORT = 3,
	THREAD_TASK_BUILD = 4,
	THREAD_TASK_RECENTER = 5,
	THREAD_TASK_SIMULATE = 6,
};

static constexpr size_t thread_pool_alignment = 4096;
static constexpr size_t pool_mask = thread_pool_alignment - 1;

static void thread_pool_run(struct thread_pool *pool, enum thread_task task);
static void thread_pool_wait_done(struct thread_pool *pool);
static void thread_pool_notify_done(struct thread_pool *pool);

struct batch {
	struct particle *start;
	struct particle *end;
};

static bool thread_pool_next_batch(struct thread_pool *pool,
	struct batch *batch);
static bool thread_pool_next_subtree(struct thread_pool *pool,
	uint8_t *sub_tree);

/* Worker thread */

static void thread_pool_worker_init(struct thread_pool_worker *worker,
	struct thread_pool *pool, unsigned idx);
static error_t thread_pool_worker_main(void *arg);
static error_t thread_pool_worker_run(struct thread_pool_worker *worker,
	enum thread_task task);
static void thread_pool_worker_randomize(struct thread_pool_worker *worker,
	size_t len, struct particle particles[static len], scalar_t radius);
static error_t thread_pool_worker_build(struct thread_pool_worker *worker,
	struct octant *root, scalar_t radius);
static void thread_pool_worker_recenter(struct thread_pool_worker *worker,
	struct octant *root);
static scalar_t thread_pool_worker_simulate(struct thread_pool_worker *worker,
	struct octant *root, scalar_t radius);
static void thread_pool_worker_exit(struct thread_pool_worker *worker);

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
	size_t threads, scalar_t radius)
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
	thread_pool_worker_init(&pool->main_worker, pool, 0);
	pool->running_count = (uint32_t)(threads - 1);
	pool->radius = radius;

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
		while (atomic_load(&pool->workers[i], acquire) == nullptr) {
			sleep(1);
			cpu_relax();
		}

		thread_pool_worker_exit(pool->workers[i]);
		thrd_join(pool->workers[i]->thread, &error);
	}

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

extern void
thread_pool_randomize(struct thread_pool *pool)
{
	thread_pool_run(pool, THREAD_TASK_RANDOMIZE);
}

extern error_t
thread_pool_build(struct thread_pool *pool,
	const struct particle particles[static particle_count], scalar_t radius)
{
	progress_bar_reset();

	/* Set the relevant pool state *before* starting the workers. */
	if ((pool->root = octant_tree_init(particles)) == nullptr)
		return ENOMEM;
	pool->radius = radius;
	pool->task_nodes[0].work_idx = 1;

	/* Signal each worker to start building. */
	thread_pool_run(pool, THREAD_TASK_BUILD);

	/* Check for worker errors during build. */
	error_t error;
	for (unsigned i = 0; i < pool->worker_count; i++)
		if ((error = pool->workers[i]->error) != 0)
			return error;

	/* Reset the work index and signal threads to recenter distinct subtrees */
	pool->task_nodes[0].work_idx = 0;
	thread_pool_run(pool, THREAD_TASK_RECENTER);

	/* Recenter the uppermost levels. */
	(void)octant_recenter(pool->root);

	return 0;
}

extern scalar_t
thread_pool_simulate(struct thread_pool *pool)
{
	progress_bar_reset();

	pool->task_nodes[0].work_idx = 0;

	/* Signal each worker to start simulation. */
	thread_pool_run(pool, THREAD_TASK_SIMULATE);

	/* Calculate the new maximum extent of the universe. */
	scalar_t max_dist_sq = 0.0;
	for (unsigned i = 0; i < pool->worker_count; i++)
		if (pool->workers[i]->max_dist_sq > max_dist_sq)
			max_dist_sq = pool->workers[i]->max_dist_sq;

	const scalar_t max_dist = sqrt(max_dist_sq);
	return max_dist / 2.0;
}

static void
thread_pool_run(struct thread_pool *pool, enum thread_task task)
{
	/* Set the running count. */
	atomic_store(&pool->running_count, pool->worker_count - 1, relaxed);
	/* Notify each worker thread to begin working on the given task. */
	for (unsigned i = 1; i < pool->worker_count; i++) {
		atomic_store(&pool->workers[i]->state, (uint32_t)task, release);
		futex_wake(&pool->workers[i]->state, 1);
	}

	/* Run the given task on the main worker thread. */
	thread_pool_worker_run(&pool->main_worker, task);
	/* Wait until all workers are done. */
	thread_pool_wait_done(pool);
}

static void
thread_pool_wait_done(struct thread_pool *pool)
{
	int running_count;

	while (true) {
		if ((running_count = atomic_load(&pool->running_count, acquire)) == 0)
			return;

		futex_wait(&pool->running_count, running_count);
	}
}

static void
thread_pool_notify_done(struct thread_pool *pool)
{
	const int running_count = atomic_fetch_sub(&pool->running_count, 1,
		release);
	assert(running_count >= 1, "...");
	if (running_count - 1 == 0)
		futex_wake(&pool->running_count, 1);
}

static bool
thread_pool_next_batch(struct thread_pool *pool, struct batch *batch)
{
	const size_t task_size = pool->step_task_size;
	const size_t start = atomic_fetch_add(
		&pool->task_nodes[numa_node_id].work_idx, task_size, relaxed);

	if (start > particle_count)
		return false;

	const size_t end = (start + task_size < particle_count)
		? start + task_size //
		: particle_count;

	*batch = (struct batch) {
		.start = pool->particles + start,
		.end = pool->particles + end,
	};

	return true;
}

static bool
thread_pool_next_subtree(struct thread_pool *pool, uint8_t *sub_tree)
{
	struct thread_pool_task_node *node = &pool->task_nodes[numa_node_id];
	const size_t next = atomic_fetch_add(&node->work_idx, 1, relaxed);

	// FIXME: currently allows for nodes*64 subtrees
	if (next >= octant_children * octant_children)
		return false;

	*sub_tree = (uint8_t)next;

	return true;
}

/* Worker thread */

static void
thread_pool_worker_init(struct thread_pool_worker *worker,
	struct thread_pool *pool, unsigned idx)
{
	const size_t worker_count = pool->worker_count;
	const size_t particles_per_worker = (particle_count + worker_count - 1) /
		worker_count;
	const size_t total_ceil = particles_per_worker * worker_count;
	const size_t remaining = (total_ceil <= particle_count)
		? particle_count - total_ceil
		: 0;

	const size_t worker_idx = (idx != 0)
		? (idx * particles_per_worker) + remaining
		: 0;

	size_t len;
	if (worker_idx == 0)
		len = particles_per_worker + remaining;
	else if (worker_idx < particle_count)
		len = particles_per_worker;
	else
		len = 0;

	worker->pool = pool;
	worker->thread = thrd_current();
	worker->idx = idx;
	worker->state = THREAD_IDLE;
	worker->particles = (worker_idx < particle_count)
		? pool->particles + worker_idx
		: pool->particles;
	worker->particle_count = len;
	worker->max_dist_sq = 0.0;
	worker->error = 0;
}

static error_t
thread_pool_worker_main(void *arg)
{
	struct thread_ctx ctx = thread_ctx_decompose(arg);
	struct thread_pool *pool = ctx.pool;
	unsigned idx = ctx.idx;

	struct thread_pool_worker worker;
	thread_pool_worker_init(&worker, pool, idx);

	/* Register the initialized worker with the pool. */
	atomic_store(&pool->workers[idx], &worker, release);
	thread_pool_notify_done(pool);

	/* Loop & receive new tasks, sleeping in between. */
	error_t error = 0;
	while (true) {
		const uint32_t state = atomic_load(&worker.state, acquire);
		if (state == THREAD_IDLE) {
			futex_wait(&worker.state, THREAD_IDLE);
			continue;
		} else if (state == THREAD_EXIT)
			break;

		const enum thread_task task = (enum thread_task)state;
		if ((error = thread_pool_worker_run(&worker, task)))
			break;
	}

	thread_pool_notify_done(pool);
	return (error);
}

static error_t
thread_pool_worker_run(struct thread_pool_worker *worker, enum thread_task task)
{
	struct thread_pool *pool = worker->pool;

	switch (task) {
	case THREAD_TASK_RANDOMIZE:
		thread_pool_worker_randomize(worker, worker->particle_count,
			worker->particles, pool->radius);
		break;
	case THREAD_TASK_SORT:
		unreachable();
		break;
	case THREAD_TASK_BUILD:
		error_t error = thread_pool_worker_build(worker, pool->root,
			pool->radius);
		if (error)
			return error;
		break;
	case THREAD_TASK_RECENTER:
		thread_pool_worker_recenter(worker, pool->root);
		break;
	case THREAD_TASK_SIMULATE:
		thread_pool_worker_simulate(worker, pool->root, pool->radius);
		break;
	default:
		unreachable();
	}

	// TODO: notify done, here or at callsite?

	return 0;
}

static void
thread_pool_worker_randomize(struct thread_pool_worker *worker, size_t len,
	struct particle particles[static len], scalar_t radius)
{
	struct rng_state rng;

	rng_seed(&rng, options->seed + worker->idx);
	for (size_t i = 0; i < len; i++)
		particle_randomize(&particles[i], radius, options->flat, &rng);
}

static error_t
thread_pool_worker_build(struct thread_pool_worker *worker, struct octant *root,
	scalar_t radius)
{
	struct progress_bar progress = progress_bar_init();
	struct octant_cache cache = octant_cache_init();
	error_t error = 0;

	struct batch batch;
	while (thread_pool_next_batch(worker->pool, &batch)) {
		for (struct particle *p = batch.start; p < batch.end; p++) {
			const struct vec3 corner = { -radius, -radius, -radius };
			error = octant_insert_threadsafe(root, &p->pos, &corner, radius,
				&cache);
			if (error)
				goto out;
			progress_bar_print(&progress, worker);
		}
	}

out:
	progress_bar_destroy(&progress);
	return error;
}

static void
thread_pool_worker_recenter(struct thread_pool_worker *worker,
	struct octant *root)
{
	uint8_t sub_tree;
	while (thread_pool_next_subtree(worker->pool, &sub_tree))
		octant_recenter_subtree(root, sub_tree);
}

static scalar_t
thread_pool_worker_simulate(struct thread_pool_worker *worker,
	struct octant *root, scalar_t radius)
{
	const scalar_t theta_threshold = (radius / options->theta) *
		(radius / options->theta);
	struct progress_bar progress = progress_bar_init();
	scalar_t max_dist_sq = 0.0;

	struct batch batch;
	while (thread_pool_next_batch(worker->pool, &batch)) {
		for (struct particle *p = batch.start; p < batch.end; p++) {
			const scalar_t dist_sq = particle_update(p, root, radius,
				theta_threshold);
			if (dist_sq > max_dist_sq)
				max_dist_sq = dist_sq;
		}
	}

	progress_bar_destroy(&progress);
	return max_dist_sq;
}

static void
thread_pool_worker_exit(struct thread_pool_worker *worker)
{
	atomic_store(&worker->state, THREAD_EXIT, release);
	futex_wake(&worker->state, 1);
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
		return count_per_worker;
}

static inline void *
thread_ctx_compose(struct thread_pool *pool, unsigned idx)
{
	assert(idx < thread_pool_alignment, "unsupported number of threads");
	assert(((uintptr_t)pool & (thread_pool_alignment - 1)) == 0,
		"invalid thread pool alignment");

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
