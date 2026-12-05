#ifndef BARNES_HUT_THREAD_H
#define BARNES_HUT_THREAD_H

#include <stddef.h>
#include <threads.h>

#include "barnes-hut/def.h"
#include "barnes-hut/numa.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/types.h"

struct thread_pool;

struct thread_pool_worker {
	struct {
		struct thread_pool *pool;
		thrd_t thread;
		unsigned idx;
		bool is_ready;
	} attr_cache_line_aligned;

	struct {
		uint32_t state;
	} attr_cache_line_aligned;

	/* The worker task specific arguments and results. */
	struct {
		/*
		 * The worker's exclusive subslice of the particle array.
		 *
		 * NOTE: used for randomization and sorting.
		 */
		struct particle *particles;
		/* The worker's particle slice length. */
		size_t particle_count;

		scalar_t max_dist_sq;
		error_t error;
	} attr_cache_line_aligned;
};

/* A fixed number thread pool for work scheduling. */
struct thread_pool {
	/* The thread pool constants. */
	struct {
		/* The global particle array. */
		struct particle *particles;
		/* ... */
		size_t step_task_size;
		/* ... */
		size_t worker_count;
	} attr_cache_line_aligned;

	/* The main worker and pool coordination state. */
	struct {
		struct thread_pool_worker main_worker;
		uint32_t running_count;
		/* The current root octant of the tree. */
		struct octant *root;
		/* The current radius of the simulated universe. */
		scalar_t radius;
	} attr_cache_line_aligned;

	struct thread_pool_task_node {
		size_t work_idx;
		size_t start, end;
	} attr_cache_line_aligned task_nodes[numa_max_nodes];

	struct thread_pool_worker *workers[];
};

extern struct thread_pool *thread_pool_init(
	struct particle particles[static particle_count], size_t threads,
	scalar_t radius);
extern void thread_pool_destroy(struct thread_pool *pool);
extern void thread_pool_randomize(struct thread_pool *pool,
	struct particle particles[static particle_count], scalar_t radius);
extern error_t thread_pool_build(struct thread_pool *pool,
	const struct particle particles[static particle_count], scalar_t radius);
extern scalar_t thread_pool_simulate(struct thread_pool *pool);

#endif /* BARNES_HUT_THREAD_H */
