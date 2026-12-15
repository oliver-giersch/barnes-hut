#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <threads.h>
#include <time.h>

#include <sys/mman.h>

#include "barnes-hut/def.h"
#include "barnes-hut/io.h"
#include "barnes-hut/numa.h"
#include "barnes-hut/octree.h"
#include "barnes-hut/options.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/render.h"
#include "barnes-hut/thread.h"
#include "barnes-hut/types.h"

struct octant_arena octant_arena;
size_t octant_count = 0;
size_t particle_count = 0;

struct context {
	struct thread_pool *pool;
	struct particle *particles;
	scalar_t radius;
};

/* The virtual memory range base start (16 TiB). */
static constexpr uintptr_t vm_range_start = 0x0000100000000000ULL;
/* The virtual memory range end start (65536 TiB). */
static constexpr uintptr_t vm_range_end = 0x0000800000000000ULL;

static const char *booleans[] = {
	[false] = "no",
	[true] = "yes",
};

static const char *build_modes[] = {
	[BUILD_MODE_SINGLE_THREADED] = "single-threaded",
	[BUILD_MODE_MULTI_THREADED] = "multi-threaded",
};

static error_t run_simulation(void *args);
static void sort_particles(struct thread_pool *pool,
	struct particle particles[static particle_count], long *sort_us);
static error_t build_tree(struct thread_pool *pool,
	const struct particle particles[static particle_count], scalar_t radius,
	long *build_us);
static scalar_t simulate(struct thread_pool *pool, long *simulate_us);
/* Allocates `size` bytes in an exclusive 16TiB range of virtual memory. */
static void *mmap_memory(size_t count, size_t size, error_t *error);

static error_t print_error(const char reason[], error_t error);
static void print_build_options(void);
static void print_options(void);
static inline void print_header(unsigned step);
static inline void print_sort(long sort_us);
static inline void print_build(long build_us);
static inline void print_simulate(long simulate_us);
static inline void print_step(unsigned step, scalar_t radius, long sort_us,
	long build_us, long simulate_us);
attr_printf_like_n(3, 4) static char *bump_printf(char **ptr, const char *end,
	const char *fmt, ...);

static inline size_t universe_size(size_t particles, unsigned threads);
static inline bool has_next_step(unsigned step);
static inline long tv_us_diff(const struct timespec *start,
	const struct timespec *end);
static inline double us2s(long us);

extern int
main(int argc, char *argv[static argc])
{
	error_t error;

	/* Parse program options in argv. */
	if ((error = options_parse(argc, argv)) == ERROR_EXIT_EARLY)
		return 0;
	else if (error != 0)
		return print_error("Invalid argv options", error);

	print_build_options();
	print_options();

	/* Determine NUMA topology (if enabled). */
	if ((error = numa_init(options->threads, NUMA_ROUND_ROBIN, false)) < 0)
		return -error;
	const unsigned threads = (unsigned)error;

	/* Allocate or map particle memory. */
	struct particle *particles;
	if (options->file == nullptr) {
		particle_count = options->particles;
		particles = mmap_memory(particle_count, sizeof(struct particle),
			&error);
		if (particles == nullptr)
			return error;
	} else {
		particles = mmap_particle_file(options->file, &error);
		if (error)
			return print_error("Could not open input file", error);
	}

	/* The particle array is predominantely accessed as a sequential stream. */
	error = madvise((void *)particles, particle_count * sizeof(struct particle),
		MADV_SEQUENTIAL);
	if (error)
		return error;

	/* Allocate (mmap) octant memory. */
	const size_t arena_size = universe_size(particle_count, threads);
	struct octant *octants = mmap_memory(arena_size, sizeof(struct octant),
		&error);
	if (octants == nullptr)
		return error;

	/* Initialize the global octant bump allocator. */
	octant_count = arena_size;
	octant_arena_init(&octant_arena, octants);

	/* Initialize the thread pool. */
	struct thread_pool *pool = thread_pool_init(particles, threads,
		options->radius);
	if (pool == nullptr)
		goto destroy_numa;

	/* Randomize all particle coordinates. */
	if (options->file == nullptr)
		thread_pool_randomize(pool);

	/*
	 * If requested, sort the particle array and dump the binary particle array
	 * to the specified output file or stdout.
	 */
	if (options->dump_file != nullptr) {
		error = dump_particle_file(options->dump_file, particles,
			options->radius);
		if (error)
			return print_error("Could not dump particles", error);
		return ERROR_EXIT_EARLY;
	}

	struct context ctx = {
		.pool = pool,
		.particles = particles,
		.radius = options->radius,
	};

#ifdef OPTION_RENDER
	thrd_t thread;
	if ((error = thrd_create(&thread, run_simulation, (void *)&ctx)))
		goto destroy_pool;

	if ((error = render_main())) {
		thrd_join(thread, &error);
		goto destroy_pool;
	}
#else
	if ((error = run_simulation((void *)&ctx)))
		goto destroy_pool;
#endif /* OPTION_RENDER */

destroy_pool:
	thread_pool_destroy(pool);
destroy_numa:
	numa_destroy();

	return error;
}

static error_t
run_simulation(void *args)
{
	struct context *ctx = (struct context *)args;
	struct thread_pool *pool = ctx->pool;
	struct particle *particles = ctx->particles;
	scalar_t radius = ctx->radius;
	error_t error;

	for (unsigned step = 0; has_next_step(step); step++) {
		long sort_us = -1;

		print_header(step);
		if (options->sort_steps != 0 && step % options->sort_steps == 0)
			sort_particles(pool, particles, &sort_us);
		print_sort(sort_us);

		long build_us;
		if ((error = build_tree(pool, particles, radius, &build_us)))
			return error;
		print_build(build_us);

		if (!render_wait())
			return -1;

		long simulate_us;
		radius = simulate(pool, &simulate_us);
		print_simulate(simulate_us);

		if (!render_wake(radius))
			return -1;

		print_step(step, radius, sort_us, build_us, simulate_us);
	}

	return (0);
}

static void
sort_particles(struct thread_pool *pool,
	struct particle particles[static particle_count], long *sort_us)
{
	// TODO: implement, dumb qsort?
	// TODO: half-dumb qsort -> each thread pre-sorts slice, then sort again on
	// 1 core.

	*sort_us = 0;
}

static error_t
build_tree(struct thread_pool *pool,
	const struct particle particles[static particle_count], scalar_t radius,
	long *build_us)
{
	struct timespec start, end;

	clock_gettime(CLOCK_MONOTONIC, &start);
	switch (options->build_mode) {
	case BUILD_MODE_SINGLE_THREADED:
		// FIXME: broken. probably simulate relies on something in MT build
		if ((pool->root = octant_tree_init(particles)) == nullptr)
			return ENOMEM;

		const struct vec3 corner = { -radius, -radius, -radius };
		for (size_t i = 1; i < particle_count; i++)
			octant_insert(pool->root, &particles[i].pos, &corner, radius);
		octant_recenter(pool->root);
		break;
	case BUILD_MODE_MULTI_THREADED:
		error_t error;
		if ((error = thread_pool_build(pool, particles, radius)))
			return error;
		break;
	}

	clock_gettime(CLOCK_MONOTONIC, &end);
	*build_us = tv_us_diff(&start, &end);
	return 0;
}

static scalar_t
simulate(struct thread_pool *pool, long *simulate_us)
{
	struct timespec start, end;

	clock_gettime(CLOCK_MONOTONIC, &start);
	const scalar_t radius = thread_pool_simulate(pool);
	clock_gettime(CLOCK_MONOTONIC, &end);

	*simulate_us = tv_us_diff(&start, &end);
	return radius;
}

static void *
mmap_memory(size_t count, size_t size, error_t *error)
{
	static uintptr_t next_addr = vm_range_start;
	uintptr_t addr;

	*error = ENOMEM;
	const size_t len = count * size;
	if (len < count)
		return nullptr;

	for (addr = next_addr; addr <= vm_range_end; addr += vm_range_start) {
		void *ptr = mmap((void *)addr, len, PROT_READ | PROT_WRITE,
			MAP_PRIVATE | MAP_ANON | MAP_FIXED, -1, 0);

		if (ptr != MAP_FAILED) {
			next_addr = addr + vm_range_start;
			*error = 0;
			return ptr;
		}

		*error = errno;
	}

	return nullptr;
}

static inline size_t
universe_size(size_t particles, unsigned threads)
{
	const size_t min_size = threads * octant_cache_len;
	const size_t max_size = octant_arena_max_size;
	const size_t size = (particles < particles * 3) ? particles * 3 : max_size;

	if (size < min_size)
		return min_size;
	if (size > max_size)
		return max_size;
	return size;
}

static inline bool
has_next_step(unsigned step)
{
	return options->steps == 0 || step < options->steps;
}

static inline long
tv_us_diff(const struct timespec *start, const struct timespec *end)
{
	const long delta_sec = (long)(end->tv_sec - start->tv_sec);
	const long delta_nsec = (long)(end->tv_nsec - start->tv_nsec);
	return (delta_sec * (long)1e6) + (delta_nsec / (long)1e3);
}

static error_t
print_error(const char reason[], error_t error)
{
	if (reason != nullptr)
		fprintf(stderr, "Error: %s: %s\n", reason, strerror(error));
	else
		fprintf(stderr, "Error: %s\n", strerror(error));
	return (error);
}

static void
print_build_options(void)
{
	bool double_precision = false;
	bool large_simulation = false;
	bool numa_aware = false;
	bool print_progress = false;
	bool render = false;

	if (!options->verbose)
		return;

#ifdef OPTION_DOUBLE_PRECISION
	double_precision = true;
#endif /* OPTION_DOUBLE_PRECISION */

#ifdef OPTION_LARGE_SIMULATION
	large_simulation = true;
#endif /* OPTION_LARGE_SIMULATION */

#ifdef OPTION_NUMA_AWARE
	numa_aware = true;
#endif /* OPTION_NUMA_AWARE */

#ifdef OPTION_PRINT_PROGRESS
	print_progress = true;
#endif /* OPTION_PRINT_PROGRESS */

#ifdef OPTION_RENDER
	render = true;
#endif /* OPTION_RENDER */

	static constexpr char fmt[] =
		"build options (#%s)\n"
		"\tdouble_precision: %s\n"
		"\tlarge_simulation: %s\n"
		"\tnuma_aware:       %s\n"
		"\tprint_progress:   %s\n"
		"\trender:           %s\n\n";

	fprintf(stderr, fmt, build_id, booleans[double_precision],
		booleans[large_simulation], booleans[numa_aware],
		booleans[print_progress], booleans[render]);
}

static void
print_options(void)
{
	char buf[128];

	if (!options->verbose)
		return;

	static constexpr char fmt[] =
		"options\n"
		"\tsteps:      %s\n"
		"\tparticles:  %zu\n"
		"\tmass:       %.3e\n"
		"\tradius:     %.3e\n"
		"\tthreads:    %s\n"
		"\tseed:       %d\n"
		"\tsort_steps: %s\n"
		"\tbuild:      %s\n"
		"\tflat:       %s\n"
		"\tverbose:    %s\n"
		"\ttheta:      %.3e\n"
		"\tdt:         %.3e\n"
		"\tfile:       %s\n"
		"\tdump:       %s\n\n";

	char *ptr = buf;
	const char *steps = (options->steps > 0)
		? bump_printf(&ptr, buf + sizeof(buf), "%u", options->steps)
		: bump_printf(&ptr, buf + sizeof(buf), "%s", "unlimited");
	const char *threads = (options->threads > 0)
		? bump_printf(&ptr, buf + sizeof(buf), "%u", options->threads)
		: bump_printf(&ptr, buf + sizeof(buf), "%s", "maximum");
	const char *sort_steps = (options->sort_steps > 0)
		? bump_printf(&ptr, buf + sizeof(buf), "%u", options->sort_steps)
		: bump_printf(&ptr, buf + sizeof(buf), "%s", "disabled");

	fprintf(stderr, fmt, steps, options->particles, options->mass,
		options->radius, threads, options->seed, sort_steps,
		build_modes[options->build_mode], booleans[options->flat],
		booleans[options->verbose], options->theta, options->dt,
		(options->file != nullptr) ? options->file : "none",
		(options->dump_file != nullptr) ? options->dump_file : "none"
	);
}

static void
print_header(unsigned step)
{
	if (!options->verbose)
		return;

	fprintf(stderr, "step t = %u\n", step);
}

static inline void
print_sort(long sort_us)
{
	if (!options->verbose)
		return;

	if (sort_us < 0)
		fprintf(stderr, "\t%-10s %15s %10s\n", "sort:", "N/A", "N/A");
	else
		fprintf(stderr, "\t%-10s %12ld us %8.2f s\n", "sort:", sort_us,
			us2s(sort_us));
}

static inline void
print_build(long build_us)
{
	if (!options->verbose)
		return;

	fprintf(stderr, "\t%-10s %12ld us %8.2f s\n", "build:", build_us,
		us2s(build_us));
}

static inline void
print_simulate(long simulate_us)
{
	if (!options->verbose)
		return;

	fprintf(stderr, "\t%-10s %12ld us %8.2f s\n", "simulate:", simulate_us,
		us2s(simulate_us));
}

static inline void
print_step(unsigned step, scalar_t radius, long sort_us, long build_us,
	long simulate_us)
{
	if (sort_us < 0)
		sort_us = 0;
	fprintf(stdout, "%u,%ld,%ld,%ld\n", step, sort_us, build_us, simulate_us);

	if (!options->verbose)
		return;

	fprintf(stderr, "(r=%.3e)\n", radius);
	// TODO: print radius, memory, etc
}

attr_printf_like_n(3, 4) static inline char *bump_printf(char **ptr,
	const char *end, const char *fmt, ...)
{
	if (*ptr == nullptr)
		return nullptr;

	const size_t room = (size_t)(end - *ptr);
	if (room == 0) {
		*ptr = nullptr;
		return nullptr;
	}

	va_list ap;
	va_start(ap, fmt);
	int n = vsnprintf(*ptr, room, fmt, ap);
	va_end(ap);

	if (n < 0 || (size_t)n >= room) {
		*ptr = nullptr;
		return nullptr;
	}

	char *str = *ptr;
	*ptr += n + 1;
	return str;
}

static inline double
us2s(long us)
{
	return (double)us / 1e6;
}

extern attr_noreturn
__abort_oom(const char *file, const char *function, int line)
{
	const unsigned id = numa_node_id;
	const struct octant_arena_node *node = &octant_arena.nodes[id];

	fprintf(stderr, "%s:%d(%s): allocation failed (NUMA=%u, %zu/%zu)\n", file,
		line, function, id, (size_t)node->idx, (size_t)node->len);
	abort();
}

extern attr_noreturn
__panic(const char *file, const char *function, int line, const char *condition,
	const char *message)
{
	if (message != NULL)
		fprintf(stderr, "%s:%d(%s): assert failed: %s (%s)\n", function, line,
			file, condition, message);
	else
		fprintf(stderr, "%s:%d(%s): assert failed: %s\n", function, line, file,
			condition);

	abort();
}
