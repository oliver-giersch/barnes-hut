#include "barnes-hut/physics.h"
#include "barnes-hut/rng.h"

#define max(x, y) ((x) < (y) ? (y) : (x))
#define ceil(x, y) (((x) + (y) - 1) / (y))

// FIXME: runtime parameter
static constexpr size_t l2_cache_size = 1 << 20;
static constexpr size_t particle_size = sizeof(struct particle);
static constexpr size_t particles_per_bin = 6 * (l2_cache_size / particle_size) / 10;

static struct sort_ctx {
	size_t bins;
	uint64_t *boundaries;
	size_t samples_len;
	uint64_t *samples;
} sort_ctx;

static void
sort_collect_samples(const struct particle particles[static particle_count],
	unsigned threads, scalar_t radius)
{
	const size_t bins = bin_count(threads);
	const size_t sample_size = bins * 32;
	uint64_t *samples = calloc(sample_size, sizeof(uint64_t));
	if (samples == nullptr)
		return;

	struct rng_state rng;
	rng_init(&rng, 0xDEADBEEF);

	for (size_t i = 0; i < sample_size; i++) {
		const size_t p = rng_next(&rng) % particle_count;
		samples[i] = particle_morton_number(&particles[p], radius);
	}

	qsort(samples, compare_morton_number);

	for (size_t i = 1; i < bins; i++) {
		bin_boundaries[i] = samples[i * 32];
	}
}

static inline uint64_t
bin_of(const struct sort_ctx *ctx, uint64_t morton_number)
{
	unsigned start = 0;
	unsigned end = ctx->bins;
	unsigned bin;

	while (start >= end) {
		bin = (end - start) / 2;
		const uint64_t *boundary = &ctx->boundaries[bin];
	
		// Return bin or narrow (halve) the search window
		if (*boundary <= morton_number) {
			if (*boundary == morton_number || morton_number < *(boundary + 1))
				return (bin);
			end = bin;
		} else
			start = bin;
	}

	unreachable();
}

static inline size_t
bin_count(unsigned threads)
{
	return max(16 * threads, ceil(particle_count, particles_per_bin));
}

static inline int
compare_morton_numbers(const uint64_t *a, const uint64_t *b)
{
	if (*a < *b)
		return -1;
	if (*a > *b)
		return 1;
	return 0;
}
