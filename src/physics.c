#include "barnes-hut/physics.h"

#include <errno.h>
#include <math.h>
#include <string.h>
#include <tgmath.h>

#include "barnes-hut/def.h"
#include "barnes-hut/futex.h"
#include "barnes-hut/numa.h"
#include "barnes-hut/octree.h"
#include "barnes-hut/options.h"
#include "barnes-hut/rng.h"
#include "barnes-hut/types.h"

static constexpr scalar_t epsilon = 1e-6f;
static constexpr struct vec3 zero_vec = { 0.0, 0.0, 0.0 };

/* Octant insertion */

struct octant_insertion;

static void octant_init(struct octant *octant, const struct vec3 *center,
	struct vec3 corner);
static error_t octant_insert_child(struct octant *octant,
	const struct vec3 *pos, scalar_t len);
static error_t octant_insert_leaf(struct octant *octant, const struct vec3 *pos,
	const struct octant_insertion *insertion);
static inline bool octant_is_leaf(const struct octant *octant);

/* Octant insertion (threadsafe) */

struct octant_insert_result {
	octant_id_t id;
	error_t error;
};

static error_t octant_insert_child_threadsafe(struct octant *octant,
	const struct vec3 *pos, scalar_t child_len, struct octant_cache *cache);
static struct octant_insert_result octant_insert_leaf_threadsafe(
	struct octant *octant, const struct vec3 *pos,
	const struct octant_insertion *insertion, struct octant_cache *cache);
static inline bool octant_try_convert_leaf_threadsafe(struct octant *octant);
static inline bool octant_try_absorb_threadsafe(struct octant *octant,
	const struct vec3 *pos, scalar_t child_len);
static inline bool octant_is_leaf_threadsafe(const struct octant *octant);

static inline bool octant_absorbs(const struct octant *octant,
	const struct vec3 *pos, scalar_t child_len);
static inline bool octant_is_recentered(const struct octant *octant);

/* Octant insertion */

struct octant_insertion {
	struct vec3 corner;
	uint8_t child_idx;
};

static struct octant_insertion octant_insertion_prepare(
	const struct octant *octant, const struct vec3 *pos, scalar_t child_len);

/* Octant cache */

static inline octant_id_t octant_cache_alloc(struct octant_cache *cache);
static inline void octant_cache_drop_last(struct octant_cache *cache);

/* Octant arena */

static inline void octant_arena_reset(struct octant_arena *arena);
static inline octant_id_t octant_arena_alloc(struct octant_arena *arena);
static inline octant_id_t octant_arena_alloc_n_threadsafe(
	struct octant_arena *arena, unsigned n);
static inline struct octant *octant_arena_resolve(struct octant_arena *arena,
	octant_id_t id);

/* Vector */

static inline struct vec3 vec3_scalar(scalar_t s);
static inline bool vec3_eql(const struct vec3 *restrict v,
	const struct vec3 *restrict u);
static inline scalar_t vec3_dist(const struct vec3 *restrict v,
	const struct vec3 *restrict u);
static inline scalar_t vec3_dist_sq(const struct vec3 *restrict v,
	const struct vec3 *restrict u);
static inline void vec3_assign_add(struct vec3 *restrict v,
	const struct vec3 *restrict u);
static inline void vec3_assign_sub(struct vec3 *restrict v,
	const struct vec3 *restrict u);
static inline void vec3_assign_mul(struct vec3 *v, scalar_t t);
static inline void vec3_assign_div(struct vec3 *v, scalar_t t);
static inline void vec3_assign_muladd(struct vec3 *restrict v,
	const struct vec3 *restrict u, scalar_t t);

static inline bool scalar_eql(scalar_t a, scalar_t b);
static inline scalar_t scalar_sq(scalar_t x);

/* Particle */

extern void
particle_randomize(struct particle *particle, scalar_t radius, bool flat,
	struct rng_state *rng)
{
	const scalar_t r = radius;
	const scalar_t r2 = r * r;

	const scalar_t x = (2.0 * rng_next_scalar(rng) * r) - r;
	const scalar_t y_max = sqrt(fmax(0.0, r2 - x * x));
	const scalar_t y = (2.0 * rng_next_scalar(rng) * y_max) - y_max;
	const scalar_t z_max = sqrt(fmax(0.0, r2 - x * x - y * y));
	const scalar_t z = (!flat) ? 2.0 * rng_next_scalar(rng) * z_max - z_max
							   : 0.0;

	*particle = (struct particle) {
		.pos = { x, y, z },
		.v = zero_vec,
	};
}

extern uint64_t
particle_morton_number(const struct particle *particle, scalar_t radius)
{
	static constexpr uint64_t morton_limit = sizeof(uint64_t) * 8 / 3;

	const scalar_t scale = (scalar_t)((1 << morton_limit) - 1);
	const scalar_t d = 2.0 * radius;

	const scalar_t nx = scale * (fabs(particle->pos.x + radius) / d);
	const scalar_t ny = scale * (fabs(particle->pos.y + radius) / d);
	const scalar_t nz = scale * (fabs(particle->pos.z + radius) / d);

	const uint64_t x = (uint64_t)nx;
	const uint64_t y = (uint64_t)ny;
	const uint64_t z = (uint64_t)nz;

	uint64_t result = 0;
	for (uint64_t i = 0; i < morton_limit; i++) {
		const uint64_t bit = (uint64_t)1 << i;
		result |= ((x & bit) << (2 * i + 0));
		result |= ((y & bit) << (2 * i + 1));
		result |= ((z & bit) << (2 * i + 2));
	}

	return result;
}

extern scalar_t
particle_update(struct particle *particle, const struct octant *root,
	scalar_t len, scalar_t theta_threshold)
{
	struct vec3 accel;

	octant_update_accel(root, &particle->pos, len, theta_threshold, &accel);
	vec3_assign_muladd(&particle->v, &accel, options->dt);
	vec3_assign_muladd(&particle->pos, &particle->v, options->dt);

	const scalar_t dist_sq = vec3_dist_sq(&particle->pos, &zero_vec);
	return dist_sq;
}

/* Octant */

extern struct octant *
octant_tree_init(const struct particle particles[static particle_count],
	scalar_t radius)
{
	/* Reset the global arena from the previous run. */
	octant_arena_reset(&octant_arena);

	const octant_id_t id = octant_arena_alloc(&octant_arena);
	if (unlikely(id == octant_invalid_id))
		abort_oom();

	struct octant *root = octant_arena_resolve(&octant_arena, id);
	octant_init(root, &particles[0].pos, vec3_scalar(-radius));

	return (root);
}

extern error_t
octant_insert(struct octant *octant, const struct vec3 *pos, scalar_t len)
{
	const scalar_t child_len = len / 2.0;
	error_t error;

	if (octant_is_leaf(octant)) {
		if (octant_absorbs(octant, pos, child_len)) {
			octant->center.mass += options->mass;
			return 0;
		}

		const struct octant_insertion insertion = octant_insertion_prepare(
			octant, pos, child_len);
		if ((error = octant_insert_leaf(octant, pos, &insertion)))
			return error;
		octant->flags = OCTANT_IS_NODE;
	}

	/* Recursively insert the particle. */
	return octant_insert_child(octant, pos, child_len);
}

extern error_t
octant_insert_threadsafe(struct octant *octant, const struct vec3 *pos,
	scalar_t len, struct octant_cache *cache)
{
	const scalar_t child_len = len / 2.0;
	struct octant_insert_result result;

	if (octant_try_absorb_threadsafe(octant, pos, child_len))
		return 0;

	if (octant_try_convert_leaf_threadsafe(octant)) {
		const struct octant_insertion insertion = octant_insertion_prepare(
			octant, pos, child_len);
		result = octant_insert_leaf_threadsafe(octant, pos, &insertion, cache);
		if (result.error)
			return (result.error);

		if (result.id != octant_invalid_id)
			octant_insert_child_threadsafe(octant, &octant->center.pos,
				child_len, cache);
	}

	return octant_insert_child_threadsafe(octant, pos, child_len, cache);
}

extern struct vec3
octant_recenter(struct octant *octant)
{
	struct vec3 mass_moment;

	if (octant_is_leaf(octant) || unlikely(octant_is_recentered(octant))) {
		mass_moment = octant->center.pos;
		vec3_assign_mul(&mass_moment, octant->center.mass);
		return mass_moment;
	}

	mass_moment = zero_vec;
	mass_t total_mass = 0.0;

	for (unsigned i = 0; i < octant_children; i++) {
		const octant_id_t id = octant->children[i];
		struct octant *child = octant_arena_resolve(&octant_arena, id);
		if (unlikely(child == nullptr))
			continue;

		const struct vec3 child_center = octant_recenter(child);
		vec3_assign_add(&mass_moment, &child_center);
		total_mass += child->center.mass;
	}

	octant->center.mass = total_mass;
	octant->center.pos = mass_moment;
	octant->flags = OCTANT_IS_NODE_RECENTERED;
	vec3_assign_div(&octant->center.pos, octant->center.mass);

	return mass_moment;
}

extern void
octant_recenter_subtree(struct octant *octant, uint8_t sub_tree)
{
	assert(sub_tree < octant_children * octant_children, "...");

	const uint8_t sub_tree_level0 = sub_tree / octant_children;
	const uint8_t sub_tree_level1 = sub_tree & (octant_children - 1);

	octant_id_t id = octant->children[sub_tree_level0];
	struct octant *sub_octant = octant_arena_resolve(&octant_arena, id);
	if (sub_octant == nullptr)
		return;

	id = sub_octant->children[sub_tree_level1];
	sub_octant = octant_arena_resolve(&octant_arena, id);
	if (sub_octant == nullptr)
		return;

	(void)octant_recenter(sub_octant);
}

extern void
octant_update_accel(const struct octant *octant, const struct vec3 *pos,
	scalar_t len, scalar_t theta_threshold, struct vec3 *accel)
{
	struct vec3 diff = octant->center.pos;
	vec3_assign_sub(&diff, pos);

	if (octant_is_leaf(octant)) {
		if (unlikely(!vec3_eql(&diff, &zero_vec))) {
			const scalar_t distance = vec3_dist(&diff, &zero_vec);
			vec3_assign_muladd(accel, &diff, distance);
		}

		return;
	}

	const scalar_t distance_sq = vec3_dist_sq(&diff, &zero_vec);
	if (distance_sq > theta_threshold) {
		const scalar_t distance = sqrt(distance_sq);
		vec3_assign_muladd(accel, &diff, distance);

		return;
	}

	for (unsigned i = 0; i < octant_children; i++) {
		if (unlikely(octant->children[i] == octant_invalid_id))
			continue;

		const octant_id_t id = octant->children[i];
		const struct octant *child = octant_arena_resolve(&octant_arena, id);
		octant_update_accel(child, pos, len / 2.0, theta_threshold / 4.0,
			accel);
	}
}

static void
octant_init(struct octant *octant, const struct vec3 *center,
	struct vec3 corner)
{
	octant->center = (struct point_mass) {
		.pos = *center,
		.mass = options->mass,
	};
	octant->corner = corner;
	octant->flags = OCTANT_IS_LEAF;
	memset(octant->children, 0, sizeof(octant->children));
}

static error_t
octant_insert_child(struct octant *octant, const struct vec3 *pos,
	scalar_t child_len)
{
	const struct octant_insertion insertion = octant_insertion_prepare(octant,
		pos, child_len);
	const octant_id_t id = octant->children[insertion.child_idx];
	struct octant *child = octant_arena_resolve(&octant_arena, id);
	if (child != nullptr)
		return octant_insert(child, pos, child_len);
	else
		return octant_insert_leaf(octant, pos, &insertion);
}

static error_t
octant_insert_leaf(struct octant *octant, const struct vec3 *pos,
	const struct octant_insertion *insertion)
{
	const octant_id_t id = octant_arena_alloc(&octant_arena);
	struct octant *child = octant_arena_resolve(&octant_arena, id);
	if (unlikely(child == nullptr))
#ifdef OPTION_ABORT_OOM
		abort_oom();
#else
		return ENOMEM;
#endif /* OPTION_ABORT_OOM */

	octant->children[insertion->child_idx] = id;
	octant_init(child, pos, insertion->corner);

	return 0;
}

static inline bool
octant_is_leaf(const struct octant *octant)
{
	return octant->flags == OCTANT_IS_LEAF;
}

/* Octant insertion (threadsafe) */

static error_t
octant_insert_child_threadsafe(struct octant *octant, const struct vec3 *pos,
	scalar_t child_len, struct octant_cache *cache)
{
	const struct octant_insertion insertion = octant_insertion_prepare(octant,
		pos, child_len);

	octant_id_t id = atomic_load(&octant->children[insertion.child_idx],
		acquire);
	struct octant *child = octant_arena_resolve(&octant_arena, id);
	if (child == nullptr) {
		struct octant_insert_result result = octant_insert_leaf_threadsafe(
			octant, pos, &insertion, cache);
		if (result.error)
			return result.error;

		child = octant_arena_resolve(&octant_arena, result.id);
		if (child == nullptr)
			return 0;
	}

	octant_insert_threadsafe(child, pos, child_len, cache);
	return 0;
}

static struct octant_insert_result
octant_insert_leaf_threadsafe(struct octant *octant, const struct vec3 *pos,
	const struct octant_insertion *insertion, struct octant_cache *cache)
{
	const octant_id_t id = octant_cache_alloc(cache);
	struct octant *child = octant_arena_resolve(&octant_arena, id);
	if (unlikely(child == nullptr))
#ifdef OPTION_ABORT_OOM
		abort_oom();
#else
		return (struct octant_insert_result) { octant_invalid_id, ENOMEM };
#endif /* OPTION_ABORT_OOM */

	octant_init(child, pos, insertion->corner);
	octant_id_t expected = octant_invalid_id;
	octant_id_t *child_id = &octant->children[insertion->child_idx];
	const bool success = atomic_cmpxchg_strong(child_id, &expected, id, release,
		acquire);

	if (likely(success))
		return (struct octant_insert_result) { octant_invalid_id, 0 };

	/*
	 * If the CAS failed and another non-null octant ID was found at the
	 * children array position, another thread must have already inserted an
	 * octant there. In this case the unsuccesful thread needs to abort and
	 * instead insert its current particle within that found octant.
	 */
	octant_cache_drop_last(cache);
	return (struct octant_insert_result) { expected, 0 };
}

static inline bool
octant_try_convert_leaf_threadsafe(struct octant *octant)
{
	enum octant_flags_t old = atomic_load(&octant->flags, relaxed);

	while (true) {
		if ((old & OCTANT_IS_NODE) != 0)
			return false;
		else if (old == OCTANT_IS_BUSY) {
			futex_wait(&octant->flags, OCTANT_IS_BUSY);
			old = atomic_load(&octant->flags, relaxed);
			continue;
		}

		const bool success = atomic_cmpxchg_weak(&octant->flags, &old,
			OCTANT_IS_NODE, acquire, relaxed);

		if (likely(success))
			return true;

		cpu_relax();
	}
}

static inline bool
octant_try_absorb_threadsafe(struct octant *octant, const struct vec3 *pos,
	scalar_t child_len)
{
	enum octant_flags_t flags = atomic_load(&octant->flags, relaxed);

	if ((flags & OCTANT_IS_NODE) != 0)
		return false;
	if (!octant_absorbs(octant, pos, child_len))
		return false;

	while (true) {
		if ((flags & OCTANT_IS_NODE) != 0)
			return false;
		else if (flags == OCTANT_IS_BUSY) {
			futex_wait(&octant->flags, OCTANT_IS_BUSY);
			flags = atomic_load(&octant->flags, relaxed);
			continue;
		}

		const bool success = atomic_cmpxchg_weak(&octant->flags, &flags,
			OCTANT_IS_BUSY, acquire, relaxed);

		if (likely(success))
			break;

		cpu_relax();
	}

	octant->center.mass += options->mass;
	atomic_store(&octant->flags, OCTANT_IS_LEAF, release);
	futex_wake_all(&octant->flags);

	return true;
}

static inline bool
octant_is_leaf_threadsafe(const struct octant *octant)
{
	enum octant_flags_t flags = atomic_load(&octant->flags, relaxed);

	while (true) {
		if (flags == OCTANT_IS_BUSY) {
			futex_wait((uint32_t *)&octant->flags, OCTANT_IS_BUSY);
			flags = atomic_load(&octant->flags, relaxed);
			continue;
		}

		return flags == OCTANT_IS_LEAF;
	}
}

static inline bool
octant_absorbs(const struct octant *octant, const struct vec3 *pos,
	scalar_t child_len)
{
	return scalar_eql(child_len, 0.0) || vec3_eql(&octant->center.pos, pos);
}

static inline bool
octant_is_recentered(const struct octant *octant)
{
	const enum octant_flags_t flags = atomic_load(&octant->flags, relaxed);
	return flags == OCTANT_IS_NODE_RECENTERED;
}

/* Octant insertion */

static struct octant_insertion
octant_insertion_prepare(const struct octant *octant, const struct vec3 *pos,
	scalar_t child_len)
{
	struct octant_insertion insertion;

	const scalar_t xe = octant->corner.x + child_len;
	if (pos->x > xe) {
		insertion.corner.x = xe;
		insertion.child_idx = 1;
	} else {
		insertion.corner.x = octant->corner.x;
		insertion.child_idx = 0;
	}

	const scalar_t ye = octant->corner.y + child_len;
	if (pos->y > ye) {
		insertion.corner.y = ye;
		insertion.child_idx += 2;
	} else
		insertion.corner.y = octant->corner.y;

	const scalar_t ze = octant->corner.z + child_len;
	if (pos->z > ze) {
		insertion.corner.z = ze;
		insertion.child_idx += octant_children / 2;
	} else
		insertion.corner.y = octant->corner.y;

	return insertion;
}

/* Octant cache */

static inline octant_id_t
octant_cache_alloc(struct octant_cache *cache)
{
	size_t idx = cache->idx;

	if (unlikely(idx == octant_cache_len)) {
		octant_arena_alloc_n_threadsafe(&octant_arena, octant_cache_len);
		idx = 0;
	}

	cache->idx += 1;
	return cache->array[idx];
}

static inline void
octant_cache_drop_last(struct octant_cache *cache)
{
	cache->idx -= 1;
}

/* Octant arena */

extern void
octant_arena_init(struct octant_arena *arena,
	struct octant memory[static octant_count])
{
	arena->memory = memory;
	arena->node_count = numa_node_count;

	const size_t octants_per_node = octant_count / numa_node_count;
	for (unsigned i = 0; i < numa_node_count; i++) {
#ifdef OPTION_LARGE_SIMULATION
		const octant_id_t start = memory + (octants_per_node * i);
#else
		const octant_id_t start = octants_per_node * i;
#endif /* OPTION_LARGE_SIMULATION */
		arena->nodes[i] = (struct octant_arena_node) {
			.start = start,
			.end = start + octants_per_node,
			.len = octants_per_node,
			.idx = 0,
		};
	}
}

static inline void
octant_arena_reset(struct octant_arena *arena)
{
	for (unsigned i = 0; i < arena->node_count; i++)
		arena->nodes[i].idx = 0;
}

static inline octant_id_t
octant_arena_alloc(struct octant_arena *arena)
{
	struct octant_arena_node *node = &arena->nodes[numa_node_id];
	if (node->idx >= node->len)
		return octant_invalid_id;

	const octant_extent_t idx = node->idx;
	node->idx += 1;

	return node->start + idx;
}

static inline octant_id_t
octant_arena_alloc_n_threadsafe(struct octant_arena *arena, unsigned n)
{
	struct octant_arena_node *node = &arena->nodes[numa_node_id];
	if (atomic_load(&node->idx, relaxed) >= node->len)
		return octant_invalid_id;

	octant_extent_t start_idx = atomic_fetch_add(&node->idx, n, relaxed);
	octant_extent_t end_idx = start_idx + n;

	if (end_idx >= node->end)
		return octant_invalid_id;

	return node->start + start_idx;
}

static inline struct octant *
octant_arena_resolve(struct octant_arena *arena, octant_id_t id)
{
#ifdef OPTION_LARGE_SIMULATION
	return id;
#else
	assert(id == octant_invalid_id || id < octant_count, "invalid octant ID");
	if (id == octant_invalid_id)
		return (nullptr);
	return &arena->memory[id];
#endif /* OPTION_LARGE_SIMULATION */
}

/* Vector */

static inline struct vec3
vec3_scalar(scalar_t s)
{
	return (struct vec3) { s, s, s };
}

static inline bool
vec3_eql(const struct vec3 *restrict v, const struct vec3 *restrict u)
{
	struct vec3 d = *v;
	vec3_assign_sub(&d, u);

	return vec3_dist_sq(&d, &zero_vec) <= scalar_sq(epsilon);
}

static inline scalar_t
vec3_dist(const struct vec3 *restrict v, const struct vec3 *restrict u)
{
	return sqrt(vec3_dist_sq(v, u));
}

static inline scalar_t
vec3_dist_sq(const struct vec3 *restrict v, const struct vec3 *restrict u)
{
	assert(v != u, "invalid vector aliasing");
	return scalar_sq(v->x - u->x) + scalar_sq(v->y - u->y) +
		scalar_sq(v->z - u->z);
}

static inline void
vec3_assign_add(struct vec3 *restrict v, const struct vec3 *restrict u)
{
	assert(v != u, "invalid vector aliasing");
	v->x += u->x;
	v->y += u->y;
	v->z += u->z;
}

static inline void
vec3_assign_sub(struct vec3 *restrict v, const struct vec3 *restrict u)
{
	assert(v != u, "invalid vector aliasing");
	v->x -= u->x;
	v->y -= u->y;
	v->z -= u->z;
}

static inline void
vec3_assign_mul(struct vec3 *v, scalar_t t)
{
	v->x *= t;
	v->y *= t;
	v->z *= t;
}

static inline void
vec3_assign_div(struct vec3 *v, scalar_t t)
{
	assert(t != 0.0, NULL);
	v->x /= t;
	v->y /= t;
	v->z /= t;
}

static inline void
vec3_assign_muladd(struct vec3 *restrict v, const struct vec3 *restrict u,
	scalar_t t)
{
	assert(v != u, "invalid vector aliasing");
	v->x = fma(u->x, t, v->x);
	v->y = fma(u->y, t, v->y);
	v->z = fma(u->z, t, v->z);
}

/* Scalar */

static inline bool
scalar_eql(scalar_t a, scalar_t b)
{
	return (fabs(a - b) <= epsilon);
}

static inline scalar_t
scalar_sq(scalar_t x)
{

	return (x * x);
}
