#ifndef BARNES_HUT_OCTREE_H
#define BARNES_HUT_OCTREE_H

#include <stddef.h>
#include <stdint.h>

#include "barnes-hut/def.h"
#include "barnes-hut/numa.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/types.h"

#ifdef OPTION_LARGE_SIMULATION
typedef struct octant *octant_id_t;
typedef ptrdiff_t octant_extent_t;

static constexpr size_t octant_arena_max_size = ~((size_t)0);
static constexpr octant_id_t octant_invalid_id = nullptr;
#else
typedef uint32_t octant_id_t;
typedef uint32_t octant_extent_t;

static constexpr size_t octant_arena_max_size = UINT32_MAX;
static constexpr octant_id_t octant_invalid_id = UINT32_MAX;
#endif /* OPTION_LARGE_SIMULATION */

/* The size of the octant arena. */
extern size_t octant_count;

/* The state flags for an octant. */
enum octant_flags_t : uint32_t {
	OCTANT_IS_LEAF = 0,
	OCTANT_IS_BUSY = 1,
	OCTANT_IS_NODE = 2,
	OCTANT_IS_NODE_RECENTERED = 3
};

static constexpr unsigned octant_children = 8;

/*
 * An octant tree node describing a cube in 3D-space containing a subset of the
 * universe's particles.
 */
struct octant {
	struct vec3 center; // used by build+recenter+simulate
	// struct vec3 corner; // used by build, store ephemerally on stack perhaps?
	enum octant_flags_t flags; // used by build+recenter
	mass_t mass; // used by recenter+simulate
	octant_id_t children[octant_children];
} attr_aligned(cache_line_size);

extern struct octant *octant_tree_init(
	const struct particle particles[static particle_count]);
extern error_t octant_insert(struct octant *octant, const struct vec3 *pos,
	const struct vec3 *corner, scalar_t radius);
extern error_t octant_insert_threadsafe(struct octant *octant,
	const struct vec3 *pos, const struct vec3 *corner, scalar_t radius,
	struct octant_cache *cache);
/*
 * Re-centers this octant alongside all of its children and returns its
 * accumlated mass-moment.
 */
extern struct vec3 octant_recenter(struct octant *octant);
extern void octant_recenter_subtree(struct octant *octant, uint8_t sub_tree);

/* ... */
struct octant_arena_node {
	octant_id_t start, end;
	/* The octant node's extent. */
	octant_extent_t len;
	/* The index relative to the node's start. */
	octant_extent_t idx;
} numa_aligned;

/* ... */
struct octant_arena {
	struct octant *memory;
	unsigned node_count;
	struct octant_arena_node nodes[numa_max_nodes];
};

/* The global octant arena. */
extern struct octant_arena octant_arena;

extern void octant_arena_init(struct octant_arena *arena,
	struct octant memory[static octant_count]);

/* ... */
static constexpr unsigned octant_cache_len = 32;

/* ... */
struct octant_cache {
	size_t idx;
	octant_id_t array[octant_cache_len];
};

static inline struct octant_cache
octant_cache_init(void)
{
	return (struct octant_cache){ .idx = octant_cache_len };
}

#endif /* BARNES_HUT_OCTREE_H */
