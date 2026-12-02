#ifndef BARNES_HUT_PHYSICS_H
#define BARNES_HUT_PHYSICS_H

#include "barnes-hut/types.h"

#include <stddef.h>
#include <stdint.h>

/* A 3D-space vector. */
struct vec3 {
	scalar_t x, y, z;
};

/* A point in 3D-space with an associated mass. */
struct point_mass {
	struct vec3 pos;
	mass_t mass;
};

/* The size of the particles array. */
extern size_t particle_count;

/* A point mass moving in 3D-space with an associated velocity. */
struct particle {
	struct vec3 pos;
	struct vec3 v;
};

extern void particle_randomize(struct particle *particle, scalar_t radius,
	bool flat, struct rng_state *rng);
extern uint64_t particle_morton_number(const struct particle *particle,
	scalar_t radius);
extern scalar_t particle_update(struct particle *particle,
	const struct octant *root, scalar_t len, scalar_t theta_threshold);

#endif /* BARNES_HUT_PHYSICS_H */
