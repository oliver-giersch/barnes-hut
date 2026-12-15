#ifndef BARNES_HUT_PHYSICS_H
#define BARNES_HUT_PHYSICS_H

#include "barnes-hut/types.h"

#include <stddef.h>
#include <stdint.h>

/* A coordinate vector in 3D-space. */
struct vec3 {
	scalar_t x, y, z;
};

/* The length of the particles array. */
extern size_t particle_count;

/* A moving particle in 3D-space with an implicit associated mass. */
struct particle {
	/* The particle's current coordinates. */
	struct vec3 pos;
	/* The particle's current velocity. */
	struct vec3 v;
};

/* Initializes the particle with random coordinates within the given radius. */
extern void particle_randomize(struct particle *particle, scalar_t radius,
	bool flat, struct rng_state *rng);
/* Calculates the particle's morton number normalized for the given radius. */
extern uint64_t particle_morton_number(const struct particle *particle,
	scalar_t radius);
/*
 * Calculates and updates the particle's position and velocity according to the
 * the gravitational forces of its surrounding universe.
 */
extern scalar_t particle_update(struct particle *particle,
	const struct octant *root, scalar_t radius, scalar_t theta_threshold);

#endif /* BARNES_HUT_PHYSICS_H */
