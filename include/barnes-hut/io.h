#ifndef BARNES_HUT_IO_H
#define BARNES_HUT_IO_H

#include "barnes-hut/physics.h"
#include "barnes-hut/types.h"

extern struct particle *mmap_particle_file(const char path[static 1],
	error_t *error);

extern error_t dump_particle_file(const char path[static 1],
	const struct particle particles[static particle_count], scalar_t radius);

#endif /* BARNES_HUT_IO_H */
