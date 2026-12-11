#ifndef BARNES_HUT_OPTIONS_H
#define BARNES_HUT_OPTIONS_H

#include <stddef.h>

#include "barnes-hut/types.h"

extern const char build_id[8];

enum build_mode {
	BUILD_MODE_SINGLE_THREADED,
	BUILD_MODE_MULTI_THREADED,
};

/*
 * The set of accepted program arguments and options.
 *
 * Any options marked with a letter use that letter as CLI short argument.
 * All othes require a long CLI argument of the same name.
 */
struct options {
	/* (t) The number of simulation steps to compute (0 = infinite) */
	unsigned steps;
	/* (n) The total number of particles the universe contains.  */
	size_t particles;
	/* (m) The mass of each particle */
	double mass;
	/* (r) The initial radius of the universe */
	scalar_t radius;
	/* (p) The number of threads to use for the simulation. */
	unsigned threads;
	/* (s) The seed for random number generation (0..UINT_MAX) */
	unsigned seed;
	/* (o) The step interval for resorting particles (0 = never). */
	unsigned sort_steps;
	/* (b) The mode used for building the universe tree in each step. */
	enum build_mode build_mode;
	/* (f) The flag for enabling a flat universe. */
	bool flat;
	/* (v) The flag for enabling verbose output. */
	bool verbose;
	/* (-) ... */
	scalar_t theta;
	/* (-) ... */
	scalar_t dt;
	/* (-) ... */
	const char *file;
	/* (-) ... */
	const char *dump_file;
	/* ... */
	bool no_render;
};

/* The global read-only pointer to the options. */
extern const struct options *options;

extern error_t options_parse(int argc, char *argv[argc]);

#endif /* BARNES_HUT_OPTIONS_H */
