#include "barnes-hut/options.h"

#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#include "barnes-hut/types.h"

#ifndef BUILD_ID
#define BUILD_ID "unknown"
#endif /* BUILD_ID */

#define BID (BUILD_ID "\0\0\0\0\0\0\0\0")
const char build_id[8] = { BID[0], BID[1], BID[2], BID[3], BID[4], BID[5],
	BID[6], '\0' };

static struct options options_storage = {
	.steps = 10,
	.particles = 100'000,
	.mass = 1e12,
	.radius = 1e3,
	.threads = 1,
	.seed = 4711,
	.sort_steps = 0,
	.build_mode = BUILD_MODE_MULTI_THREADED,
	.flat = false,
	.verbose = false,
	.theta = 0.3,
	.dt = 0.01,
	.file = nullptr,
	.dump_file = nullptr,
	.no_render = false,
};

const struct options *options = &options_storage;

static error_t parse_ull(const char *name, const char *optarg,
	unsigned long long *ull);
static bool parse_ull_failed(const char *optarg, const char *end,
	unsigned long long *ull);
static error_t print_usage(const char binary[]);

extern error_t
options_parse(int argc, char *argv[argc])
{
	enum {
		OPTION_THETA = 1000,
		OPTION_DT,
		OPTION_FILE,
		OPTION_DUMP,
		OPTION_NO_RENDER
	};

	static const char *short_opts = "t:n:m:r:p:s:o:b:hfv";
	static const char *arg_strs[] = {
		['t'] = "steps",
		['n'] = "num",
		['m'] = "mass",
		['r'] = "radius",
		['p'] = "threads",
		['s'] = "seed",
		['o'] = "optimize",
		['b'] = "build",
		['f'] = "flat",
		['v'] = "verbose",
		[OPTION_THETA] = "theta",
		[OPTION_DT] = "dt",
		[OPTION_FILE] = "file",
		[OPTION_DUMP] = "dump",
		[OPTION_NO_RENDER] = "no-render",
	};

	static const struct option long_opts[] = {
		{ "steps", required_argument, nullptr, 't' },
		{ "num", required_argument, nullptr, 'n' },
		{ "mass", required_argument, nullptr, 'm' },
		{ "radius", required_argument, nullptr, 'r' },
		{ "threads", required_argument, nullptr, 'p' },
		{ "seed", required_argument, nullptr, 's' },
		{ "optimize", required_argument, nullptr, 'o' },
		{ "build", required_argument, nullptr, 'b' },
		{ "flat", no_argument, nullptr, 'f' },
		{ "help", no_argument, nullptr, 'h' },
		{ "verbose", no_argument, nullptr, 'v' },
		{ "theta", required_argument, nullptr, OPTION_THETA },
		{ "dt", required_argument, nullptr, OPTION_DT },
		{ "file", required_argument, nullptr, OPTION_FILE },
		{ "dump", required_argument, nullptr, OPTION_DUMP },
		{ "no-render", no_argument, nullptr, OPTION_NO_RENDER },
		{ 0, 0, 0, 0 },
	};

	union {
		unsigned long long ull;
		scalar_t f;
	} arg;

	error_t error = 0;
	while (true) {
		const int opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);

		/* ... */
		if (opt == -1)
			break;

		switch (opt) {
		case 't':
			if ((error = parse_ull(arg_strs[opt], optarg, &arg.ull)))
				goto out;

			if (arg.ull > UINT_MAX) {
				error = EINVAL;
				goto out;
			}

			options_storage.steps = (unsigned)arg.ull;
			break;
		case 'n':
			if ((error = parse_ull(arg_strs[opt], optarg, &arg.ull)))
				goto out;

			options_storage.particles = (size_t)arg.ull;
			break;
		case 'm':
			break;
		case 'r':
			break;
		case 'p':
			if ((error = parse_ull(arg_strs[opt], optarg, &arg.ull)))
				goto out;

			if (arg.ull > UINT_MAX) {
				error = EINVAL;
				goto out;
			}

			options_storage.threads = (unsigned)arg.ull;
			break;
		case 's':
			break;
		case 'o':
			break;
		case 'b':
			if (strcasecmp(optarg, "multi-threaded") == 0)
				options_storage.build_mode = BUILD_MODE_MULTI_THREADED;
			else if (strcasecmp(optarg, "single-threaded") == 0)
				options_storage.build_mode = BUILD_MODE_SINGLE_THREADED;
			else {
				error = EINVAL;
				goto out;
			}

			break;
		case 'h':
			error = ERROR_EXIT_EARLY;
			goto out;
		case 'v':
			options_storage.verbose = true;
			break;
		case OPTION_FILE:
			options_storage.file = optarg;
			break;
		case OPTION_DUMP:
			options_storage.dump_file = optarg;
			break;
		}
	}

out:
	if (error)
		print_usage(argv[0]);
	return (error);
}

static error_t
parse_ull(const char *name, const char *optarg, unsigned long long *ull)
{
	if (*optarg == '\0')
		return -1;

	char *end;

	*ull = strtoull(optarg, &end, 10);
	if (!parse_ull_failed(optarg, end, ull))
		return (0);

	error_t error = errno ? errno : EINVAL;
	fprintf(stderr, "Invalid argument '%s': '%s' (%s)\n", name, optarg,
		strerror(error));
	return error;
}

static bool
parse_ull_failed(const char *optarg, const char *end, unsigned long long *ull)
{
	return end == optarg || *end != '\0' || *ull == ULLONG_MAX ||
		errno == ERANGE;
}

static error_t
print_usage(const char binary[])
{
	static constexpr char fmt[] = {
#embed "usage.text" suffix(, 0) if_empty(0)
	};

	fprintf(stderr, fmt, binary);
	return ERROR_EXIT_EARLY;
}
