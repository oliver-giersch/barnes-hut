#ifdef __linux__
#define _GNU_SOURCE
#endif /* __linux__ */

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stddef.h>
#include <string.h>
#include <unistd.h>

#include <sys/mman.h>
#include <sys/stat.h>

#include "barnes-hut/options.h"
#include "barnes-hut/physics.h"
#include "barnes-hut/types.h"

/* ZBH-PART */
static constexpr uint64_t magic_number = 0x5A42482D50415254;

struct header {
	uint64_t magic;
	uint64_t particle_count;
	uint32_t particle_size;
	float radius;
	struct {
		bool ignore;
		uint8_t build_id[7];
	} version;
};

static error_t validate_header(const struct header *header, size_t len);
static error_t open_dump_file(const char path[static 1]);
static error_t dump_particles(int fd, const struct header *header,
	const struct particle particles[static particle_count]);
static error_t write_all(int fd, size_t len, const char buf[len]);

extern struct particle *
mmap_particle_file(const char path[static 1], error_t *error)
{
	const int fd = open(path, O_RDONLY);
	if (fd == -1)
		goto exit;

	struct stat stat;
	if (fstat(fd, &stat) == -1)
		goto exit;

	const size_t len = (size_t)stat.st_size;
	const int prot = PROT_READ | PROT_WRITE;
#if defined(__linux__)
	const int flags = MAP_ANONYMOUS | MAP_PRIVATE | MAP_FIXED_NOREPLACE |
		MAP_POPULATE;
#elif defined(__FreeBSD__)
	const int flags = MAP_ANONYMOUS | MAP_PRIVATE | MAP_FIXED | MAP_EXCLUSIVE |
		MAP_POPULATE;
#else
	const int flags = MAP_ANONYMOUS | MAP_PRIVATE;
#endif /* __linux__ */

	void *memory = mmap(nullptr, len, prot, flags, fd, 0);
	if (memory == MAP_FAILED)
		goto exit;

	if (len < sizeof(struct header)) {
		*error = EINVAL;
		goto unmap;
	}

	struct header header;
	memcpy(&header, memory, sizeof(struct header));
	if ((*error = validate_header(&header, len)))
		goto unmap;

	particle_count = (size_t)header.particle_count;
	return (struct particle *)((uint8_t *)memory + sizeof(struct header));

unmap:
	munmap(memory, len);
	return nullptr;

exit:
	*error = errno;
	return nullptr;
}

extern error_t
dump_particle_file(const char path[static 1],
	const struct particle particles[static particle_count], scalar_t radius)
{
	struct header header = {
		.magic = magic_number,
		.particle_count = particle_count,
		.particle_size = (uint32_t)sizeof(struct particle),
		.radius = radius,
		.version = { .ignore = true },
	};

	memcpy(&header.version.build_id, build_id, sizeof(build_id) - 1);

	const int fd = open_dump_file(path);
	if (fd < 0)
		return -fd;

	return dump_particles(fd, &header, particles);
}

static error_t
validate_header(const struct header *header, size_t len)
{
	if (header->magic != magic_number)
		return EINVAL;
	if (header->particle_size != sizeof(struct particle))
		return EINVAL;
	const size_t expected = header->particle_count * header->particle_size;
	if (expected < header->particle_count || expected < header->particle_size)
		return EOVERFLOW;
	if (len - sizeof(struct header) != expected)
		return EINVAL;
	if (!isnormal(header->radius))
		return EINVAL;

	char buf[8] = { };
	memcpy(buf, header->version.build_id, sizeof(header->version.build_id));
	if (header->version.ignore && strcmp(build_id, buf))
		return EINVAL;

	return 0;
}

static error_t
open_dump_file(const char path[static 1])
{
	const bool use_stdout = strcmp(path, "-") == 0;
	if (!use_stdout) {
		const int fd = open(path, O_CREAT | O_WRONLY | O_TRUNC | O_DIRECT);
		if (fd == -1)
			return -errno;

		return fd;
	}

	const int fd = STDOUT_FILENO;

	struct stat stat;
	if (fstat(fd, &stat) == -1)
		return fd;

	if (!S_ISREG(stat.st_mode))
		return fd;

	const int flags = fcntl(fd, F_GETFL);
	if (flags == -1)
		return fd;

	(void)fcntl(fd, F_SETFL, flags | O_DIRECT);
	return fd;
}

static error_t
dump_particles(int fd, const struct header *header,
	const struct particle particles[static particle_count])
{
	char buf[sizeof(struct header)];
	error_t error;

	memcpy(buf, (const void *)header, sizeof(buf));
	if ((error = write_all(fd, sizeof(buf), buf)))
		return error;

	const size_t len = sizeof(struct particle) * particle_count;
	if ((error = write_all(fd, len, (const char *)particles)))
		return error;

	return 0;
}

static error_t
write_all(int fd, size_t len, const char buf[len])
{
	size_t bytes = 0;
	while (bytes < len) {
		const ssize_t n = write(fd, buf + bytes, len - bytes);
		if (n == 0)
			return EIO;
		else if (n == -1) {
			if (errno == EINTR)
				continue;
			return errno;
		}

		bytes += (size_t)n;
	}

	return 0;
}

struct tokenizer {
	const char *ptr;
	size_t pos, len;
	char delimiter;
	bool is_done;
};

struct substr {
	const char *ptr;
	size_t len;
};

static inline struct tokenizer tokenizer_init(size_t len, const char str[len],
	char delimiter);
static inline bool tokenizer_next(struct tokenizer *t, struct substr *substr);

static inline struct tokenizer
tokenizer_init(size_t len, const char str[len], char delimiter)
{
	return (struct tokenizer) {
		.ptr = str,
		.len = len,
		.delimiter = delimiter,
		.is_done = false,
	};
}

static inline bool
tokenizer_next(struct tokenizer *t, struct substr *substr)
{
	if (t->is_done)
		return (false);

	const size_t start = t->pos;
	for (; t->pos < t->len; t->pos++) {
		const char c = t->ptr[t->pos];
		if (c != t->delimiter)
			continue;

		goto found;
	}

	t->is_done = true;

found:
	*substr = (struct substr) {
		.ptr = &t->ptr[start],
		.len = t->pos - start,
	};

	return (true);
}
