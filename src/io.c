#include <errno.h>
#include <fcntl.h>

#include <sys/mman.h>
#include <sys/stat.h>

#include "barnes-hut/physics.h"
#include "barnes-hut/types.h"

extern struct particle *
mmap_file(const char path[], error_t *error)
{
	const int fd = open(path, O_RDONLY);
	if (fd == -1)
		goto exit;

	struct stat stat;
	if (fstat(fd, &stat) == -1)
		goto exit;

	const size_t len = (size_t)stat.st_size;
	void *memory = mmap(nullptr, len, PROT_READ | PROT_WRITE,
		MAP_ANONYMOUS | MAP_PRIVATE | MAP_FIXED, fd, 0);
	if (memory == MAP_FAILED)
		goto exit;

	// parse header, "override" options ... somehow

exit:
	*error = errno;
	return nullptr;
}

static void
parse_header(size_t len, const char header[static len])
{
	size_t i = 0;
	for (; i < len; i++) {
		if (header[i] == ',')
			;
	}
}
