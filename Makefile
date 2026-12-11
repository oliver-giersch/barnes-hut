include options.mk

# 1. Reproducible override: Uses environment/CLI GIT_REV if set, otherwise queries git
BUILD_ID ?= $(shell git rev-parse --short HEAD 2>/dev/null || echo unknown)

CFLAGS := --std=c23 -Werror -Wall -Wpedantic -MMD -g
CDEFS  := -D_DEFAULT_SOURCE -DBUILD_ID="\"$(BUILD_ID)\""

OPTFLAGS := -O3 -march=native -mtune=native -fno-math-errno -fno-trapping-math

SRC := src/io.c src/main.c src/options.c src/physics.c src/thread.c
INC := -I./include
#-lpthread -lm? (-lhwloc)
LIB := -lm
OBJ := $(SRC:src/%.c=obj/%.o)
DEP := $(SRC:src/%.c=obj/%.d)

all: barnes-hut

barnes-hut: $(OBJ)
	$(CC) $(LDFLAGS) $(LIB) $(OBJ) -o $@

$(OBJ): obj/%.o: src/%.c | obj
	$(CC) $(CFLAGS) $(INC) $(CDEFS) -c $< -o $@

obj:
	mkdir -p $@

-include $(DEP)

clean:
	rm -r barnes-hut obj 2> /dev/null || true

.PHONY: all clean
