SOURCES  = $(shell find src/ -name '*.c')
OBJECTS  = $(patsubst src/%.c,build/objects/%.o,$(SOURCES))
DEPS     = $(patsubst %.o,%.d,$(OBJECTS))
COMMANDS = $(patsubst %.o,%.json,$(OBJECTS))

all: build-debug

# Generate .d files to recompile when header files change.
CPPFLAGS += -MMD -MP
# Set C standard to 17, parse openmp directives and enable some stricter
# diagnostics.
CFLAGS   += -std=c17 -pedantic -Wall -Wcast-qual -Wconversion -Wextra -Wmissing-prototypes -Wnull-dereference -Wshadow
# Link to openmp library and libm (used by the benchmark statistics).
LDFLAGS  += -lm

# Include the header files generated with -MMD in $CPPFLAGS.
-include $(DEPS)

# Add debug symbols and sanitizations to detect leaks and undefined behaviour.
build-debug: CFLAGS += -g -fsanitize=address -fsanitize=undefined
build-debug: LDFLAGS += -fsanitize=address -fsanitize=undefined
build-debug: build/out

# Used in the PBS script to allow runtime selection of the OpenMP scheduling.
# Disabled by default since the OpenMP version in Alpine doesn't support
# dynamic schedules.
ifeq ($(COUNT_TRIANGLES_SCHED_TYPE_RUNTIME),true)
CPPFLAGS += -D COUNT_TRIANGLES_SCHED_TYPE=runtime
endif

# Allow to disable OpenMP to obtain a sequential baseline program by setting
# ENABLE_OPENMP=false before running make.
ifneq ($(ENABLE_OPENMP),false)
CFLAGS += -fopenmp
LDFLAGS += -fopenmp
endif

# Allow to run without re-orienting the edges by degree by setting
# ORIENT_BY_DEGREE=false before running make.
ifneq ($(ORIENT_BY_DEGREE),false)
CPPFLAGS += -D ORIENT_BY_DEGREE
endif
ifeq ($(ORIENT_BY_DEGREE_DESCENDING),true)
CPPFLAGS += -D ORIENT_BY_DEGREE_DESCENDING
endif

ifeq ($(CC),clang)
LDFLAGS += -lomp -fuse-ld=lld -rtlib=compiler-rt -unwindlib=libunwind
# Generate compile commands (for IDE autocomplete) only if Clang is used. GCC
# doesn't support it.
build-debug: CPPFLAGS += -MJ $(@:%.o=%.json)
build-debug: build/compile_commands.json
else
LDFLAGS += -lgomp
endif

# Disable assert macros.
build-release: CPPFLAGS += -D NDEBUG
# Enable compiler optimizations.
build-release: CFLAGS += -O3 -march=native
# Strip the debug symbols.
build-release: LDFLAGS += -s
build-release: build/out
	@echo "Compiled with:"
	@echo "  CPPFLAGS = $(CPPFLAGS)"
	@echo "  CFLAGS = $(CFLAGS)"
	@echo "  LDFLAGS = $(LDFLAGS)"

# Link the executable.
build/out: $(OBJECTS) build/link_flags.txt
	@echo "LD $@"
	@$(CC) $(LDFLAGS) $(OBJECTS) -o $@

# Create object and compile_commands files for each source file.
build/objects/%.o build/objects/%.json: src/%.c build/compile_flags.txt
	@echo "CC $@"
	@mkdir -p $(dir $@)
	@$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

# Takes build/objects/%.json fragments and concatenates them into a json array.
# The first sed substitution adds [\n at the start of the file and the second
# removes the trailing comma and adds \n] at the end.
build/compile_commands.json: $(COMMANDS)
	@echo "GEN $@"
	@sed -e '1s/^/[\n/' -e '$$s/,$$/\n]/' $(COMMANDS) > $@

# Detect when LDFLAGS change and write them to a file, so that it can be used as
# a target dependency to trigger re-linkage.
#
# echo "__empty__" is used to avoid rebuilding when the flags are empty.
NEW_LINK_FLAGS = $(LDFLAGS)
OLD_LINK_FLAGS = $(shell cat build/link_flags.txt 2>/dev/null || echo "__empty__")
build/link_flags.txt: ALWAYS
	@mkdir -p $(dir $@)
	@if [ "$(NEW_LINK_FLAGS)" != "$(OLD_LINK_FLAGS)" ] ; then \
		echo "GEN $@"; \
		echo "$(NEW_LINK_FLAGS)" > $@; \
	fi

# Detect when CPPFLAGS or CFLAGS change and write them to a file so that it can
# be used as a target dependency to trigger re-compilation.
#
# echo "__empty__" is used to avoid rebuilding when the flags are empty.
NEW_COMPILE_FLAGS = $(CPPFLAGS) $(CFLAGS)
OLD_COMPILE_FLAGS = $(shell cat build/compile_flags.txt 2>/dev/null || echo "__empty__")
build/compile_flags.txt: ALWAYS
	@mkdir -p $(dir $@)
	@if [ "$(NEW_COMPILE_FLAGS)" != "$(OLD_COMPILE_FLAGS)" ] ; then \
		echo "GEN $@"; \
		echo "$(NEW_COMPILE_FLAGS)" > $@; \
	fi

clean:
	@rm -rf .cache/ build/

clang-format/fix:
	@clang-format -i $(SOURCES)
clang-format/check:
	@clang-format --dry-run --Werror $(SOURCES)
clang-tidy/check:
	@clang-tidy -p build/ --use-color $(SOURCES)

# Used to force file-generating targets to always run.
ALWAYS:
.PHONY: clean clang-format/fix clang-format/check clang-tidy/check ALWAYS
