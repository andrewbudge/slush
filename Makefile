CC      ?= cc
CFLAGS  ?= -O3 -g -std=c11 -Wall -Wextra -Wpedantic -D_GNU_SOURCE
CPPFLAGS += -Isrc -Ideps
LDLIBS  += -pthread
LDLIBS  += -lz

ZSTD_CFLAGS := $(shell pkg-config --cflags libzstd 2>/dev/null)
ZSTD_LIBS   := $(shell pkg-config --libs libzstd 2>/dev/null)
CPPFLAGS    += $(ZSTD_CFLAGS)
LDLIBS      += $(ZSTD_LIBS)

# SIMD alignment: ksw2 (minimap2's SSE2 kernel) is the default backend.
# Scalar DP handles local mode, nucleotide, and over-budget cases.
# The AVX2 gg2 kernel is runtime-dispatched in src/align.c and must
# never leak into the global flags: only its TU gets -mavx2 (x86 only;
# elsewhere the TU compiles to a stub returning "unavailable").
KSW2_SRCS = deps/ksw2_gg2.c deps/ksw2_gg2_sse.c deps/ksw2_extz2_sse.c deps/ksw2_gg2_avx2.c deps/ksw2_extz2_avx2.c
UNAME_M := $(shell uname -m)
ifneq ($(filter $(UNAME_M),i386 i486 i586 i686 x86_64 amd64),)
deps/ksw2_gg2_avx2.o: CFLAGS += -mavx2
deps/ksw2_extz2_avx2.o: CFLAGS += -mavx2
endif
KSW2_OBJS = $(KSW2_SRCS:.c=.o)

CORE_SRCS = src/util.c src/cli.c src/config.c src/profile.c src/sketch.c src/index.c src/info.c src/search.c src/align.c src/build.c src/db.c
DEPS_SRCS = deps/xxhash.c
CORE_OBJS = $(CORE_SRCS:.c=.o)
DEPS_OBJS = $(DEPS_SRCS:.c=.o)
TEST_GOLDEN = tests/test_golden.o
TEST_BINS = tests/test_smoke tests/test_sketch tests/test_index tests/test_profile

.PHONY: all check check-bio check-mem update-golden clean
all: slush

slush: src/main.o $(CORE_OBJS) $(DEPS_OBJS) $(KSW2_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

tests/test_%: tests/test_%.o $(TEST_GOLDEN) $(CORE_OBJS) $(DEPS_OBJS) $(KSW2_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

# Pattern-rule prerequisites are intermediates by default; keep the
# test objects (and their .d files) around between builds.
.SECONDARY: $(TEST_BINS:=.o)

# Header deps come from -MMD-generated .d files (included below), so
# touching one header rebuilds only its dependents, not everything.
%.o: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

check: slush $(TEST_BINS)
	./tests/test_smoke
	./tests/test_sketch
	./tests/test_index
	./tests/test_profile
	./tests/ab/index.sh
	./tests/ab/search.sh

update-golden: slush
	./tests/ab/update-golden.sh

check-bio: slush
	./tests/bio/ab.sh

check-mem: slush $(TEST_BINS)
	./tools/memcheck.sh ./tests/test_smoke
	./tools/memcheck.sh ./tests/test_sketch
	./tools/memcheck.sh ./tests/test_index
	./tools/memcheck.sh ./slush compare --header-format pipe tests/fixtures/queries.faa tests/fixtures/small.slsh /dev/null
	./slush createdb tests/fixtures/refs.faa /tmp/opencode/slush-memcheck.slshdb 2>/dev/null
	./tools/memcheck.sh ./slush search --header-format pipe tests/fixtures/align-queries.faa /tmp/opencode/slush-memcheck.slshdb /dev/null
	./tools/memcheck.sh ./slush index --header-format pipe --bucket-bits 12 tests/fixtures/refs.faa /tmp/opencode/slush-memcheck.slsh

clean:
	rm -f slush $(TEST_BINS) $(CORE_OBJS) $(DEPS_OBJS) $(KSW2_OBJS) $(TEST_GOLDEN) src/main.o $(TEST_BINS:=.o) $(CORE_OBJS:.o=.d) $(DEPS_OBJS:.o=.d) $(KSW2_OBJS:.o=.d) $(TEST_GOLDEN:.o=.d) src/main.d $(TEST_BINS:=.o.d)

-include $(CORE_OBJS:.o=.d) $(DEPS_OBJS:.o=.d) $(KSW2_OBJS:.o=.d) $(TEST_GOLDEN:.o=.d) src/main.d $(TEST_BINS:=.o.d)
