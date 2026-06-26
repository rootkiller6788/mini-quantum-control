CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/liblindblad.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_lindblad.c
TEST_BIN = build/test_lindblad
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))
DEMO_SRC = demos/demo_lindblad_spectrum.c
DEMO_BIN = build/demo_lindblad_spectrum
BENCH_SRC = benches/bench_lindblad.c
BENCH_BIN = build/bench_lindblad

.PHONY: all builddir clean test examples demo bench

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -llindblad $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -llindblad $(LDFLAGS)

demo: all
	$(CC) $(CFLAGS) -o $(DEMO_BIN) $(DEMO_SRC) -Lbuild -llindblad $(LDFLAGS)
	./$(DEMO_BIN)

bench: all
	$(CC) $(CFLAGS) -o $(BENCH_BIN) $(BENCH_SRC) -Lbuild -llindblad $(LDFLAGS)
	./$(BENCH_BIN)

clean:
	rm -rf build