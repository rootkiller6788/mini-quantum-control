CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libqec.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_qec.c
TEST_BIN = build/test_qec
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))
DEMO_SRCS = $(wildcard demos/*.c)
DEMO_BINS = $(patsubst demos/%.c,build/%,$(DEMO_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lqec $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lqec $(LDFLAGS)

demo: examples $(DEMO_BINS)
	@for f in $(EXAMPLE_BINS); do echo "=== Running $$f ==="; ./$$f; echo ""; done

build/bench_%: benches/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lqec $(LDFLAGS)

bench: all
	$(CC) $(CFLAGS) -o build/bench_qec benches/bench_qec.c -Lbuild -lqec $(LDFLAGS)
	./build/bench_qec

clean:
	rm -rf build
