CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -Wno-misleading-indentation -Wno-unused-parameter -Wno-unused-variable -Wno-unused-function -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libquantum_gate_synthesis.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_gate_synthesis.c
TEST_BIN = build/test_gate_synthesis
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lquantum_gate_synthesis $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lquantum_gate_synthesis $(LDFLAGS)

demo: examples
	@for f in $(EXAMPLE_BINS); do echo "=== Running $$f ==="; ./$$f; echo ""; done

clean:
	rm -rf build
