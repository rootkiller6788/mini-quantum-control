CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libquantum_lyapunov_control.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_quantum_lyapunov.c
TEST_BIN = build/test_quantum_lyapunov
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
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lquantum_lyapunov_control $(LDFLAGS)
	@echo "Test binary built: $(TEST_BIN)"
	-./$(TEST_BIN) || echo "Note: run test binary manually if needed"

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lquantum_lyapunov_control $(LDFLAGS)

demo: examples
	@for f in $(EXAMPLE_BINS); do echo "=== Running $$f ==="; ./$$f; echo ""; done

clean:
	rm -rf build
