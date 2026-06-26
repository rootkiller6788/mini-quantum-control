CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -Wno-error -Wno-unused-variable -Wno-unused-function -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libqoc.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_assert.c
TEST_BIN = build/test_assert

.PHONY: all builddir clean test examples demo bench

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lqoc $(LDFLAGS)
	./$(TEST_BIN)

examples: all
	$(CC) $(CFLAGS) -o build/example_grape examples/example_grape_twolevel.c -Lbuild -lqoc $(LDFLAGS)
	$(CC) $(CFLAGS) -o build/example_krotov examples/example_krotov_transfer.c -Lbuild -lqoc $(LDFLAGS)
	$(CC) $(CFLAGS) -o build/example_brachistochrone examples/example_brachistochrone.c -Lbuild -lqoc $(LDFLAGS)
	@echo "=== Running example_grape ==="
	./build/example_grape
	@echo ""
	@echo "=== Running example_krotov ==="
	./build/example_krotov
	@echo ""
	@echo "=== Running example_brachistochrone ==="
	./build/example_brachistochrone

demo: all
	$(CC) $(CFLAGS) -o build/demo_overview demos/demo_overview.c -Lbuild -lqoc $(LDFLAGS)
	./build/demo_overview

bench: all
	$(CC) $(CFLAGS) -o build/bench_core benches/bench_core.c -Lbuild -lqoc $(LDFLAGS)
	./build/bench_core

clean:
	rm -rf build