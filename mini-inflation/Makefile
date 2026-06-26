# Makefile for mini-inflation — Cosmic Inflation Physics
# Part of mini-pure-physics / 12. mini-cosmology
#
# References: Baumann, Liddle & Lyth, Dodelson & Schmidt, Planck 2018

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

# Source files
SRC_CORE   = src/inflation_core.c
SRC_POT    = src/inflation_potentials.c
SRC_PERT   = src/inflation_perturbations.c
SRC_OBS    = src/inflation_observables.c
SRC_DYN    = src/inflation_dynamics.c
SRC_REH    = src/inflation_reheating.c
SRC_QUANT  = src/inflation_quantum.c

SRCS = $(SRC_CORE) $(SRC_POT) $(SRC_PERT) $(SRC_OBS) \
       $(SRC_DYN) $(SRC_REH) $(SRC_QUANT)

OBJS = $(SRCS:.c=.o)

# Test
TEST_SRC = tests/test_inflation.c
TEST_BIN = tests/test_inflation

# Examples
EXAMPLES = examples/example_slowroll \
           examples/example_cmb \
           examples/example_potential \
           examples/example_reheating

# Build all: library objects, test, examples
.PHONY: all clean test run-test examples

all: $(OBJS) test examples

# --- Object files ---
src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# --- Test ---
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $(TEST_SRC) $(OBJS) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

run-test: test

# --- Examples ---
examples/example_slowroll: $(OBJS) examples/example_slowroll.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ examples/example_slowroll.c $(OBJS) $(LDFLAGS)

examples/example_cmb: $(OBJS) examples/example_cmb.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ examples/example_cmb.c $(OBJS) $(LDFLAGS)

examples/example_potential: $(OBJS) examples/example_potential.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ examples/example_potential.c $(OBJS) $(LDFLAGS)

examples/example_reheating: $(OBJS) examples/example_reheating.c
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ examples/example_reheating.c $(OBJS) $(LDFLAGS)

examples: $(EXAMPLES)
	@echo "=== All examples built ==="
	@for e in $(EXAMPLES); do echo "Running $$e..."; ./$$e || true; echo; done

# --- Line count ---
lines:
	@echo "include/ + src/ lines:"
	@find include src -name "*.h" -o -name "*.c" | xargs wc -l | tail -1

# --- Audit (SKILL.md §10) ---
audit:
	@echo "=== Filler Detection ==="
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . || echo "  (none found)"
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . || echo "  (none found)"
	@grep -rn "_ext[0-9][^a-z]" --include="*.c" --include="*.h" . || echo "  (none found)"
	@grep -rn "algorithm variant" --include="*.c" . || echo "  (none found)"
	@grep -rn "auxiliary function" --include="*.c" . || echo "  (none found)"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" --include="*.c" --include="*.h" . || echo "  (none found)"
	@echo "=== Line count ==="
	@find include src -name "*.h" -o -name "*.c" | xargs wc -l | tail -1

# --- Clean ---
clean:
	rm -f $(OBJS)
	rm -f $(TEST_BIN)
	rm -f $(EXAMPLES)

# --- Help ---
help:
	@echo "make          — Build library + test + examples"
	@echo "make test     — Build and run test suite"
	@echo "make examples — Build and run all examples"
	@echo "make lines    — Count lines in include/ + src/"
	@echo "make audit    — SKILL.md §10 safety scan"
	@echo "make clean    — Remove built files"
