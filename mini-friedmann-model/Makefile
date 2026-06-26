CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude -D_USE_MATH_DEFINES -Wno-misleading-indentation -Wno-unused-parameter
LDFLAGS = -lm

SRC = src/friedmann_core.c src/cosmology_params.c src/distances.c src/universe_evolution.c src/cosmology_thermodynamics.c src/cosmology_observables.c src/cosmology_inflation.c
OBJ = $(SRC:.c=.o)
TEST = tests/test_friedmann
EXAMPLES = examples/01_lcdm_universe examples/02_model_comparison examples/03_hubble_tension examples/04_cosmic_timeline

.PHONY: all test examples clean

all: test examples

test: $(TEST)
	@echo Running tests...
	@./$(TEST)

examples: $(EXAMPLES)
	@echo Examples built.

$(TEST): $(OBJ) $(TEST).c
	$(CC) $(CFLAGS) -o $@ $(TEST).c $(OBJ) $(LDFLAGS)

examples/01_lcdm_universe: $(OBJ) examples/01_lcdm_universe.c
	$(CC) $(CFLAGS) -o $@ examples/01_lcdm_universe.c $(OBJ) $(LDFLAGS)

examples/02_model_comparison: $(OBJ) examples/02_model_comparison.c
	$(CC) $(CFLAGS) -o $@ examples/02_model_comparison.c $(OBJ) $(LDFLAGS)

examples/03_hubble_tension: $(OBJ) examples/03_hubble_tension.c
	$(CC) $(CFLAGS) -o $@ examples/03_hubble_tension.c $(OBJ) $(LDFLAGS)

examples/04_cosmic_timeline: $(OBJ) examples/04_cosmic_timeline.c
	$(CC) $(CFLAGS) -o $@ examples/04_cosmic_timeline.c $(OBJ) $(LDFLAGS)

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c -o $@ $<

clean:
	rm -f $(OBJ) $(TEST) examples/01_lcdm_universe examples/02_model_comparison examples/03_hubble_tension examples/04_cosmic_timeline
