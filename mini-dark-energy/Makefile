CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm
SRCS = src/dark_energy_model.c src/cosmology_params.c src/distance_measures.c src/equation_of_state.c src/perturbation_theory.c src/statistics.c src/friedmann_evolution.c src/hubble_tension.c src/supernova_cosmology.c
OBJS = $(SRCS:.c=.o)

.PHONY: all clean test examples

all: test examples

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

tests/test_dark_energy: $(OBJS) tests/test_dark_energy.c
	$(CC) $(CFLAGS) $(OBJS) tests/test_dark_energy.c -o $@ $(LDFLAGS)

test: tests/test_dark_energy
	./tests/test_dark_energy

examples/example_lcdm_hubble: $(OBJS) examples/example_lcdm_hubble.c
	$(CC) $(CFLAGS) $(OBJS) examples/example_lcdm_hubble.c -o $@ $(LDFLAGS)

examples/example_cpl_scan: $(OBJS) examples/example_cpl_scan.c
	$(CC) $(CFLAGS) $(OBJS) examples/example_cpl_scan.c -o $@ $(LDFLAGS)

examples/example_sn_fit: $(OBJS) examples/example_sn_fit.c
	$(CC) $(CFLAGS) $(OBJS) examples/example_sn_fit.c -o $@ $(LDFLAGS)

examples: examples/example_lcdm_hubble examples/example_cpl_scan examples/example_sn_fit

clean:
	rm -f $(OBJS) tests/test_dark_energy examples/example_lcdm_hubble examples/example_cpl_scan examples/example_sn_fit
