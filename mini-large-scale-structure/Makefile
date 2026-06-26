CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/lss_core.c src/lss_halo.c src/lss_correlation.c src/lss_statistics.c src/lss_models.c src/lss_numerics.c src/lss_struct_impl.c
TESTS = tests/test_lss_core tests/test_lss_halo tests/test_lss_correlation
EXAMPLES = examples/example_power_spectrum examples/example_halo_mass_function examples/example_rsd_bao examples/example_lss_statistics
LIB_OBJS = build/lss_core.o build/lss_halo.o build/lss_correlation.o build/lss_statistics.o build/lss_models.o build/lss_numerics.o build/lss_struct_impl.o

.PHONY: all test clean examples

all: test examples

build/lss_core.o: src/lss_core.c include/lss_core.h include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_core.c -o $@

build/lss_halo.o: src/lss_halo.c include/lss_halo.h include/lss_core.h include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_halo.c -o $@

build/lss_correlation.o: src/lss_correlation.c include/lss_correlation.h include/lss_core.h include/lss_halo.h include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_correlation.c -o $@

build/lss_statistics.o: src/lss_statistics.c include/lss_statistics.h include/lss_core.h include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_statistics.c -o $@

build/lss_models.o: src/lss_models.c include/lss_models.h include/lss_core.h include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_models.c -o $@

build/lss_numerics.o: src/lss_numerics.c include/lss_numerics.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_numerics.c -o $@

build/lss_struct_impl.o: src/lss_struct_impl.c include/lss_core.h include/lss_halo.h include/lss_correlation.h include/lss_models.h
	mkdir -p build
	$(CC) $(CFLAGS) -c src/lss_struct_impl.c -o $@

tests/test_lss_core: tests/test_lss_core.c $(LIB_OBJS)
	$(CC) $(CFLAGS) tests/test_lss_core.c $(LIB_OBJS) -o $@ $(LDFLAGS)

tests/test_lss_halo: tests/test_lss_halo.c $(LIB_OBJS)
	$(CC) $(CFLAGS) tests/test_lss_halo.c $(LIB_OBJS) -o $@ $(LDFLAGS)

tests/test_lss_correlation: tests/test_lss_correlation.c $(LIB_OBJS)
	$(CC) $(CFLAGS) tests/test_lss_correlation.c $(LIB_OBJS) -o $@ $(LDFLAGS)

test: $(TESTS)
	@echo === Running tests ===
	@./tests/test_lss_core
	@echo
	@./tests/test_lss_halo
	@echo
	@./tests/test_lss_correlation
	@echo === All tests complete ===

examples/example_power_spectrum: examples/example_power_spectrum.c $(LIB_OBJS)
	$(CC) $(CFLAGS) examples/example_power_spectrum.c $(LIB_OBJS) -o $@ $(LDFLAGS)

examples/example_halo_mass_function: examples/example_halo_mass_function.c $(LIB_OBJS)
	$(CC) $(CFLAGS) examples/example_halo_mass_function.c $(LIB_OBJS) -o $@ $(LDFLAGS)

examples/example_rsd_bao: examples/example_rsd_bao.c $(LIB_OBJS)
	$(CC) $(CFLAGS) examples/example_rsd_bao.c $(LIB_OBJS) -o $@ $(LDFLAGS)

examples/example_lss_statistics: examples/example_lss_statistics.c $(LIB_OBJS)
	$(CC) $(CFLAGS) examples/example_lss_statistics.c $(LIB_OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)

clean:
	rm -rf build
	rm -f tests/test_lss_core tests/test_lss_halo tests/test_lss_correlation
	rm -f examples/example_power_spectrum examples/example_halo_mass_function
	rm -f examples/example_rsd_bao examples/example_lss_statistics
