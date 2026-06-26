# mini-cmb Makefile
# CMB Physics and Cosmology Library

CC      = gcc
CFLAGS  = -Wall -Wextra -O2 -std=c11 -Iinclude
LDFLAGS = -lm

SRC_DIR   = src
INC_DIR   = include
TST_DIR   = tests
EX_DIR    = examples
BLD_DIR   = build

SRCS   = src/cmb_core.c src/cmb_power.c src/cmb_transfer.c src/cmb_primordial.c src/cmb_cosmology.c src/cmb_polarization.c
OBJS   = build/cmb_core.o build/cmb_power.o build/cmb_transfer.o build/cmb_primordial.o build/cmb_cosmology.o build/cmb_polarization.o

.PHONY: all test examples clean check-lines

all: test examples

build:
	mkdir -p build

build/cmb_core.o: src/cmb_core.c include/cmb_core.h | build
	$(CC) $(CFLAGS) -c src/cmb_core.c -o build/cmb_core.o

build/cmb_power.o: src/cmb_power.c include/cmb_power.h | build
	$(CC) $(CFLAGS) -c src/cmb_power.c -o build/cmb_power.o

build/cmb_transfer.o: src/cmb_transfer.c include/cmb_transfer.h include/cmb_core.h | build
	$(CC) $(CFLAGS) -c src/cmb_transfer.c -o build/cmb_transfer.o

build/cmb_primordial.o: src/cmb_primordial.c include/cmb_primordial.h | build
	$(CC) $(CFLAGS) -c src/cmb_primordial.c -o build/cmb_primordial.o

build/cmb_cosmology.o: src/cmb_cosmology.c include/cmb_cosmology.h include/cmb_transfer.h | build
	$(CC) $(CFLAGS) -c src/cmb_cosmology.c -o build/cmb_cosmology.o

build/cmb_polarization.o: src/cmb_polarization.c include/cmb_polarization.h include/cmb_power.h include/cmb_core.h | build
	$(CC) $(CFLAGS) -c src/cmb_polarization.c -o build/cmb_polarization.o

build/test_cmb: $(OBJS) tests/test_cmb.c | build
	$(CC) $(CFLAGS) -o build/test_cmb tests/test_cmb.c $(OBJS) $(LDFLAGS)

test: build/test_cmb
	@echo "=== Running CMB Test Suite ==="
	./build/test_cmb
	@echo "=== Tests Complete ==="

build/example_cmb_blackbody: $(OBJS) examples/example_cmb_blackbody.c | build
	$(CC) $(CFLAGS) -o build/example_cmb_blackbody examples/example_cmb_blackbody.c $(OBJS) $(LDFLAGS)

build/example_power_spectrum: $(OBJS) examples/example_power_spectrum.c | build
	$(CC) $(CFLAGS) -o build/example_power_spectrum examples/example_power_spectrum.c $(OBJS) $(LDFLAGS)

build/example_cosmology: $(OBJS) examples/example_cosmology.c | build
	$(CC) $(CFLAGS) -o build/example_cosmology examples/example_cosmology.c $(OBJS) $(LDFLAGS)

build/example_primordial: $(OBJS) examples/example_primordial.c | build
	$(CC) $(CFLAGS) -o build/example_primordial examples/example_primordial.c $(OBJS) $(LDFLAGS)

examples: build/example_cmb_blackbody build/example_power_spectrum build/example_cosmology build/example_primordial
	@echo "=== All Examples Built ==="

check-lines:
	@wc -l include/*.h src/*.c src/*.lean

clean:
	rm -rf build
	@echo "Cleaned"
