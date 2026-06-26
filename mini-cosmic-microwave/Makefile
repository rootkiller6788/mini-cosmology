# Makefile for mini-cosmic-microwave

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
CFLAGS += -Wno-misleading-indentation -Wno-unused-parameter -Wno-unused-variable
LDFLAGS = -lm

SRC = $(wildcard src/*.c)
OBJ = $(SRC:.c=.o)

.PHONY: all clean test

all: libcmb.a

libcmb.a: $(OBJ)
	ar rcs $@ $^

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

test: libcmb.a tests/test_blackbody.c
	$(CC) $(CFLAGS) tests/test_blackbody.c -L. -lcmb $(LDFLAGS) -o tests/test_blackbody
	./tests/test_blackbody
	@echo "Tests passed."

examples: libcmb.a examples/example_cmb_spectrum.c examples/example_sz_effect.c examples/example_recombination.c
	$(CC) $(CFLAGS) examples/example_cmb_spectrum.c -L. -lcmb $(LDFLAGS) -o examples/example_cmb_spectrum
	$(CC) $(CFLAGS) examples/example_sz_effect.c -L. -lcmb $(LDFLAGS) -o examples/example_sz_effect
	$(CC) $(CFLAGS) examples/example_recombination.c -L. -lcmb $(LDFLAGS) -o examples/example_recombination
	@echo "Examples built."

clean:
	rm -f src/*.o libcmb.a tests/test_blackbody examples/*.exe examples/example_cmb_spectrum examples/example_sz_effect examples/example_recombination _gen.py

check: test
	@echo "make check passed."
