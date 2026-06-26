CC = gcc
CFLAGS = -std=c11 -O2 -Wall -Wextra -pedantic -Iinclude
LDFLAGS = -lm

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
TESTS = $(wildcard $(TESTDIR)/*.c)
TESTBINS = $(TESTS:$(TESTDIR)/%.c=$(BUILDDIR)/%_test)
EXAMPLES = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLEBINS = $(EXAMPLES:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/%_example)

.PHONY: all test examples clean

all: $(OBJS)
	@echo "All source files compiled successfully."
	@echo "Run 'make test' for tests, 'make examples' for examples."

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/%_test: $(TESTDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BUILDDIR)/%_example: $(EXAMPLEDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TESTBINS)
	@for t in $(TESTBINS); do echo "Running $$t..."; $$t || exit 1; done
	@echo "All tests passed."

examples: $(EXAMPLEBINS)
	@for e in $(EXAMPLEBINS); do echo "Running $$e..."; $$e || exit 1; done
	@echo "All examples completed."

clean:
	rm -rf $(BUILDDIR)
