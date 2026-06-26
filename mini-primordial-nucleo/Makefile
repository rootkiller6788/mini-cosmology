CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g
INCLUDES = -Iinclude
LDFLAGS = -lm

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
DEPS = $(wildcard $(INCDIR)/*.h)

TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all test examples clean

all: $(OBJS)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(DEPS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(BUILDDIR):
	@mkdir -p $(BUILDDIR)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo Running $$t...; ./$$t || exit 1; done
	@echo All tests passed.

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLE_BINS)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ $(LDFLAGS)

clean:
	@rm -rf $(BUILDDIR)
	@echo Cleaned.
