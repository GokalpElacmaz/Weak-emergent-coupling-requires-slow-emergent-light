CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra
LDFLAGS ?= -lm

all: gfmc

gfmc: gfmc.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f gfmc

.PHONY: all clean
