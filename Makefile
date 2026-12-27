REBOUND_SRC=$(HOME)/rebound/rebound-c-src/src
CXX=gcc
CXXFLAGS=-O3 -std=c99 -Wall -Wextra -pedantic

.PHONY: all clean
all: flyby_c

flyby_c: flybys.c
	$(CXX) $(CXXFLAGS) -I$(REBOUND_SRC) $< -L$(REBOUND_SRC) -Wl,-rpath,$(REBOUND_SRC) -lrebound -lm -o $@
flyby_optimized: flybys.c
	$(CXX) $(CXXFLAGS) -DNO_STAR_STAR -I$(REBOUND_SRC) $< -L$(REBOUND_SRC) -Wl,-rpath,$(REBOUND_SRC) -lrebound -lm -o $@

clean:
	rm -f flyby_c

