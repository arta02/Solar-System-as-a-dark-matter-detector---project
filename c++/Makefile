# Set REBOUND_SRC to the path of the REBOUND source directory with rebound.h
REBOUND_SRC=$(HOME)/projects/rebound/src
CXX=gcc
CXXFLAGS=-O3 -std=c99 -Wall -Wextra -pedantic

.PHONY: all clean
all: rebound_driver

rebound_driver: rebound_driver.c
	$(CXX) $(CXXFLAGS) -I$(REBOUND_SRC) $< -L$(REBOUND_SRC) -Wl,-rpath,$(REBOUND_SRC) -lrebound -lm -o $@

clean:
	rm -f rebound_driver
