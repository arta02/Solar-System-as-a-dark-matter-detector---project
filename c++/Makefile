# Set REBOUND_SRC to the path of the REBOUND source directory with rebound.h
<<<<<<< Updated upstream
REBOUND_SRC=$(HOME)/projects/rebound/src
CXX=gcc
CXXFLAGS=-O3 -std=c99 -Wall -Wextra -pedantic
=======
REBOUND_SRC ?= $(HOME)/rebound/src
CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pedantic
>>>>>>> Stashed changes

.PHONY: all clean
all: rebound_driver

rebound_driver: rebound_driver.c
	$(CXX) $(CXXFLAGS) -I$(REBOUND_SRC) $< -L$(REBOUND_SRC) -Wl,-rpath,$(REBOUND_SRC) -lrebound -lm -o $@

clean:
	rm -f rebound_driver
