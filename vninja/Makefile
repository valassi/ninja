# Copyright (C) 2026 CERN.
# Licensed under the GNU General Public License (version 3 or later), as Ninja.
# Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
# Developed within project MadVfold (arXiv:2609.23500).
#
# Build the Ninja replay program against an installed libninja, by default
# the one of a MadGraph HEPTools installation, i.e. the library that MadLoop
# itself used to write the dump (then the replay must be bit-identical):
#   make NINJA_LIBDIR=<MadGraph dir>/HEPTools/lib

NINJA_LIBDIR ?= $(error Set NINJA_LIBDIR to the directory of libninja.so, e.g. <MadGraph dir>/HEPTools/lib)
CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra

all: ninja_replay

ninja_replay: ninja_replay.cc
	$(CXX) $(CXXFLAGS) -o $@ $< -L$(NINJA_LIBDIR) -Wl,-rpath,$(NINJA_LIBDIR) -lninja -lgfortran -lquadmath

clean:
	rm -f ninja_replay

.PHONY: all clean
