# Copyright (C) 2026 CERN.
# Licensed under the GNU General Public License (version 3 or later), as Ninja.
# Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
# Developed within project MadVfold (arXiv:2609.23500).
#
# 1. The Ninja replay program (step 18a), built against an installed libninja,
#    e.g. the one of a MadGraph HEPTools installation, i.e. the library that
#    MadLoop itself used to write the dump (then the replay is bit-identical):
#      make ninja_replay NINJA_LIBDIR=<MadGraph dir>/HEPTools/lib

CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra

all: ninja_replay

ninja_replay: ninja_replay.cc dump_reader.h
	@if [ "$(NINJA_LIBDIR)" == "" ]; then echo "ERROR! Set NINJA_LIBDIR"; exit 1; fi
	$(CXX) $(CXXFLAGS) -o $@ $< -L$(NINJA_LIBDIR) -Wl,-rpath,$(NINJA_LIBDIR) -lninja -lgfortran -lquadmath

clean:
	rm -f ninja_replay ninja_replay_local

.PHONY: all clean
