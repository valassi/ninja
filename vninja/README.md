# vninja: towards a vectorized Ninja

Tools for the vectorized Ninja project (SIMD, and later GPU, one-loop
integrand reduction for MadLoop/MadVfold virtuals, arXiv:2609.23500).

## Step 18a: replay harness

To develop and test Ninja outside MadGraph, the real calls made by MadLoop
are dumped from a MadGraph NLO process and replayed here.

1. Dump. Patch the MadLoop interface of a generated process (optimized loop
   output, Ninja reduction), rebuild it, and run it with `VNINJA_DUMP` set:
   ```
   ./patchCTinterface.py <procdir>/SubProcesses/P0_*/V0_*/CT_interface.f
   # rebuild: make -C <procdir>/SubProcesses/P0_* madevent_mintMC
   VNINJA_DUMP=/path/to/ninja.dump [VNINJA_DUMP_MAXCALLS=1000000] <run madevent>
   ```
   Each double-precision `NINJA_TENSOR_EVALUATE` call (inputs as passed to
   Ninja, and its results) and each `CLEAR_CACHES` (one per phase-space
   point) is written to the dump (the layout is documented in
   `patchCTinterface.py`). The patch keeps `.orig` copies of the two files.

2. Replay. Build `ninja_replay` against a libninja and replay the dump:
   ```
   make NINJA_LIBDIR=<MadGraph dir>/HEPTools/lib
   ./ninja_replay [-n maxcalls] [-r nrepeat] [-q] /path/to/ninja.dump
   ```
   It reports the number of calls whose results are not bit-identical to
   those in the dump (which must be 0 with the library that MadLoop used),
   the replay time, and the calls and time per (nloopline, rank) class.
   The exit code is 0 only if all results and return statuses agree.

## Step 18c: building Ninja like MadGraph's HEPTools

`buildNinja.sh <MadGraph dir> [<builddir>]` builds this repository's Ninja
with the configuration of MadGraph's HEPTools installer (OneLOop from
`<MadGraph dir>/HEPTools/oneloop`, higher rank, quadninja,
`-O2 -fcx-fortran-rules -fno-exceptions -fno-rtti`), always from scratch,
out of the git tree (default builddir: `build_LOCALCLAUDE`, gitignored).
A replay of an eebbbb dump against this build is bit-identical to the dump.
