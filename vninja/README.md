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

## Step 18c: vninja, a SIMD Ninja over the loop groups of one point

vninja is Ninja compiled with SIMD types, `Real=RealV` and
`Complex=ComplexV` (`simd.hh`, VNINJA_W lanes of doubles, default 4 for
AVX2), in namespace `vninja`. As for quadninja, its sources are generated
from Ninja's with sed (`genvsources.sed`), and `vtypes.hh` replaces
`ninja/types.hh`. Each lane evaluates one Ninja call; the calls batched
together must be of the same class (number of loop propagators, rank,
pattern of zero masses), as are many of the loop groups of one MadLoop
phase-space point (e.g. eebbbb: 114 groups in 16 classes per stability
pass, 95% of the lanes used with 4 lanes).

- Every lane does exactly the operations of scalar Ninja: complex division
  reproduces gcc's inline division of `-fcx-fortran-rules`, complex
  abs/sqrt/log call the scalar library lane by lane, and there is no FMA
  contraction (`-ffp-contract=off`).
- Data-dependent branches: a comparison gives a `MaskV`, whose conversion
  to bool takes lane 0 and flags a divergence if the lanes disagree; the
  batch is then evaluated lane by lane with scalar Ninja. The few branches
  that diverged in practice are computed lane by lane instead (sed rules:
  `sign` in basis.cc, the largest invariant in ninja_implem.cxx, the square
  roots in spinors.cc). Compile with `-DVNINJA_DEBUG_DIVERGENCE -g` to count
  the divergences by branch (`vninja_print_counters`).
- The master integrals of each lane come from the scalar Ninja integral
  library (OneLOop with its cache), see `vninja_scalar.cc`.
- Higher-rank calls (rank = n+1) and failed evaluations go to scalar Ninja.

The C API is in `vninja_batch.h`. Build and replay:
```
./buildNinja.sh <MadGraph dir>
make vninja [VNINJA_W=4]
./vninja_replay_w4 [-s] [-r nrepeat] /path/to/ninja.dump   # -s: scalar Ninja (VS)
```
`vninja_replay` groups the calls of each stability pass by class and
evaluates them in batches, in the order of the dump.

Results for the eebbbb dump of step 18a (53352 calls): no fallbacks to
scalar, 8.1 us per call in VN with 4 lanes vs 12.2 us in VS (1.5x; the
scalar master integrals and malloc/free are now about 40% of the time),
and all calls are bit-identical to the dump except 2 (relative difference
1.8e-14). These 2 come from the integral cache of Ninja's OneLOop interface:
the key of the box integrals does not include p4 (avholo_interface.cc:
`BoxArgsCM args = {{p1,p2,p3,p12,p23},...}`), so two boxes that differ only
in p4 share a cache entry, and which value is served depends on the order of
the calls. With p4 in the key (an experiment, not in this repository), scalar
Ninja itself changes 170 of the 53352 results (relative differences up to
2.3e-9), and VN is then bit-identical to VS for all calls.

## Step 18e: no malloc/free in the vninja calls

The arrays that Ninja allocates in each call (the cuts, their partitions,
the tensors of `TensorNumerator`) come from a memory pool (`vpool.hh`, per
thread free lists by size class; `genvsources.sed` replaces the `new[]` and
`delete[]` of these arrays). For the eebbbb dump: 7.6 us per call in VN
(was 8.1), results unchanged. The remaining malloc/free (about 2% of the
replay time) are the nodes of the integral cache in scalar Ninja.
