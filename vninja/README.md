# vninja: towards a vectorized Ninja

Tools for the vectorized Ninja project (SIMD, and later GPU, one-loop
integrand reduction for MadLoop/MadVfold virtuals, arXiv:2609.23500).

**Status: preliminary.** vninja is a first prototype, developed and tested
for a few processes only (e+e- -> b b~ b b~, e+e- -> mu+ mu- b b~ g,
p p -> t t~ j j). It is bit-identical to scalar Ninja in all tests made so
far (except with the optional `sym` cache of the master integrals, see step
18h), but it has not been validated beyond them: users must check their own
results against scalar Ninja (MadVfold mode VS).

Licence: vninja is part of this fork of Ninja and, as Ninja, is distributed
under the GNU General Public License (version 3 or later). MadVfold (LGPL)
does not link to it: it loads `libvninja_<backend>.so` at runtime with
dlopen, only if mode VN or VM is requested.

## Quick start: the vninja libraries for MadVfold

vninja must be built against the same version and configuration of Ninja
as the one in the `HEPTools` of the MadGraph installation that runs the
process (Ninja 1.2.1 with OneLOop, higher rank and quadninja, installed by
MadGraph the first time that an NLO process is generated): at runtime, its
references to scalar Ninja are resolved by the libninja that madevent is
linked to. `buildNinja.sh` checks this.
```
git clone -b <tag> <this repository> ninja-vninja
cd ninja-vninja/vninja
./buildNinja.sh <MadGraph dir>      # scalar Ninja, as in HEPTools, in ../build
make vninja-all                     # libvninja_{avx2,512y,512z}.so (serial)
make install PREFIX=/path/to/vninja # copy the three libraries
```
Then, to run a MadVfold process directory (or gridpack) in mode VN or VM:
```
export ENV_VFOLD_VNINJA_BASE=/path/to/vninja
export ENV_VFOLD_VIRT_MODE=VM       # or VN (vninja only)
```
The backend is `ENV_VFOLD_VNINJA_BACKEND` (`avx2`, `512y` or `512z`), or
else that of cudacpp (`ENV_VFOLD_CUDACPP_BACKEND`); a CPU with AVX2 (and
AVX512 for 512y and 512z) is needed. `vninja_version()` returns the version
of the library, e.g. `vninja 0.0.1 (Ninja 1.2.1, backend avx2)`.

The rest of this file describes the development steps (18a to 19a, as in
MadVfold), including the replay harness used to validate vninja.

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
out of the git tree (default builddir: `build`, gitignored).
A replay of an eebbbb dump against this build is bit-identical to the dump.

## Step 18c: vninja, a SIMD Ninja over the loop groups of one point

vninja is Ninja compiled with SIMD types, `Real=RealV` and
`Complex=ComplexV` (`simd.hh`, VNINJA_W lanes of doubles, 4 for AVX2), in namespace `vninja`. As for quadninja, its sources are generated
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
  roots and the momenta along z in spinors.cc). Compile with
  `-DVNINJA_DEBUG_DIVERGENCE -g` to count the divergences by branch
  (`vninja_print_counters`).
- The master integrals of each lane come from the scalar Ninja integral
  library (OneLOop with its cache), see `vninja_scalar.cc`.
- Higher-rank calls (rank = n+1) and failed evaluations go to scalar Ninja.

The C API is in `vninja_batch.h`. Build and replay:
```
./buildNinja.sh <MadGraph dir>
make vninja [VNINJA_BACKEND=avx2|512y|512z]   # or make vninja-all (step 18f)
./vninja_replay_avx2 [-s] [-r nrepeat] /path/to/ninja.dump   # -s: scalar Ninja (VS)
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

## Step 18f: SIMD backends chosen at runtime

As for cudacpp, there is one library per SIMD backend, with the same
compiler flags as cudacpp: `libvninja_avx2.so` (4 lanes, `-march=haswell`),
`libvninja_512y.so` (4 lanes, `-march=skylake-avx512
-mprefer-vector-width=256`) and `libvninja_512z.so` (8 lanes,
`-march=skylake-avx512 -mprefer-vector-width=512`), all built by
`make vninja-all`. MadVfold loads `ENV_VFOLD_VNINJA_BASE/libvninja_<backend>.so`,
where the backend is `ENV_VFOLD_VNINJA_BACKEND`, or else that of cudacpp
(`ENV_VFOLD_CUDACPP_BACKEND`).

All backends are built without FMA contraction (`-ffp-contract=off`), and
they all give the same results as in step 18c (bit-identical to scalar Ninja
except for the 2 calls affected by the box cache key). For the eebbbb dump
(Cascade Lake VM, 4 cores): 7.5 us per call for avx2 and 512y, 11.7 us for
512z (79% of the 8 lanes used, and the master integrals are scalar, lane by
lane), 12.3 us in VS. With FMA (`VFPFLAGS=-ffp-contract=fast`, tests only),
avx2 takes 7.2 us per call (4% faster), but 52366 of the 53352 calls are no
longer bit-identical to scalar Ninja (relative differences of the finite parts
mostly 1e-16 to 1e-13, up to 1e-4 for a few calls).

## Step 18h: a symmetric cache of the master integrals (optional)

Scalar Ninja has a cache of the OneLOop integrals, with their exact arguments
as key, which MadLoop empties for each phase-space point. vninja uses it by
default. `vmicache.hh` (included by `vninja_scalar.cc`) is an optional cache
that replaces it for the calls evaluated by vninja (scalar Ninja itself does
not change), chosen at runtime with `ENV_VFOLD_VNINJA_MICACHE`:

- `scalar` (default): the cache of scalar Ninja;
- `exact`: an own cache with the exact arguments as key. It is not faster than
  that of scalar Ninja, and is the reference for `sym`;
- `sym`: if the exact arguments are not found, look for an integral that is
  the same by symmetry. A scalar integral depends only on the masses of its
  propagators and on the invariants of each pair of them, not on their order:
  `sym` looks for the same masses and the same invariants within 1e-12
  (relative), for any order of the propagators (6 for triangles, 24 for
  boxes; bubbles only in the same order, as B1 and B11 are not symmetric).

Unlike that of scalar Ninja, the box key of `exact` and `sym` includes p4
(this changes 170 of the 53352 calls of the eebbbb dump, by up to 2.3e-9).
The cache is emptied by `vninja_clear_integral_cache()`, which MadVfold calls
for each pass of the stability test, so that the two passes do not share
integrals (`vninja_replay -p` empties it only for each point).

Why: in the eebbbb dump the cache of scalar Ninja hits for 56% of the
triangles, 36% of the boxes and 92% of the bubbles, and 85% of the integral
time is in the misses, not in the lookups. About 60% of the integrals computed
are the same as others by symmetry, up to rounding. Replay: 6.1 us per call
with `sym`, 7.3 with `scalar` (5.6 if the two passes shared integrals).

Accuracy: an exact hit gives the same bits, but a symmetric hit gives an
integral computed from arguments that differ by rounding (and in a different
order): `sym` is not bit-identical to `exact`, and the differences can be
larger in calls with large cancellations. Relative differences of one call
(finite+rational part) in the eebbbb dump:

| | median | 90% | 99% | max |
|---|---|---|---|---|
| `sym` vs `exact` | 0 | 1.7e-14 | 5.8e-12 | 1.2e-6 |
| pass 1 vs pass 2 of the stability test, without `sym` | 6.3e-15 | 9.6e-13 | 1.3e-9 | 0.19 |

The second row is the numerical noise of Ninja itself (the same loop, with
the propagators in a different order), it does not come from `sym`. Its
maximum of 0.19, i.e. 19%, is also that of default scalar Ninja: it is a call
whose value is 1e-24 (6e-20 of the largest call of its point), i.e. numerically
zero. The largest differences of `sym` are in calls that are noisy without it:
1.2e-6 (5.5e-4 between the two passes), in a call that is 9e-8 of the largest
of its point, and 5.1e-7 (3.3e-5 between the two passes) in a call that is 2.5%
of the largest of its point. `sym` changes 5.5% of the calls by more than 10
times their own difference between the two passes (including the calls for
which this is zero).

## Step 18i: lane-by-lane branches on massless momenta in Basis

The constructors of `Basis` (`basis.cc`) branch on massless momenta. In
e+e- -> b b~ mu+ mu- g (MadLoop with Ninja) these branches diverged in 18 of
the 68 batches of each point, whose SIMD work was lost (fallback to scalar
Ninja). If the lanes disagree, vninja now computes all branches and selects
lane by lane (`vbasis.hh`, used by new rules in `genvsources.sed`); otherwise
the code of Ninja is used. A random test (800000 lanes) and the process above
give results bit-identical to the original branches, with no fallbacks.

## Step 18m: lane-by-lane branches on momenta along z in Spinor

The constructor `Spinor(RealMomentum)` (`spinors.cc`) branches on momenta
along the z axis (p^0 - p^3 or p^0 + p^3 below `INFRARED_EPS`). In
p p -> t t~ j j, channel g g -> t t~ g g (MadLoop with Ninja), these branches
diverged in about 40% of the batches (with the branch on the bubbles skipped
by Ninja, which MadVfold now puts in the class of a batch). If the lanes
disagree, vninja now computes all branches and selects lane by lane
(`vspinors.hh`, used by new rules in `genvsources.sed`); otherwise the code
of Ninja is used. A random test (800000 lanes) and the process above give
results bit-identical to the original branches, with no fallbacks.

## Step 18o: the momentum is read once in ten_build and ten_build_add

The loops of `ten_build` and `ten_build_add` (`tensor_ninja.cc`, the
tensors of the numerator, t0[j] += v[k]*t1[i]) reloaded the components of v
from memory for each coefficient, as the compiler cannot exclude that the
stores to t0 modify v. A new rule in `genvsources.sed` copies v[1], v[2] and
v[3] into local variables before the loops (the operations are the same).
On an Intel Gold 6326, p p -> t t~ j j, g g -> t t~ g g (GF63.0, f111, 20
events, VM with the `sym` cache, 3 runs each), the virtuals go from 6.68 s
to 6.53 s with vninja 512z (MadLoop avx2), and from 6.81 s to 6.75 s with
avx2; in the replay of the dump, from 7.58 to 7.13 us per call (512z) and
from 8.16 to 7.90 us per call (avx2). The results are bit-identical.

## Step 19a: batching the calls of several points (measurement)

`vninja_replay` has new options to estimate what event-level batching of
the Ninja calls would bring: `-g N` evaluates the k-th stability passes of N
consecutive points together (grouped by class, with the integral caches
emptied only for each group of N points), and `-f` prints the lane filling
for several N and widths W, with no evaluation. The class of a call now also
includes the bubbles skipped by Ninja (pairs of massless loop lines with
|s_mat| below `INFRARED_EPS`), as in MadVfold step 18m. `-d thr` prints the
calls that differ from the dump by more than thr, with their size relative to
the largest call of their point.

Dump of p p -> t t~ j j, g g -> t t~ g g (GF63.0, f111, 20 events: 59 points,
326624 calls). Lane filling (N=1 is MadVfold today, 94.5% as in its runs):

| points per batch N | W=4 | W=8 | W=16 |
|---|---|---|---|
| 1 | 94.5% | 85.9% | 68.9% |
| 2 | 99.2% | 94.4% | 85.5% |
| 4 | 99.9% | 99.1% | 94.2% |

Replay time per call (avx2 and 512y alike; VS, scalar Ninja: 33.6 us):

| integral cache | N=1 | N=2 | N=4 | N=8 |
|---|---|---|---|---|
| `sym` | 13.6 us | 12.6 us | 12.6 us | 12.9 us |
| `scalar` (default) | 15.7 us | 28.5 us | 20.3 us | 20.1 us |

With 4 lanes, batching several points gains about 7% (lane filling), with
`sym`. With the cache of scalar Ninja it is slower, and more calls differ
from the dump (3058 for N=1, 7080 for N=4, up to 1.6e-6): its box key does
not include p4 (see step 18c), which now also matters across points.

Accuracy of `sym` in this dump: 26 calls differ from the dump by more than
1e-4 (relative), all of them at most 4e-8 of the largest call of their point
(20 of them below 1e-36, i.e. numerically zero, some exactly zero in the
dump). The poles differ by at most 2e-7.
