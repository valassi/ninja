// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Replay a dump of MadLoop's Ninja calls (see patchCTinterface.py) with the
// vninja batch API (mode VN), and compare the results with those in the dump
// (they must be bit-identical, as the dump comes from scalar Ninja).
//
// The calls of one evaluation of a phase-space point (one pass of MadLoop's
// stability test: consecutive calls with the same CTMODE, as flushed by
// MadLoop in mode VB) are grouped by class (number of loop propagators, rank,
// number of coefficients, pattern of zero masses); each class is evaluated in
// batches of up to vninja_width() lanes, in the order of the dump.
//
// Usage: vninja_replay [-n maxcalls] [-r nrepeat] [-s] [-p] <dumpfile>
//   -s: replay with scalar Ninja one call at a time (mode VS, for timing)
//   -p: empty vninja's own integral cache (ENV_VFOLD_VNINJA_MICACHE) only for each new point, not for each pass

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "dump_reader.h"
#include "vninja_batch.h"
using namespace dumpreader;

extern "C"
{
  void ninja_tensor_evaluate_smat_cm_( const cplx* tensor, const int& n, const int& rank, double* s_mat,
                                       const double* p, const cplx* m2, const double& mur2, cplx tot[3], cplx& totr,
                                       int& return_status );
  void ninja_clear_integral_cache_();
  void ninja_set_integral_library_( const int& flag );
}

namespace
{
  struct Result
  {
    cplx tot[3], totr;
    int status = -1;
  };
  typedef std::tuple<int, int, int, unsigned> ClassKey; // n, rank, ncoef, mask of non-zero masses
  ClassKey classKey( const Record& r )
  {
    unsigned mask = 0;
    for( int k = 0; k < r.n; k++ )
      if( r.m2[k] != cplx( 0 ) ) mask |= ( 1u << k );
    return ClassKey( r.n, r.rank, r.ncoef, mask );
  }
}

int main( int argc, char** argv )
{
  long maxcalls = -1;
  int nrepeat = 1;
  bool scalar = false, pointcache = false;
  std::string fname;
  for( int i = 1; i < argc; i++ )
  {
    if( std::strcmp( argv[i], "-n" ) == 0 && i + 1 < argc ) maxcalls = std::atol( argv[++i] );
    else if( std::strcmp( argv[i], "-r" ) == 0 && i + 1 < argc ) nrepeat = std::atoi( argv[++i] );
    else if( std::strcmp( argv[i], "-s" ) == 0 ) scalar = true;
    else if( std::strcmp( argv[i], "-p" ) == 0 ) pointcache = true;
    else if( fname.empty() && argv[i][0] != '-' ) fname = argv[i];
    else
    {
      std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-s] [-p] <dumpfile>\n", argv[0] );
      return 1;
    }
  }
  if( fname.empty() )
  {
    std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-s] [-p] <dumpfile>\n", argv[0] );
    return 1;
  }
  std::ifstream in( fname, std::ios::binary );
  if( !in )
  {
    std::fprintf( stderr, "ERROR! cannot open %s\n", fname.c_str() );
    return 1;
  }
  std::vector<Record> recs;
  long ncalls = 0;
  while( maxcalls < 0 || ncalls < maxcalls )
  {
    Record r;
    if( !readRecord( in, r ) ) break;
    if( r.type == 1 ) ncalls++;
    recs.push_back( std::move( r ) );
  }
  // Split into passes: [begin,end) ranges of calls with the same CTMODE between cache clearings
  std::vector<std::pair<size_t, size_t>> passes;
  std::vector<size_t> clearsBefore; // index of the pass before which the cache is cleared
  for( size_t i = 0; i < recs.size(); )
  {
    if( recs[i].type == 2 )
    {
      clearsBefore.push_back( passes.size() );
      i++;
      continue;
    }
    size_t j = i;
    while( j < recs.size() && recs[j].type == 1 && recs[j].ctmode == recs[i].ctmode ) j++;
    passes.emplace_back( i, j );
    i = j;
  }
  std::printf( "Read %ld Ninja calls in %zu passes from %s\n", ncalls, passes.size(), fname.c_str() );
  std::printf( "Mode %s (vninja width %d)\n", scalar ? "VS (scalar Ninja)" : "VN (vninja batches)", vninja_width() );
  ninja_set_integral_library_( 1 );
  std::vector<Result> res( recs.size() );
  double total = 0;
  for( int irep = 0; irep < nrepeat; irep++ )
  {
    size_t iclear = 0;
    auto t0 = std::chrono::steady_clock::now();
    for( size_t ip = 0; ip < passes.size(); ip++ )
    {
      while( iclear < clearsBefore.size() && clearsBefore[iclear] == ip )
      {
        ninja_clear_integral_cache_();
        vninja_clear_integral_cache();
        iclear++;
      }
      if( !pointcache ) vninja_clear_integral_cache();
      size_t b = passes[ip].first, e = passes[ip].second;
      if( scalar )
      {
        for( size_t i = b; i < e; i++ )
        {
          Record& r = recs[i];
          ninja_tensor_evaluate_smat_cm_( r.tensor.data(), r.n, r.rank, r.smat.data(), r.p.data(), r.m2.data(), r.mur2,
                                          res[i].tot, res[i].totr, res[i].status );
        }
        continue;
      }
      // Group the calls of this pass by class, keeping their order
      std::map<ClassKey, std::vector<size_t>> classes;
      for( size_t i = b; i < e; i++ ) classes[classKey( recs[i] )].push_back( i );
      const int W = vninja_width();
      for( auto& kv : classes )
      {
        const std::vector<size_t>& idx = kv.second;
        for( size_t k0 = 0; k0 < idx.size(); k0 += W )
        {
          int nb = std::min<size_t>( W, idx.size() - k0 );
          const cplx* tensor[64];
          double* smat[64];
          const double* p[64];
          const cplx* m2[64];
          double mur2[64];
          cplx tot[3 * 64], totr[64];
          int status[64];
          for( int l = 0; l < nb; l++ )
          {
            Record& r = recs[idx[k0 + l]];
            tensor[l] = r.tensor.data();
            smat[l] = r.smat.data();
            p[l] = r.p.data();
            m2[l] = r.m2.data();
            mur2[l] = r.mur2;
          }
          const Record& r0 = recs[idx[k0]];
          vninja_tensor_evaluate_batch_smat_cm( nb, r0.n, r0.rank, r0.ncoef, tensor, smat, p, m2, mur2, tot, totr, status );
          for( int l = 0; l < nb; l++ )
          {
            Result& rr = res[idx[k0 + l]];
            for( int k = 0; k < 3; k++ ) rr.tot[k] = tot[3 * l + k];
            rr.totr = totr[l];
            rr.status = status[l];
          }
        }
      }
    }
    total += std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
  }
  // Compare with the dump
  long nbitdiff = 0, nstatusdiff = 0;
  long hist[20] = {}; // calls by decade of the relative difference (finite and rational part)
  double maxrel = 0;
  for( size_t i = 0; i < recs.size(); i++ )
  {
    const Record& r = recs[i];
    if( r.type != 1 ) continue;
    const Result& x = res[i];
    bool same = sameBits( x.tot[0], r.tot[0] ) && sameBits( x.tot[1], r.tot[1] ) && sameBits( x.tot[2], r.tot[2] ) &&
                sameBits( x.totr, r.totr );
    if( !same )
    {
      nbitdiff++;
      if( getenv( "VNINJA_REPLAY_DEBUG" ) )
        std::printf( "DIFF record %zu: n=%d rank=%d ctmode=%d id=%d\n  dump %.17g %.17g | %.17g %.17g | %.17g %.17g | r %.17g %.17g\n  vn   %.17g %.17g | %.17g %.17g | %.17g %.17g | r %.17g %.17g\n",
                     i, r.n, r.rank, r.ctmode, r.id, r.tot[0].real(), r.tot[0].imag(), r.tot[1].real(), r.tot[1].imag(),
                     r.tot[2].real(), r.tot[2].imag(), r.totr.real(), r.totr.imag(), x.tot[0].real(), x.tot[0].imag(),
                     x.tot[1].real(), x.tot[1].imag(), x.tot[2].real(), x.tot[2].imag(), x.totr.real(), x.totr.imag() );
    }
    if( !same )
    {
      double d = std::abs( ( x.tot[0] + x.totr ) - ( r.tot[0] + r.totr ) ) / std::abs( r.tot[0] + r.totr );
      hist[d > 0 ? std::max( 0, std::min( 19, (int)std::floor( -std::log10( d ) ) ) ) : 19]++;
    }
    if( x.status != r.status ) nstatusdiff++;
    for( int k = 0; k < 3; k++ ) maxrel = std::max( maxrel, relDiff( x.tot[k], r.tot[k] ) );
    maxrel = std::max( maxrel, relDiff( x.totr, r.totr ) );
  }
  std::printf( "Calls with results not bit-identical to the dump: %ld (max relative difference %.3e)\n", nbitdiff, maxrel );
  if( nbitdiff )
  {
    std::printf( "Relative difference of finite+rational part, calls per decade (1e-<n>:calls):" );
    for( int d = 0; d < 20; d++ )
      if( hist[d] ) std::printf( " %d:%ld", d, hist[d] );
    std::printf( "\n" );
  }
  std::printf( "Calls with a different return status: %ld\n", nstatusdiff );
  std::printf( "Replay time: %.4f s for %d x %ld calls (%.2f us per call)\n", total, nrepeat, ncalls,
               ( ncalls > 0 ? 1e6 * total / nrepeat / ncalls : 0 ) );
  if( !scalar ) vninja_print_counters();
  return ( nbitdiff == 0 && nstatusdiff == 0 ) ? 0 : 2;
}
