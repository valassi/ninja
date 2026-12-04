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
// Usage: vninja_replay [-n maxcalls] [-r nrepeat] [-s] [-p] [-g N] [-f] [-d thr] <dumpfile>
//   -s: replay with scalar Ninja one call at a time (mode VS, for timing)
//   -p: empty vninja's own integral cache (ENV_VFOLD_VNINJA_MICACHE) only for each new point, not for each pass
//   -g N: (step 19a) batch the calls of N consecutive points together: the k-th passes of the N points are
//         grouped by class together, and the integral caches are emptied only for each group of N points
//   -f: (step 19a) only print the lane filling for several N (as -g) and widths W, with no evaluation
//   -d thr: (step 19a) print the calls whose finite+rational part differs from the dump by more than thr (relative),
//         with their size relative to the largest call of their point (and the largest difference of the poles)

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
  // n, rank, ncoef, mask of non-zero masses, and (step 19a, as VFNB_SAMECLASS of MadVfold step 18m) mask of the
  // pairs of massless loop lines whose bubble is skipped by Ninja (|s_mat| below INFRARED_EPS=1e-9)
  typedef std::tuple<int, int, int, unsigned, unsigned long long> ClassKey;
  ClassKey classKey( const Record& r )
  {
    unsigned mask = 0;
    for( int k = 0; k < r.n; k++ )
      if( r.m2[k] != cplx( 0 ) ) mask |= ( 1u << k );
    unsigned long long bub = 0;
    int ib = 0;
    for( int j = 0; j < r.n - 1; j++ )
      for( int j2 = j + 1; j2 < r.n; j2++, ib++ )
        if( r.m2[j] == cplx( 0 ) && r.m2[j2] == cplx( 0 ) && std::abs( r.smat[j + r.n * j2] ) < 1e-9 && ib < 64 )
          bub |= ( 1ull << ib );
    return ClassKey( r.n, r.rank, r.ncoef, mask, bub );
  }
}

int main( int argc, char** argv )
{
  long maxcalls = -1;
  int nrepeat = 1;
  bool scalar = false, pointcache = false, fillonly = false;
  int groupN = 1;
  double dthr = -1;
  std::string fname;
  for( int i = 1; i < argc; i++ )
  {
    if( std::strcmp( argv[i], "-n" ) == 0 && i + 1 < argc ) maxcalls = std::atol( argv[++i] );
    else if( std::strcmp( argv[i], "-r" ) == 0 && i + 1 < argc ) nrepeat = std::atoi( argv[++i] );
    else if( std::strcmp( argv[i], "-s" ) == 0 ) scalar = true;
    else if( std::strcmp( argv[i], "-p" ) == 0 ) pointcache = true;
    else if( std::strcmp( argv[i], "-g" ) == 0 && i + 1 < argc ) groupN = std::max( 1, std::atoi( argv[++i] ) );
    else if( std::strcmp( argv[i], "-f" ) == 0 ) fillonly = true;
    else if( std::strcmp( argv[i], "-d" ) == 0 && i + 1 < argc ) dthr = std::atof( argv[++i] );
    else if( fname.empty() && argv[i][0] != '-' ) fname = argv[i];
    else
    {
      std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-s] [-p] [-g N] [-f] [-d thr] <dumpfile>\n", argv[0] );
      return 1;
    }
  }
  if( fname.empty() )
  {
    std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-s] [-p] [-g N] [-f] [-d thr] <dumpfile>\n", argv[0] );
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
  // Step 19a: the points (the passes between two cache clearings), and the merged passes of groups of N consecutive
  // points: the calls of the k-th pass of each point of a group are evaluated together (N=1: one pass at a time)
  std::vector<std::vector<size_t>> points; // the passes of each point
  for( size_t ip = 0, ic = 0; ip < passes.size(); ip++ )
  {
    bool newpoint = points.empty();
    for( ; ic < clearsBefore.size() && clearsBefore[ic] == ip; ic++ ) newpoint = true;
    if( newpoint ) points.emplace_back();
    points.back().push_back( ip );
  }
  struct Merged
  {
    bool groupStart; // the integral caches are emptied before this merged pass
    std::vector<size_t> calls;
  };
  auto mergePasses = [&]( size_t N )
  {
    std::vector<Merged> mp;
    for( size_t g = 0; g < points.size(); g += N )
    {
      const size_t gend = std::min( points.size(), g + N );
      size_t maxp = 0;
      for( size_t q = g; q < gend; q++ ) maxp = std::max( maxp, points[q].size() );
      for( size_t k = 0; k < maxp; k++ )
      {
        mp.push_back( { k == 0, {} } );
        for( size_t q = g; q < gend; q++ )
          if( k < points[q].size() )
            for( size_t i = passes[points[q][k]].first; i < passes[points[q][k]].second; i++ ) mp.back().calls.push_back( i );
      }
    }
    return mp;
  };
  if( fillonly )
  {
    // Lane filling (calls / lanes of the batches) for groups of N points and W lanes, with no evaluation
    std::printf( "Points: %zu. Lane filling by points per group (N) and lanes (W):\n", points.size() );
    std::printf( "%6s %12s %8s %8s %8s %8s %8s\n", "N", "calls/pass", "W=4", "W=8", "W=16", "W=32", "W=64" );
    for( size_t N : { 1, 2, 4, 8, 16, 32, 64 } )
    {
      if( N > points.size() ) break;
      std::vector<Merged> mp = mergePasses( N );
      std::printf( "%6zu %12.1f", N, (double)ncalls / mp.size() );
      for( size_t W : { 4, 8, 16, 32, 64 } )
      {
        long nb = 0;
        for( const Merged& m : mp )
        {
          std::map<ClassKey, long> cs;
          for( size_t i : m.calls ) cs[classKey( recs[i] )]++;
          for( auto& kv : cs ) nb += ( kv.second + W - 1 ) / W;
        }
        std::printf( " %7.1f%%", 100. * ncalls / ( nb * W ) );
      }
      std::printf( "\n" );
    }
    return 0;
  }
  const std::vector<Merged> merged = mergePasses( groupN );
  if( groupN > 1 ) std::printf( "Calls of %d consecutive points batched together (%zu merged passes)\n", groupN, merged.size() );
  for( int irep = 0; irep < nrepeat; irep++ )
  {
    auto t0 = std::chrono::steady_clock::now();
    for( const Merged& mpass : merged )
    {
      if( mpass.groupStart )
      {
        ninja_clear_integral_cache_();
        vninja_clear_integral_cache();
      }
      if( !pointcache ) vninja_clear_integral_cache();
      if( scalar )
      {
        for( size_t i : mpass.calls )
        {
          Record& r = recs[i];
          ninja_tensor_evaluate_smat_cm_( r.tensor.data(), r.n, r.rank, r.smat.data(), r.p.data(), r.m2.data(), r.mur2,
                                          res[i].tot, res[i].totr, res[i].status );
        }
        continue;
      }
      // Group the calls of this (merged) pass by class, keeping their order
      std::map<ClassKey, std::vector<size_t>> classes;
      for( size_t i : mpass.calls ) classes[classKey( recs[i] )].push_back( i );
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
  // Step 19a: the point of each call, and the largest |finite+rational| of each point in the dump (for -d)
  std::vector<int> pointOf( recs.size(), 0 );
  std::vector<double> pointMax( 1, 0. );
  for( size_t i = 0; i < recs.size(); i++ )
  {
    if( recs[i].type == 2 && pointMax.back() > 0 ) pointMax.push_back( 0. );
    pointOf[i] = pointMax.size() - 1;
    if( recs[i].type == 1 ) pointMax.back() = std::max( pointMax.back(), std::abs( recs[i].tot[0] + recs[i].totr ) );
  }
  double maxfin = 0, maxpole = 0;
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
      maxfin = std::max( maxfin, d );
      const double dp = std::max( relDiff( x.tot[1], r.tot[1] ), relDiff( x.tot[2], r.tot[2] ) );
      maxpole = std::max( maxpole, dp );
      if( dthr >= 0 && d > dthr )
        std::printf( "DIFF call %zu point %d n=%d rank=%d ctmode=%d: rel.diff(finite+rational) %.3e, |finite+rational| %.3e"
                     " = %.3e of the largest of its point; rel.diff(poles) %.3e, |poles| %.3e %.3e\n",
                     i, pointOf[i], r.n, r.rank, r.ctmode, d, std::abs( r.tot[0] + r.totr ),
                     std::abs( r.tot[0] + r.totr ) / pointMax[pointOf[i]], dp, std::abs( r.tot[1] ), std::abs( r.tot[2] ) );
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
    std::printf( "Max relative difference: finite+rational part %.3e, poles %.3e\n", maxfin, maxpole );
  }
  std::printf( "Calls with a different return status: %ld\n", nstatusdiff );
  std::printf( "Replay time: %.4f s for %d x %ld calls (%.2f us per call)\n", total, nrepeat, ncalls,
               ( ncalls > 0 ? 1e6 * total / nrepeat / ncalls : 0 ) );
  if( !scalar ) vninja_print_counters();
  return ( nbitdiff == 0 && nstatusdiff == 0 ) ? 0 : 2;
}
