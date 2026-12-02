// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Replay a dump of MadLoop's Ninja calls (see patchCTinterface.py) through
// the Ninja library it is linked against, and compare the results with
// those in the dump. With the same library as the one used by MadLoop, the
// results must be bit-identical.
//
// Usage: ninja_replay [-n maxcalls] [-r nrepeat] [-q] <dumpfile>
//   -n: replay at most maxcalls Ninja calls (default: all)
//   -r: replay the whole dump nrepeat times, for timing (default 1)
//   -q: do not print the per-class table

#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>

typedef std::complex<double> cplx;

// The Fortran-callable entry points of libninja (src/ninja_wraps.cc)
extern "C"
{
  void ninja_tensor_evaluate_smat_cm_( const cplx* tensor, const int& n, const int& rank,
                                       double* s_mat, const double* p, const cplx* m2,
                                       const double& mur2, cplx tot[3], cplx& totr,
                                       int& return_status );
  void ninja_clear_integral_cache_();
  void ninja_set_integral_library_( const int& flag );
}

namespace
{
  // One record of the dump: a Ninja call or a cache clearing
  struct Record
  {
    int type = 0; // 1 = call, 2 = clear cache
    int n = 0, rank = 0, ncoef = 0, id = 0, ctmode = 0, status = 0;
    double mur2 = 0;
    std::vector<cplx> tensor;
    std::vector<double> smat, p;
    std::vector<cplx> m2;
    cplx tot[3];
    cplx totr;
  };

  template<typename T>
  bool readn( std::ifstream& in, T* data, size_t n )
  {
    in.read( reinterpret_cast<char*>( data ), sizeof( T ) * n );
    return (bool)in;
  }

  bool readRecord( std::ifstream& in, Record& r )
  {
    int i4[6];
    if( !readn( in, &r.type, 1 ) ) return false;
    if( r.type == 2 ) return true;
    if( r.type != 1 )
    {
      std::fprintf( stderr, "ERROR! bad record type %d\n", r.type );
      std::exit( 1 );
    }
    if( !readn( in, i4, 6 ) ) return false;
    r.n = i4[0];
    r.rank = i4[1];
    r.ncoef = i4[2];
    r.id = i4[3];
    r.ctmode = i4[4];
    r.status = i4[5];
    r.tensor.resize( r.ncoef );
    r.smat.resize( r.n * r.n );
    r.p.resize( 4 * r.n );
    r.m2.resize( r.n );
    return readn( in, &r.mur2, 1 ) && readn( in, r.tensor.data(), r.ncoef ) &&
           readn( in, r.smat.data(), r.n * r.n ) && readn( in, r.p.data(), 4 * r.n ) &&
           readn( in, r.m2.data(), r.n ) && readn( in, r.tot, 3 ) && readn( in, &r.totr, 1 );
  }

  double relDiff( cplx a, cplx b )
  {
    double d = std::abs( a - b ), s = std::max( std::abs( a ), std::abs( b ) );
    return ( s == 0 ? 0 : d / s );
  }

  bool sameBits( cplx a, cplx b ) { return std::memcmp( &a, &b, sizeof( cplx ) ) == 0; }

  struct ClassStats
  {
    long ncalls = 0;
    double seconds = 0;
  };
}

int main( int argc, char** argv )
{
  long maxcalls = -1;
  int nrepeat = 1;
  bool quiet = false;
  std::string fname;
  for( int i = 1; i < argc; i++ )
  {
    if( std::strcmp( argv[i], "-n" ) == 0 && i + 1 < argc ) maxcalls = std::atol( argv[++i] );
    else if( std::strcmp( argv[i], "-r" ) == 0 && i + 1 < argc ) nrepeat = std::atoi( argv[++i] );
    else if( std::strcmp( argv[i], "-q" ) == 0 ) quiet = true;
    else if( fname.empty() && argv[i][0] != '-' ) fname = argv[i];
    else
    {
      std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-q] <dumpfile>\n", argv[0] );
      return 1;
    }
  }
  if( fname.empty() )
  {
    std::fprintf( stderr, "Usage: %s [-n maxcalls] [-r nrepeat] [-q] <dumpfile>\n", argv[0] );
    return 1;
  }
  // Read the whole dump first, so that the timing excludes the I/O
  std::ifstream in( fname, std::ios::binary );
  if( !in )
  {
    std::fprintf( stderr, "ERROR! cannot open %s\n", fname.c_str() );
    return 1;
  }
  std::vector<Record> recs;
  long ncallsRead = 0, npoints = 0;
  while( maxcalls < 0 || ncallsRead < maxcalls )
  {
    Record r;
    if( !readRecord( in, r ) ) break;
    if( r.type == 1 ) ncallsRead++;
    else npoints++;
    recs.push_back( std::move( r ) );
  }
  std::printf( "Read %ld Ninja calls and %ld cache clearings from %s\n", ncallsRead, npoints, fname.c_str() );
  // As MadLoop's INITNINJA: OneLOop as the integral library
  ninja_set_integral_library_( 1 );
  // Replay
  std::map<std::pair<int, int>, ClassStats> stats; // key: (n, rank)
  long nbitdiff = 0, nstatusdiff = 0;
  double maxrel = 0;
  double total = 0;
  for( int irep = 0; irep < nrepeat; irep++ )
  {
    ninja_clear_integral_cache_();
    for( Record& r : recs )
    {
      if( r.type == 2 )
      {
        ninja_clear_integral_cache_();
        continue;
      }
      cplx tot[3], totr;
      int status = -1;
      auto t0 = std::chrono::steady_clock::now();
      ninja_tensor_evaluate_smat_cm_( r.tensor.data(), r.n, r.rank, r.smat.data(), r.p.data(),
                                      r.m2.data(), r.mur2, tot, totr, status );
      double dt = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
      total += dt;
      ClassStats& cs = stats[std::make_pair( r.n, r.rank )];
      cs.ncalls++;
      cs.seconds += dt;
      if( irep > 0 ) continue; // compare only once
      bool same = sameBits( tot[0], r.tot[0] ) && sameBits( tot[1], r.tot[1] ) &&
                  sameBits( tot[2], r.tot[2] ) && sameBits( totr, r.totr );
      if( !same ) nbitdiff++;
      if( status != r.status ) nstatusdiff++;
      for( int k = 0; k < 3; k++ ) maxrel = std::max( maxrel, relDiff( tot[k], r.tot[k] ) );
      maxrel = std::max( maxrel, relDiff( totr, r.totr ) );
    }
  }
  std::printf( "Calls with results not bit-identical to the dump: %ld (max relative difference %.3e)\n",
               nbitdiff, maxrel );
  std::printf( "Calls with a different return status: %ld\n", nstatusdiff );
  std::printf( "Replay time: %.4f s for %d x %ld calls (%.2f us per call)\n", total, nrepeat, ncallsRead,
               ( ncallsRead > 0 ? 1e6 * total / nrepeat / ncallsRead : 0 ) );
  if( !quiet )
  {
    std::printf( "%8s %6s %10s %8s %10s\n", "nloopline", "rank", "calls", "time%", "us/call" );
    for( auto& kv : stats )
      std::printf( "%8d %6d %10ld %7.1f%% %10.2f\n", kv.first.first, kv.first.second, kv.second.ncalls / nrepeat,
                   100 * kv.second.seconds / total, 1e6 * kv.second.seconds / kv.second.ncalls );
  }
  return ( nbitdiff == 0 && nstatusdiff == 0 ) ? 0 : 2;
}
