// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Step 18h: a cache of the OneLOop master integrals of vninja (included by
// vninja_scalar.cc), instead of the cache of scalar Ninja. The mode is chosen
// at runtime with ENV_VFOLD_VNINJA_MICACHE:
// - scalar (default): the cache of scalar Ninja (as before step 18h)
// - exact: a faster cache with the exact arguments as key. The results differ
//   from scalar Ninja only because its box key omits p4
// - sym: as exact, and if this misses, find an integral that is the same within
//   1e-12 (relative) in the invariants, up to permutations of the propagators
//   (6 for triangles, 24 for boxes; bubbles only without permutations, as B1 and
//   B11 are not symmetric). These are often the same invariants, with different
//   rounding, in other loop groups. The value is that of the first such integral.
// The cache is emptied by vninja_clear_integral_cache(). The caches have a fixed
// size, without malloc: if entries collide, integrals are just computed again.

#ifndef VNINJA_MICACHE_HH
#define VNINJA_MICACHE_HH

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace vmicache
{
  typedef std::complex<double> cplx;
  enum Mode { SCALAR = 0, EXACT = 1, SYM = 2 };

  inline int readMode()
  {
    const char* s = std::getenv( "ENV_VFOLD_VNINJA_MICACHE" );
    if( !s || !s[0] || !std::strcmp( s, "scalar" ) ) return SCALAR;
    if( !std::strcmp( s, "exact" ) ) return EXACT;
    if( !std::strcmp( s, "sym" ) ) return SYM;
    std::fprintf( stderr, "ERROR! ENV_VFOLD_VNINJA_MICACHE must be scalar, exact or sym: %s\n", s );
    std::exit( 1 );
  }

  inline unsigned& epoch()
  {
    static unsigned e = 1;
    return e;
  }

  inline uint64_t bits( double x )
  {
    uint64_t b;
    std::memcpy( &b, &x, 8 );
    return b;
  }
  inline uint64_t mix( uint64_t h )
  {
    h *= 0x9E3779B97F4A7C15ull;
    return h ^ ( h >> 32 );
  }

  // The integrals of NP propagators (NS invariants, NR complex results)
  template<int NP, int NR>
  class Cache
  {
  public:
    static constexpr int NS = NP * ( NP - 1 ) / 2;
    struct Key
    {
      double mur2;
      double s[NS]; // s_ij for i<j: (01) (02) (03) (12) (13) (23)
      cplx m[NP];
    };
    long nreq = 0, nexact = 0, nsym = 0;

    // Find the value of the integral (compute() is called if it is not in the cache)
    template<class Compute>
    const cplx* get( const Key& k, bool sym, Compute compute )
    {
      nreq++;
      uint64_t h = bits( k.mur2 );
      for( int i = 0; i < NS; i++ ) h = mix( h ^ bits( k.s[i] ) );
      for( int i = 0; i < NP; i++ ) h = mix( h ^ bits( k.m[i].real() ) ^ ( bits( k.m[i].imag() ) >> 1 ) );
      Entry& e = exact_[h >> ( 64 - LOG2 )];
      if( e.epoch == epoch() && same( e.k, k ) )
      {
        nexact++;
        return e.v;
      }
      e.k = k;
      e.epoch = epoch();
      if( !sym )
      {
        compute( e.v );
        return e.v;
      }
      // A hash that does not depend on the order of the propagators (if a value is close to a rounding
      // boundary, the integral is just computed again)
      uint64_t hs = bits( k.mur2 ), hsum = 0;
      for( int i = 0; i < NS; i++ ) hsum += mix( ( ( bits( k.s[i] ) + ( 1ull << 21 ) ) >> 22 ) + 1 );
      for( int i = 0; i < NP; i++ ) hsum += mix( bits( k.m[i].real() ) + 7 );
      hs = mix( hs ^ hsum );
      Entry* bucket = sym_ + WAYS * ( hs >> ( 64 - LOG2 ) );
      int w = 0;
      for( ; w < WAYS && bucket[w].epoch == epoch(); w++ )
        if( equivalent( bucket[w].k, k ) )
        {
          nsym++;
          std::copy( bucket[w].v, bucket[w].v + NR, e.v );
          return e.v;
        }
      compute( e.v );
      bucket[w < WAYS ? w : 0] = e;
      return e.v;
    }

  private:
    static constexpr int LOG2 = 11;
    static constexpr int WAYS = 4;
    struct Entry
    {
      unsigned epoch = 0;
      Key k;
      cplx v[NR];
    };
    Entry exact_[1 << LOG2];
    Entry sym_[WAYS << LOG2];

    static bool same( const Key& a, const Key& b )
    {
      bool ok = ( a.mur2 == b.mur2 );
      for( int i = 0; i < NS; i++ ) ok = ok && ( a.s[i] == b.s[i] );
      for( int i = 0; i < NP; i++ ) ok = ok && ( a.m[i] == b.m[i] );
      return ok;
    }
    static bool close( double x, double y ) { return std::abs( x - y ) <= 1e-12 * std::max( std::abs( x ), std::abs( y ) ); }
    static int idx( int i, int j ) // the position of s_ij
    {
      if( i > j ) std::swap( i, j );
      return i * NP - i * ( i + 1 ) / 2 + ( j - i - 1 );
    }
    // Is b a permutation of a?
    static bool equivalent( const Key& a, const Key& b )
    {
      if( a.mur2 != b.mur2 ) return false;
      int p[NP];
      for( int i = 0; i < NP; i++ ) p[i] = i;
      do
      {
        bool ok = true;
        for( int i = 0; ok && i < NP; i++ ) ok = ( a.m[p[i]] == b.m[i] );
        for( int i = 0; ok && i < NP; i++ )
          for( int j = i + 1; ok && j < NP; j++ ) ok = close( a.s[idx( p[i], p[j] )], b.s[idx( i, j )] );
        if( ok ) return true;
      } while( NP > 2 && std::next_permutation( p, p + NP ) );
      return false;
    }
  };
}

#endif // VNINJA_MICACHE_HH
