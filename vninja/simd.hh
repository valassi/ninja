// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// SIMD real and complex types for vninja (Ninja compiled with Real=RealV and
// Complex=ComplexV): each of the VNINJA_W lanes holds one independent Ninja
// evaluation (one loop group of the same class). Every operation is done
// lane by lane EXACTLY as the scalar double / std::complex<double> operation
// of the scalar Ninja build (-O2 -fcx-fortran-rules, no FMA), so that each
// lane gives results bit-identical to scalar Ninja: in particular complex
// division reproduces gcc's inline range-reduced division of
// -fcx-fortran-rules (expand_complex_div_wide), and abs/sqrt/log of complex
// numbers call the scalar library functions lane by lane.
//
// Data-dependent branches: a comparison returns a MaskV, whose conversion to
// bool returns the value of lane 0 and, if the lanes disagree, sets the
// divergence flag vninja_simd::diverged(). The caller must then discard the
// SIMD results and evaluate the lanes one by one with scalar Ninja.

#ifndef VNINJA_SIMD_HH
#define VNINJA_SIMD_HH

#include <cmath>
#include <complex>
#include <iostream>

#ifndef VNINJA_W
#define VNINJA_W 4
#endif

namespace vninja_simd
{
  constexpr int W = VNINJA_W;
  typedef double vd __attribute__( ( vector_size( 8 * W ) ) );
  typedef long long vl __attribute__( ( vector_size( 8 * W ) ) );

  // Divergence flag (lanes took different branches)
  inline bool& diverged()
  {
    static thread_local bool flag = false;
    return flag;
  }

#ifdef VNINJA_DEBUG_DIVERGENCE
  void divergenceSite( void* addr ); // defined in vninja_batch.cc
#endif

  struct MaskV
  {
    vl m; // all bits set (-1) where true
    MaskV() : m{} {}
    explicit MaskV( vl mm ) : m( mm ) {}
    explicit MaskV( bool b )
    {
      for( int i = 0; i < W; i++ ) m[i] = ( b ? -1 : 0 );
    }
    bool lane( int i ) const { return m[i] != 0; }
    bool all() const
    {
      for( int i = 0; i < W; i++ )
        if( !m[i] ) return false;
      return true;
    }
    bool any() const
    {
      for( int i = 0; i < W; i++ )
        if( m[i] ) return true;
      return false;
    }
    // Branch on a mask: lane 0, and flag the divergence if lanes disagree
#ifdef VNINJA_DEBUG_DIVERGENCE
    __attribute__( ( noinline ) ) // so that the return address identifies the branch
#endif
    operator bool() const
    {
      bool b0 = ( m[0] != 0 );
      for( int i = 1; i < W; i++ )
        if( ( m[i] != 0 ) != b0 )
        {
#ifdef VNINJA_DEBUG_DIVERGENCE
          if( !diverged() ) divergenceSite( __builtin_return_address( 0 ) );
#endif
          diverged() = true;
        }
      return b0;
    }
    MaskV operator!() const { return MaskV( ~m ); }
  };
  inline MaskV operator&&( const MaskV& a, const MaskV& b ) { return MaskV( a.m & b.m ); }
  inline MaskV operator||( const MaskV& a, const MaskV& b ) { return MaskV( a.m | b.m ); }

  struct RealV
  {
    vd v;
    RealV() : v{} {}
    RealV( double x ) { v = x - vd{}; } // broadcast
    RealV( int x ) : RealV( double( x ) ) {}
    RealV( unsigned x ) : RealV( double( x ) ) {}
    RealV( long x ) : RealV( double( x ) ) {}
    explicit RealV( vd vv ) : v( vv ) {}
    double operator[]( int i ) const { return v[i]; }
    double& lane( int i ) { return v[i]; }
    RealV operator-() const { return RealV( -v ); }
    RealV operator+() const { return *this; }
    RealV& operator+=( const RealV& b ) { v += b.v; return *this; }
    RealV& operator-=( const RealV& b ) { v -= b.v; return *this; }
    RealV& operator*=( const RealV& b ) { v *= b.v; return *this; }
    RealV& operator/=( const RealV& b ) { v /= b.v; return *this; }
  };
  inline RealV operator+( const RealV& a, const RealV& b ) { return RealV( a.v + b.v ); }
  inline RealV operator-( const RealV& a, const RealV& b ) { return RealV( a.v - b.v ); }
  inline RealV operator*( const RealV& a, const RealV& b ) { return RealV( a.v * b.v ); }
  inline RealV operator/( const RealV& a, const RealV& b ) { return RealV( a.v / b.v ); }
  inline RealV operator+( const RealV& a, double b ) { return a + RealV( b ); }
  inline RealV operator-( const RealV& a, double b ) { return a - RealV( b ); }
  inline RealV operator*( const RealV& a, double b ) { return a * RealV( b ); }
  inline RealV operator/( const RealV& a, double b ) { return a / RealV( b ); }
  inline RealV operator+( double a, const RealV& b ) { return RealV( a ) + b; }
  inline RealV operator-( double a, const RealV& b ) { return RealV( a ) - b; }
  inline RealV operator*( double a, const RealV& b ) { return RealV( a ) * b; }
  inline RealV operator/( double a, const RealV& b ) { return RealV( a ) / b; }
  inline MaskV operator<( const RealV& a, const RealV& b ) { return MaskV( a.v < b.v ); }
  inline MaskV operator>( const RealV& a, const RealV& b ) { return MaskV( a.v > b.v ); }
  inline MaskV operator<=( const RealV& a, const RealV& b ) { return MaskV( a.v <= b.v ); }
  inline MaskV operator>=( const RealV& a, const RealV& b ) { return MaskV( a.v >= b.v ); }
  inline MaskV operator==( const RealV& a, const RealV& b ) { return MaskV( a.v == b.v ); }
  inline MaskV operator!=( const RealV& a, const RealV& b ) { return MaskV( a.v != b.v ); }
  inline MaskV operator<( const RealV& a, double b ) { return a < RealV( b ); }
  inline MaskV operator>( const RealV& a, double b ) { return a > RealV( b ); }
  inline MaskV operator<=( const RealV& a, double b ) { return a <= RealV( b ); }
  inline MaskV operator>=( const RealV& a, double b ) { return a >= RealV( b ); }
  inline MaskV operator==( const RealV& a, double b ) { return a == RealV( b ); }
  inline MaskV operator!=( const RealV& a, double b ) { return a != RealV( b ); }
  // Select lane by lane: m ? a : b
  inline RealV select( const MaskV& m, const RealV& a, const RealV& b )
  {
    return RealV( m.m ? a.v : b.v );
  }
  // Do the lanes of a mask disagree? (this does not flag a divergence)
  inline bool mixed( const MaskV& m ) { return m.any() && !m.all(); }
  // Lane by lane value of *std::max_element(a, a+n): in each lane, the first
  // largest element as found with operator< (only the value is returned)
  inline RealV maxElementV( const RealV* a, int n )
  {
    RealV r = a[0];
    for( int k = 1; k < n; k++ ) r = select( r < a[k], a[k], r );
    return r;
  }
  // Elementwise functions (IEEE-exact ones vectorized, the others lane by lane)
  inline RealV fabsv( const RealV& a )
  {
    RealV r;
    for( int i = 0; i < W; i++ ) r.v[i] = std::fabs( a.v[i] ); // exact (clears the sign bit, also of -0)
    return r;
  }
  inline RealV sqrtv( const RealV& a )
  {
    RealV r;
    for( int i = 0; i < W; i++ ) r.v[i] = std::sqrt( a.v[i] );
    return r;
  }
#define VNINJA_LANEWISE1( fname, sfun )                                    \
  inline RealV fname( const RealV& a )                                     \
  {                                                                        \
    RealV r;                                                               \
    for( int i = 0; i < W; i++ ) r.v[i] = sfun( a.v[i] );                  \
    return r;                                                              \
  }
  VNINJA_LANEWISE1( logv, std::log )
  VNINJA_LANEWISE1( cosv, std::cos )
  VNINJA_LANEWISE1( sinv, std::sin )
#undef VNINJA_LANEWISE1
  inline RealV powv( const RealV& a, unsigned n )
  {
    RealV r;
    for( int i = 0; i < W; i++ ) r.v[i] = std::pow( a.v[i], n );
    return r;
  }

  struct ComplexV
  {
    RealV re, im;
    ComplexV() {}
    ComplexV( const RealV& r ) : re( r ), im() {}
    ComplexV( const RealV& r, const RealV& i ) : re( r ), im( i ) {}
    ComplexV( double r ) : re( r ), im() {}
    ComplexV( int r ) : re( double( r ) ), im() {}
    ComplexV( double r, double i ) : re( r ), im( i ) {}
    ComplexV( const std::complex<double>& z ) : re( z.real() ), im( z.imag() ) {} // broadcast
    std::complex<double> lane( int i ) const { return std::complex<double>( re.v[i], im.v[i] ); }
    void setLane( int i, const std::complex<double>& z )
    {
      re.v[i] = z.real();
      im.v[i] = z.imag();
    }
    RealV real() const { return re; }
    RealV imag() const { return im; }
    ComplexV operator-() const { return ComplexV( -re, -im ); }
    ComplexV operator+() const { return *this; }
    ComplexV& operator+=( const ComplexV& b ) { re += b.re; im += b.im; return *this; }
    ComplexV& operator-=( const ComplexV& b ) { re -= b.re; im -= b.im; return *this; }
    ComplexV& operator*=( const ComplexV& b );
    ComplexV& operator/=( const ComplexV& b );
    ComplexV& operator+=( const RealV& b ) { re += b; return *this; }
    ComplexV& operator-=( const RealV& b ) { re -= b; return *this; }
    ComplexV& operator*=( const RealV& b ) { re *= b; im *= b; return *this; }
    ComplexV& operator/=( const RealV& b ) { re /= b; im /= b; return *this; }
  };
  // complex op complex (gcc lowering of complex arithmetic)
  inline ComplexV operator+( const ComplexV& a, const ComplexV& b ) { return ComplexV( a.re + b.re, a.im + b.im ); }
  inline ComplexV operator-( const ComplexV& a, const ComplexV& b ) { return ComplexV( a.re - b.re, a.im - b.im ); }
  inline ComplexV operator*( const ComplexV& a, const ComplexV& b )
  {
    return ComplexV( a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re );
  }
  // gcc expand_complex_div_wide (flag_complex_method=1, i.e. -fcx-fortran-rules)
  inline ComplexV operator/( const ComplexV& a, const ComplexV& b )
  {
    const RealV &ar = a.re, &ai = a.im, &br = b.re, &bi = b.im;
    MaskV cond = ( fabsv( br ) < fabsv( bi ) );
    // TRUE branch (|br| < |bi|)
    RealV ratio1 = br / bi;
    RealV div1 = ( br * ratio1 ) + bi;
    RealV tr1 = ( ( ar * ratio1 ) + ai ) / div1;
    RealV ti1 = ( ( ai * ratio1 ) - ar ) / div1;
    // FALSE branch
    RealV ratio2 = bi / br;
    RealV div2 = ( bi * ratio2 ) + br;
    RealV tr2 = ( ( ai * ratio2 ) + ar ) / div2;
    RealV ti2 = ( ai - ( ar * ratio2 ) ) / div2;
    return ComplexV( select( cond, tr1, tr2 ), select( cond, ti1, ti2 ) );
  }
  inline ComplexV select( const MaskV& m, const ComplexV& a, const ComplexV& b )
  {
    return ComplexV( select( m, a.re, b.re ), select( m, a.im, b.im ) );
  }
  inline ComplexV& ComplexV::operator*=( const ComplexV& b ) { return *this = *this * b; }
  inline ComplexV& ComplexV::operator/=( const ComplexV& b ) { return *this = *this / b; }
  // complex op real, real op complex (std::complex<double> with a double: componentwise)
  inline ComplexV operator+( const ComplexV& a, const RealV& b ) { return ComplexV( a.re + b, a.im ); }
  inline ComplexV operator-( const ComplexV& a, const RealV& b ) { return ComplexV( a.re - b, a.im ); }
  inline ComplexV operator*( const ComplexV& a, const RealV& b ) { return ComplexV( a.re * b, a.im * b ); }
  inline ComplexV operator/( const ComplexV& a, const RealV& b ) { return ComplexV( a.re / b, a.im / b ); }
  inline ComplexV operator+( const RealV& a, const ComplexV& b ) { return ComplexV( a + b.re, b.im ); }
  inline ComplexV operator-( const RealV& a, const ComplexV& b ) { return ComplexV( a - b.re, -b.im ); }
  inline ComplexV operator*( const RealV& a, const ComplexV& b ) { return ComplexV( a * b.re, a * b.im ); }
  inline ComplexV operator/( const RealV& a, const ComplexV& b ) { return ComplexV( a ) / b; }
  // with double scalars (as std::complex<double> op double)
  inline ComplexV operator+( const ComplexV& a, double b ) { return a + RealV( b ); }
  inline ComplexV operator-( const ComplexV& a, double b ) { return a - RealV( b ); }
  inline ComplexV operator*( const ComplexV& a, double b ) { return a * RealV( b ); }
  inline ComplexV operator/( const ComplexV& a, double b ) { return a / RealV( b ); }
  inline ComplexV operator+( double a, const ComplexV& b ) { return RealV( a ) + b; }
  inline ComplexV operator-( double a, const ComplexV& b ) { return RealV( a ) - b; }
  inline ComplexV operator*( double a, const ComplexV& b ) { return RealV( a ) * b; }
  inline ComplexV operator/( double a, const ComplexV& b ) { return RealV( a ) / b; }
  inline MaskV operator==( const ComplexV& a, const ComplexV& b ) { return ( a.re == b.re ) && ( a.im == b.im ); }
  inline MaskV operator!=( const ComplexV& a, const ComplexV& b ) { return !( a == b ); }

  // Functions of complex numbers: lane by lane with the std::complex ones
  inline RealV absv( const ComplexV& z )
  {
    RealV r;
    for( int i = 0; i < W; i++ ) r.v[i] = std::abs( z.lane( i ) );
    return r;
  }
#define VNINJA_LANEWISEC( fname, sfun )                                    \
  inline ComplexV fname( const ComplexV& z )                               \
  {                                                                        \
    ComplexV r;                                                            \
    for( int i = 0; i < W; i++ ) r.setLane( i, sfun( z.lane( i ) ) );      \
    return r;                                                              \
  }
  VNINJA_LANEWISEC( sqrtv, std::sqrt )
  VNINJA_LANEWISEC( logv, std::log )
  VNINJA_LANEWISEC( cosv, std::cos )
  VNINJA_LANEWISEC( sinv, std::sin )
#undef VNINJA_LANEWISEC

  inline std::ostream& operator<<( std::ostream& os, const RealV& a )
  {
    os << "[";
    for( int i = 0; i < W; i++ ) os << ( i ? "," : "" ) << a.v[i];
    return os << "]";
  }
  inline std::ostream& operator<<( std::ostream& os, const ComplexV& a )
  {
    os << "[";
    for( int i = 0; i < W; i++ ) os << ( i ? "," : "" ) << a.lane( i );
    return os << "]";
  }
} // namespace vninja_simd

#endif // VNINJA_SIMD_HH
