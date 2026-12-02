// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// The scalar side of vninja, in its own translation unit (the scalar and
// vninja headers use the same include guards): the master integrals of each
// SIMD lane are computed by the integral library of SCALAR Ninja
// (ninja::Options::mis, i.e. OneLOop with its cache, as set by MadLoop's
// ninja_set_integral_library), so that they are exactly those of scalar Ninja.

#include <ninja/ninja.hh>
#include <ninja/integral_library.hh>

#include <ninja/avholo.hh>

#include "vninja_scalar.hh"
#include "vmicache.hh"

// OneLOop (src/avholo_decls.hh)
extern "C"
{
  typedef std::complex<double> olocplx;
  void ninjavholo_d0_cm( olocplx r[3], const olocplx& p1, const olocplx& p2, const olocplx& p3, const olocplx& p4,
                         const olocplx& p12, const olocplx& p23, const olocplx& m1, const olocplx& m2, const olocplx& m3,
                         const olocplx& m4, const double& mur );
  void ninjavholo_c0_cm( olocplx r[3], const olocplx& p1, const olocplx& p2, const olocplx& p3, const olocplx& m1,
                         const olocplx& m2, const olocplx& m3, const double& mur );
  void ninjavholo_b11_cm( olocplx b11[3], olocplx b00[3], olocplx b1[3], olocplx b0[3], const olocplx& p1,
                          const olocplx& m1, const olocplx& m2, const double& mur );
}

namespace vninja_scalar
{
  using ninja::Complex;
  using ninja::Real;

  static ninja::IntegralLibrary* lib() { return ninja::getIntegralLibrary(); }

  static double currentMur2 = 0, currentMur = 0;
  void init( double mur2 )
  {
    lib()->init( mur2 );
    if( mur2 != currentMur2 )
    {
      currentMur2 = mur2;
      currentMur = std::sqrt( mur2 );
    }
  }

  // The cache of step 18h (only for OneLOop, else use the scalar library)
  static int cacheMode()
  {
    static const int mode = vmicache::readMode();
    return ( mode != vmicache::SCALAR && lib() == &ninja::avh_olo ) ? mode : vmicache::SCALAR;
  }
  static vmicache::Cache<4, 3> boxes;
  static vmicache::Cache<3, 3> triangles;
  static vmicache::Cache<2, 9> bubbles; // b11, b1, b0
  void clearCache() { vmicache::epoch()++; }
  void printCache()
  {
    if( cacheMode() == vmicache::SCALAR ) return;
    auto p = []( const char* name, const auto& c )
    {
      std::printf( "vninja: %s %ld requests, %ld exact hits, %ld symmetric hits, %ld computed\n", name, c.nreq, c.nexact,
                   c.nsym, c.nreq - c.nexact - c.nsym );
    };
    p( "boxes    ", boxes );
    p( "triangles", triangles );
    p( "bubbles  ", bubbles );
  }
  void exit() { lib()->exit(); }

  void boxCM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42,
              const cplx& m1, const cplx& m2, const cplx& m3, const cplx& m4 )
  {
    if( const int mode = cacheMode() )
    {
      // p12=s31 is between propagators 1 and 3, p23=s42 between 2 and 4
      const decltype( boxes )::Key k = { currentMur2, { s21, s31, s14, s32, s42, s43 }, { m1, m2, m3, m4 } };
      const cplx* v = boxes.get( k, mode == vmicache::SYM, [&]( cplx* c ) {
        ninjavholo_d0_cm( c, s21, s32, s43, s14, s31, s42, m1, m2, m3, m4, currentMur ); } );
      for( int i = 0; i < 3; i++ ) r[i] = v[i];
      return;
    }
    lib()->getBoxIntegralCM( r, s21, s32, s43, s14, s31, s42, m1, m2, m3, m4 );
  }
  void boxRM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42,
              double m1, double m2, double m3, double m4 )
  {
    lib()->getBoxIntegralRM( r, s21, s32, s43, s14, s31, s42, m1, m2, m3, m4 );
  }
  void boxNM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42 )
  {
    lib()->getBoxIntegralNM( r, s21, s32, s43, s14, s31, s42 );
  }
  void triCM( cplx r[3], double s21, double s32, double s13, const cplx& m1, const cplx& m2, const cplx& m3 )
  {
    if( const int mode = cacheMode() )
    {
      const decltype( triangles )::Key k = { currentMur2, { s21, s13, s32 }, { m1, m2, m3 } };
      const cplx* v = triangles.get( k, mode == vmicache::SYM, [&]( cplx* c ) {
        ninjavholo_c0_cm( c, s21, s32, s13, m1, m2, m3, currentMur ); } );
      for( int i = 0; i < 3; i++ ) r[i] = v[i];
      return;
    }
    lib()->getTriangleIntegralCM( r, s21, s32, s13, m1, m2, m3 );
  }
  void triRM( cplx r[3], double s21, double s32, double s13, double m1, double m2, double m3 )
  {
    lib()->getTriangleIntegralRM( r, s21, s32, s13, m1, m2, m3 );
  }
  void triNM( cplx r[3], double s21, double s32, double s13 )
  {
    lib()->getTriangleIntegralNM( r, s21, s32, s13 );
  }
  void bubCM( cplx r[3], double s21, const cplx& m1, const cplx& m2 ) { lib()->getBubbleIntegralCM( r, s21, m1, m2 ); }
  void bubRM( cplx r[3], double s21, double m1, double m2 ) { lib()->getBubbleIntegralRM( r, s21, m1, m2 ); }
  void bubNM( cplx r[3], double s21 ) { lib()->getBubbleIntegralNM( r, s21 ); }
  void bub2CM( cplx b11[3], cplx b1[3], cplx b0[3], double s21, const cplx& m1, const cplx& m2 )
  {
    if( const int mode = cacheMode() )
    {
      const decltype( bubbles )::Key k = { currentMur2, { s21 }, { m1, m2 } };
      const cplx* v = bubbles.get( k, mode == vmicache::SYM, [&]( cplx* c ) {
        cplx b00[3];
        ninjavholo_b11_cm( c, b00, c + 3, c + 6, s21, m1, m2, currentMur ); } );
      for( int i = 0; i < 3; i++ )
      {
        b11[i] = v[i];
        b1[i] = v[3 + i];
        b0[i] = v[6 + i];
      }
      return;
    }
    lib()->getRank2BubbleIntegralCM( b11, b1, b0, s21, m1, m2 );
  }
  void bub2RM( cplx b11[3], cplx b1[3], cplx b0[3], double s21, double m1, double m2 )
  {
    lib()->getRank2BubbleIntegralRM( b11, b1, b0, s21, m1, m2 );
  }
  void bub2NM( cplx b11[3], cplx b1[3], cplx b0[3], double s21 ) { lib()->getRank2BubbleIntegralNM( b11, b1, b0, s21 ); }
  void bub3CM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21, const cplx& m1, const cplx& m2 )
  {
    lib()->getRank3BubbleIntegralCM( b111, b11, b1, b0, s21, m1, m2 );
  }
  void bub3RM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21, double m1, double m2 )
  {
    lib()->getRank3BubbleIntegralRM( b111, b11, b1, b0, s21, m1, m2 );
  }
  void bub3NM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21 )
  {
    lib()->getRank3BubbleIntegralNM( b111, b11, b1, b0, s21 );
  }
  void tadCM( cplx r[3], const cplx& m0 ) { lib()->getTadpoleIntegralCM( r, m0 ); }
  void tadRM( cplx r[3], double m0 ) { lib()->getTadpoleIntegralRM( r, m0 ); }
  void tadNM( cplx r[3] ) { lib()->getTadpoleIntegralNM( r ); }
}
