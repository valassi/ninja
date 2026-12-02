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

#include "vninja_scalar.hh"

namespace vninja_scalar
{
  using ninja::Complex;
  using ninja::Real;

  static ninja::IntegralLibrary* lib() { return ninja::getIntegralLibrary(); }

  void init( double mur2 ) { lib()->init( mur2 ); }
  void exit() { lib()->exit(); }

  void boxCM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42,
              const cplx& m1, const cplx& m2, const cplx& m3, const cplx& m4 )
  {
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
