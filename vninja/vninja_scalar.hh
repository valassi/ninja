// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Interface between the vninja and scalar Ninja translation units: plain
// double/std::complex<double> functions (no Ninja types), see vninja_scalar.cc.

#ifndef VNINJA_SCALAR_HH
#define VNINJA_SCALAR_HH

#include <complex>

namespace vninja_scalar
{
  typedef std::complex<double> cplx;
  void init( double mur2 );
  void exit();
  void clearCache(); // step 18h
  void printCache();
  void boxCM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42,
              const cplx& m1, const cplx& m2, const cplx& m3, const cplx& m4 );
  void boxRM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42,
              double m1, double m2, double m3, double m4 );
  void boxNM( cplx r[3], double s21, double s32, double s43, double s14, double s31, double s42 );
  void triCM( cplx r[3], double s21, double s32, double s13, const cplx& m1, const cplx& m2, const cplx& m3 );
  void triRM( cplx r[3], double s21, double s32, double s13, double m1, double m2, double m3 );
  void triNM( cplx r[3], double s21, double s32, double s13 );
  void bubCM( cplx r[3], double s21, const cplx& m1, const cplx& m2 );
  void bubRM( cplx r[3], double s21, double m1, double m2 );
  void bubNM( cplx r[3], double s21 );
  void bub2CM( cplx b11[3], cplx b1[3], cplx b0[3], double s21, const cplx& m1, const cplx& m2 );
  void bub2RM( cplx b11[3], cplx b1[3], cplx b0[3], double s21, double m1, double m2 );
  void bub2NM( cplx b11[3], cplx b1[3], cplx b0[3], double s21 );
  void bub3CM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21, const cplx& m1, const cplx& m2 );
  void bub3RM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21, double m1, double m2 );
  void bub3NM( cplx b111[3], cplx b11[3], cplx b1[3], cplx b0[3], double s21 );
  void tadCM( cplx r[3], const cplx& m0 );
  void tadRM( cplx r[3], double m0 );
  void tadNM( cplx r[3] );
}

// The scalar Ninja entry point used by MadLoop (src/ninja_wraps.cc)
extern "C" void ninja_tensor_evaluate_smat_cm_( const std::complex<double>* tensor, const int& n, const int& rank,
                                                double* s_mat, const double* p, const std::complex<double>* m2,
                                                const double& mur2, std::complex<double> tot[3],
                                                std::complex<double>& totr, int& return_status );

#endif // VNINJA_SCALAR_HH
