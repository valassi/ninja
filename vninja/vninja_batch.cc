// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// vninja batch API: evaluate up to VNINJA_W Ninja tensor reductions of the
// SAME class (number of loop propagators, rank, and the same pattern of
// zero/non-zero masses) at once, one per SIMD lane, with Ninja compiled for
// Real=RealV and Complex=ComplexV (namespace vninja, see genvsources.sed and
// simd.hh). The master integrals of each lane come from the scalar Ninja
// integral library (vninja_scalar.cc). If the lanes diverge in a
// data-dependent branch, or if the result is not a success, the batch is
// evaluated again lane by lane with scalar Ninja, so that the results are
// always those of scalar Ninja.

#include <vninja/ninja.hh>
#include <vninja/integral_library.hh>
#include <vninja/tensor_ninja.hh>

#include "vninja_batch.h"
#include "vninja_scalar.hh"

#include <cstdlib>
#include <cstdio>
#include <map>

#ifdef VNINJA_DEBUG_DIVERGENCE
namespace vninja_simd
{
  static std::map<void*, long> divergenceSites;
  void divergenceSite( void* addr ) { divergenceSites[addr]++; }
}
#endif

using vninja_simd::W;
typedef std::complex<double> cplx;

namespace
{
  using vninja::Complex;
  using vninja::Real;

  // Integral library of vninja: lane by lane with the scalar Ninja library
  class LaneIntegralLibrary : public vninja::IntegralLibrary
  {
  public:
    virtual void init( Real muRsq ) { mur2_ = muRsq; }
    virtual void exit() {}
    virtual void getBoxIntegralRM( Complex rslt[3], Real s21, Real s32, Real s43, Real s14, Real s31, Real s42,
                                   Real m1sq, Real m2sq, Real m3sq, Real m4sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::boxRM( r, s21[i], s32[i], s43[i], s14[i], s31[i], s42[i], m1sq[i], m2sq[i], m3sq[i], m4sq[i] );
        set( rslt, r, i );
      }
    }
    virtual void getBoxIntegralCM( Complex rslt[3], Real s21, Real s32, Real s43, Real s14, Real s31, Real s42,
                                   const Complex& m1sq, const Complex& m2sq, const Complex& m3sq, const Complex& m4sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::boxCM( r, s21[i], s32[i], s43[i], s14[i], s31[i], s42[i], m1sq.lane( i ), m2sq.lane( i ),
                              m3sq.lane( i ), m4sq.lane( i ) );
        set( rslt, r, i );
      }
    }
    virtual void getTriangleIntegralRM( Complex rslt[3], Real s21, Real s32, Real s13, Real m1sq, Real m2sq, Real m3sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::triRM( r, s21[i], s32[i], s13[i], m1sq[i], m2sq[i], m3sq[i] );
        set( rslt, r, i );
      }
    }
    virtual void getTriangleIntegralCM( Complex rslt[3], Real s21, Real s32, Real s13,
                                        const Complex& m1sq, const Complex& m2sq, const Complex& m3sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::triCM( r, s21[i], s32[i], s13[i], m1sq.lane( i ), m2sq.lane( i ), m3sq.lane( i ) );
        set( rslt, r, i );
      }
    }
    virtual void getBubbleIntegralRM( Complex rslt[3], Real s21, Real m1sq, Real m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bubRM( r, s21[i], m1sq[i], m2sq[i] );
        set( rslt, r, i );
      }
    }
    virtual void getBubbleIntegralCM( Complex rslt[3], Real s21, const Complex& m1sq, const Complex& m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bubCM( r, s21[i], m1sq.lane( i ), m2sq.lane( i ) );
        set( rslt, r, i );
      }
    }
    virtual void getRank2BubbleIntegralRM( Complex b11[3], Complex b1[3], Complex b0[3], Real s21, Real m1sq, Real m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub2RM( r11, r1, r0, s21[i], m1sq[i], m2sq[i] );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getRank2BubbleIntegralCM( Complex b11[3], Complex b1[3], Complex b0[3], Real s21,
                                           const Complex& m1sq, const Complex& m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub2CM( r11, r1, r0, s21[i], m1sq.lane( i ), m2sq.lane( i ) );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getRank3BubbleIntegralRM( Complex b111[3], Complex b11[3], Complex b1[3], Complex b0[3], Real s21,
                                           Real m1sq, Real m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r111[3], r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub3RM( r111, r11, r1, r0, s21[i], m1sq[i], m2sq[i] );
        set( b111, r111, i );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getRank3BubbleIntegralCM( Complex b111[3], Complex b11[3], Complex b1[3], Complex b0[3], Real s21,
                                           const Complex& m1sq, const Complex& m2sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r111[3], r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub3CM( r111, r11, r1, r0, s21[i], m1sq.lane( i ), m2sq.lane( i ) );
        set( b111, r111, i );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getTadpoleIntegralRM( Complex rslt[3], Real m0sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::tadRM( r, m0sq[i] );
        set( rslt, r, i );
      }
    }
    virtual void getTadpoleIntegralCM( Complex rslt[3], const Complex& m0sq )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::tadCM( r, m0sq.lane( i ) );
        set( rslt, r, i );
      }
    }
    virtual void getBoxIntegralNM( Complex rslt[3], Real s21, Real s32, Real s43, Real s14, Real s31, Real s42 )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::boxNM( r, s21[i], s32[i], s43[i], s14[i], s31[i], s42[i] );
        set( rslt, r, i );
      }
    }
    virtual void getTriangleIntegralNM( Complex rslt[3], Real s21, Real s32, Real s13 )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::triNM( r, s21[i], s32[i], s13[i] );
        set( rslt, r, i );
      }
    }
    virtual void getBubbleIntegralNM( Complex rslt[3], Real s21 )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bubNM( r, s21[i] );
        set( rslt, r, i );
      }
    }
    virtual void getRank2BubbleIntegralNM( Complex b11[3], Complex b1[3], Complex b0[3], Real s21 )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub2NM( r11, r1, r0, s21[i] );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getRank3BubbleIntegralNM( Complex b111[3], Complex b11[3], Complex b1[3], Complex b0[3], Real s21 )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r111[3], r11[3], r1[3], r0[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::bub3NM( r111, r11, r1, r0, s21[i] );
        set( b111, r111, i );
        set( b11, r11, i );
        set( b1, r1, i );
        set( b0, r0, i );
      }
    }
    virtual void getTadpoleIntegralNM( Complex rslt[3] )
    {
      for( int i = 0; i < W; i++ )
      {
        cplx r[3];
        vninja_scalar::init( mur2_[i] );
        vninja_scalar::tadNM( r );
        set( rslt, r, i );
      }
    }
  private:
    static void set( Complex rslt[3], const cplx r[3], int i )
    {
      for( int k = 0; k < 3; k++ ) rslt[k].setLane( i, r[k] );
    }
    Real mur2_;
  };

  LaneIntegralLibrary laneLibrary;

  struct Counters
  {
    long ncalls = 0, nlanes = 0, nfallbackDiverged = 0, nfallbackStatus = 0;
  } counters;

  void scalarLane( int i, int n, int rank, const cplx* const tensor[], double* const smat[], const double* const p[],
                   const cplx* const m2[], const double mur2[], cplx tot[], cplx totr[], int status[] )
  {
    ninja_tensor_evaluate_smat_cm_( tensor[i], n, rank, smat[i], p[i], m2[i], mur2[i], &tot[3 * i], totr[i], status[i] );
  }
}

extern "C"
{
  int vninja_width() { return W; }

#ifndef VNINJA_VERSION_STRING
#define VNINJA_VERSION_STRING "vninja (unknown version)"
#endif
  const char* vninja_version() { return VNINJA_VERSION_STRING; }

  void vninja_tensor_evaluate_batch_smat_cm( int nb, int n, int rank, int ncoef, const cplx* const tensor[],
                                             double* const smat[], const double* const p[], const cplx* const m2[],
                                             const double mur2[], cplx tot[], cplx totr[], int status[] )
  {
    if( nb < 1 || nb > W )
    {
      std::fprintf( stderr, "ERROR! vninja_tensor_evaluate_batch_smat_cm: nb=%d (max %d)\n", nb, W );
      std::exit( 1 );
    }
    counters.ncalls++;
    counters.nlanes += nb;
    constexpr int maxn = 8, maxcoef = 256; // the sizes of the arrays below
    if( rank > n || n > maxn || ncoef > maxcoef ) // higher rank (not implemented in vninja) or larger loops
    {
      for( int i = 0; i < nb; i++ ) scalarLane( i, n, rank, tensor, smat, p, m2, mur2, tot, totr, status );
      return;
    }
    if( vninja::getIntegralLibrary() != static_cast<vninja::IntegralLibrary*>( &laneLibrary ) )
      vninja::setDefaultIntegralLibrary( laneLibrary );
    // Gather the inputs of the nb lanes (the unused lanes repeat lane 0)
    Complex tensorV[maxcoef];
    Real smatV[maxn * maxn];
    vninja::RealMomentum pV[maxn];
    Complex m2V[maxn];
    Real mur2V;
    for( int i = 0; i < W; i++ )
    {
      int j = ( i < nb ? i : 0 );
      for( int k = 0; k < ncoef; k++ ) tensorV[k].setLane( i, tensor[j][k] );
      for( int k = 0; k < n * n; k++ ) smatV[k].lane( i ) = smat[j][k];
      for( int k = 0; k < n; k++ )
        for( int mu = 0; mu < 4; mu++ ) pV[k][mu].lane( i ) = p[j][4 * k + mu];
      for( int k = 0; k < n; k++ ) m2V[k].setLane( i, m2[j][k] );
      mur2V.lane( i ) = mur2[j];
    }
    // Evaluate all lanes at once
    vninja_simd::diverged() = false;
    vninja::TensorNumerator num( n, rank, tensorV );
    vninja::Amplitude<vninja::ComplexMasses> amp( n, rank, pV, m2V );
    amp.setRenormalizationScale( mur2V );
    amp.setSMatrix( smatV );
    int ret = amp.evaluate( num );
    if( vninja_simd::diverged() || ret != vninja::Amplitude<vninja::ComplexMasses>::SUCCESS )
    {
      // Fall back to scalar Ninja, lane by lane
      if( vninja_simd::diverged() ) counters.nfallbackDiverged++;
      else counters.nfallbackStatus++;
      for( int i = 0; i < nb; i++ ) scalarLane( i, n, rank, tensor, smat, p, m2, mur2, tot, totr, status );
      return;
    }
    Complex r0 = amp[0], r1 = amp[1], r2 = amp[2], rr = amp.getRationalPart();
    for( int i = 0; i < nb; i++ )
    {
      tot[3 * i + 0] = r0.lane( i );
      tot[3 * i + 1] = r1.lane( i );
      tot[3 * i + 2] = r2.lane( i );
      totr[i] = rr.lane( i );
      status[i] = ret;
    }
  }

  void vninja_clear_integral_cache() { vninja_scalar::clearCache(); }

  void vninja_print_counters()
  {
    vninja_scalar::printCache();
    std::printf( "vninja: %ld batch calls, %ld lanes (%.1f%% of %d), fallbacks to scalar: %ld (lanes diverged) + %ld (status)\n",
                 counters.ncalls, counters.nlanes, ( counters.ncalls ? 100. * counters.nlanes / counters.ncalls / W : 0. ), W,
                 counters.nfallbackDiverged, counters.nfallbackStatus );
#ifdef VNINJA_DEBUG_DIVERGENCE
    for( auto& kv : vninja_simd::divergenceSites ) std::printf( "vninja: divergence at %p: %ld\n", kv.first, kv.second );
#endif
  }
}
