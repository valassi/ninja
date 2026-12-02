// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Step 18i: the branches of the constructors of Basis (src/basis.cc) on massless
// momenta, lane by lane. They are used (see genvsources.sed) only if the lanes
// disagree, else the code of Ninja is used. Each lane does the same operations as
// in Ninja; the lanes that are not in a branch use dummy values (no FP exceptions).

#ifndef VNINJA_BASIS_HH
#define VNINJA_BASIS_HH

namespace vninja
{
  // e = e - r*k (only in the lanes of m)
  inline void maskedSub( RealMomentum& e, const MaskV& m, const Real& r, const RealMomentum& k )
  {
    for( int mu = 0; mu < 4; mu++ ) e[mu] = vninja_simd::select( m, e[mu] - r * k[mu], e[mu] );
  }

  // Basis(k1,k2): e1=k1, e2=k2, r1=r2=0 as input
  inline void basisLanes( const RealMomentum& k1, const RealMomentum& k2, const Real& k1q, const Real& k2q, const Real& k1k2,
                          const MaskV& k1n, const MaskV& k2n, RealMomentum& e1, RealMomentum& e2, Real& r1, Real& r2,
                          Real& mpee12 )
  {
    using vninja_simd::select;
    const MaskV only1 = k1n && !k2n, only2 = k2n && !k1n, none = !k1n && !k2n;
    const Real one( 1. ), zero( 0. );
    // k1 or k2 massless
    const Real den12 = select( only1 || only2, k1k2, one );
    r2 = select( only1, 0.5 * k2q / den12, zero );
    r1 = select( only2, 0.5 * k1q / den12, zero );
    maskedSub( e2, only1, r2, k1 );
    maskedSub( e1, only2, r1, k2 );
    mpee12 = k1k2;
    // none massless
    const Real root = sqrt( select( none, k1k2 * k1k2 - k1q * k2q, one ) );
    const Real gamma = select( none, k1k2 + select( k1k2 < 0., -one, one ) * root, one );
    const Real s1 = select( none, k1q / gamma, zero ), s2 = select( none, k2q / gamma, zero );
    const Real den = select( none, one - s1 * s2, one );
    r1 = select( none, s1, r1 );
    r2 = select( none, s2, r2 );
    for( int mu = 0; mu < 4; mu++ )
    {
      e1[mu] = select( none, ( e1[mu] - s1 * k2[mu] ) / den, e1[mu] );
      e2[mu] = select( none, ( e2[mu] - s2 * k1[mu] ) / den, e2[mu] );
    }
    const Real den2 = select( none, one + s1 * s2, one );
    mpee12 = select( none, k1k2 / den2, mpee12 );
  }

  // Basis(k): e1=k, r1=0 as input
  inline void basisLanes( const RealMomentum& k2, const Real& kq, const Real& k1k2, const MaskV& kn, RealMomentum& e1,
                          RealMomentum& e2, Real& r1, Real& mpee12 )
  {
    using vninja_simd::select;
    const MaskV massive = !kn;
    r1 = select( massive, 0.5 * kq / select( massive, k1k2, Real( 1. ) ), Real( 0. ) );
    maskedSub( e1, massive, r1, k2 );
    e2 = k2;
    mpee12 = k1k2;
  }
}

#endif // VNINJA_BASIS_HH
