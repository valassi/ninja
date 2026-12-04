// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Step 18m: the branches of the constructor Spinor(RealMomentum) (src/spinors.cc)
// on momenta along the z axis (p^0 - p^3 or p^0 + p^3 below INFRARED_EPS), lane by
// lane. They are used (see genvsources.sed) only if the lanes disagree, else the
// code of Ninja is used. Each lane does the same operations as in Ninja; the lanes
// that are not in a branch use dummy values (no square roots of negative numbers
// and no divisions by zero).

#ifndef VNINJA_SPINORS_HH
#define VNINJA_SPINORS_HH

namespace vninja
{
  // sqrt(x) if x >= 0, else I*sqrt(-x), lane by lane
  inline Complex sqrtLanes( const Real& x )
  {
    using vninja_simd::select;
    const MaskV neg = x < 0.;
    const Real r = sqrt( select( neg, -x, x ) );
    return select( neg, I * r, Complex( r ) );
  }

  // Spinor(p): mA is p^0 - p^3 ~ 0, mB0 is p^0 + p^3 ~ 0 (only used where not mA);
  // ap, ame, bp, bme are 0 as input
  inline void spinorLanes( const RealMomentum& p, const MaskV& mA, const MaskV& mB0, Complex& ap, Complex& ame,
                           Complex& bp, Complex& bme )
  {
    using vninja_simd::select;
    const MaskV mB = !mA && mB0, mC = !mA && !mB0;
    const Complex zero( 0. ), one( 1. );
    // p^0 - p^3 ~ 0 or p^0 + p^3 ~ 0: sqrt(2 p^0)
    const Complex s2 = sqrtLanes( TWO * p[0] );
    // else: sqrt(p^+), and the divisions by it
    const Complex apC = sqrtLanes( p[0] + p[3] );
    const Complex den = select( mC, apC, one );
    const Complex ameC = ( p[1] + I * p[2] ) / den;
    const Complex bmeC = ( p[1] - I * p[2] ) / den;
    ap = select( mA, s2, select( mC, apC, zero ) );
    bp = ap;
    ame = select( mB, s2, select( mC, ameC, zero ) );
    bme = select( mB, s2, select( mC, bmeC, zero ) );
  }
}

#endif // VNINJA_SPINORS_HH
