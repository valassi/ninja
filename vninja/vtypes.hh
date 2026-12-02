// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// vninja replacement of ninja/types.hh (installed as <vninja/types.hh> in the
// generated vninja sources, see genvsources.sed): Real and Complex are the
// SIMD types of simd.hh, everything else is as in ninja/types.hh.

#ifndef NINJA_TYPES_HH
#define NINJA_TYPES_HH

#include <vninja/ninja_config.h>
// vninja does not implement the higher rank (rank = n+1) case: such calls
// are evaluated by scalar Ninja (see vninja_batch.cc)
#undef NINJA_X1RANK

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>

#include <simd.hh>
#include <vpool.hh>

#include <vninja/static_arrays.hh>
#include <vninja/zero_float.hh>

#if defined(NINJA_NO_EXCEPTIONS)
# define NINJA_THROW(exception) (std::terminate())
#else
# define NINJA_THROW(exception) throw exception
#endif

#define NINJA_REAL(x) (vninja::Real(x))
#define NINJA_REAL_DEF(x) (vninja::Real(x))
#define NINJA_COMPLEX_DEF(r,i) (vninja::Complex(r,i))

namespace vninja {

  typedef vninja_simd::RealV Real;
  typedef vninja_simd::ComplexV Complex;
  using vninja_simd::MaskV;
  const double INFRARED_EPS = 1.0e-09;
  const double REAL_EPS = double(1.0e+3)*std::numeric_limits<double>::epsilon();
  const double REAL_MIN = double(1.0e+20)*std::numeric_limits<double>::min();

  typedef Real RealMasses;
  typedef Complex ComplexMasses;
  typedef ZeroFloat Massless;

  const Complex I(Real(0.),Real(1.));

  inline Real real(const Real & z) { return z; }
  inline Real real(const Complex & z) { return z.re; }
  inline Real imag(const Real &) { return Real(); }
  inline Real imag(const Complex & z) { return z.im; }
  inline Real conj(const Real & z) { return z; }
  inline Complex conj(const Complex & z) { return Complex(z.re, -z.im); }
  inline Real abs(const Real & z) { return vninja_simd::fabsv(z); }
  inline Real abs(const Complex & z) { return vninja_simd::absv(z); }
  inline Real pow(const Real & z, unsigned n) { return vninja_simd::powv(z, n); }
  inline Real sqrt(const Real & z) { return vninja_simd::sqrtv(z); }
  inline Complex sqrt(const Complex & z) { return vninja_simd::sqrtv(z); }
  inline Real log(const Real & z) { return vninja_simd::logv(z); }
  inline Complex log(const Complex & z) { return vninja_simd::logv(z); }
  inline Real cos(const Real & z) { return vninja_simd::cosv(z); }
  inline Complex cos(const Complex & z) { return vninja_simd::cosv(z); }
  inline Real sin(const Real & z) { return vninja_simd::sinv(z); }
  inline Complex sin(const Complex & z) { return vninja_simd::sinv(z); }

  inline Real norm2(const Real & x) { return x*x; }
  inline Real taxicab_norm (const Complex & z) { return abs(real(z))+abs(imag(z)); }
  inline Real taxicab_norm(const Real & x) { return abs(x); }

  template<typename X> struct const_pointer { typedef const X* type; };
  template<> struct const_pointer<ZeroFloat> { typedef ZeroFloatArray type; };

  inline Real real (ZeroFloat) { return Real(); }
  inline Complex toCmplx (const Complex & z) { return z; }
  inline Complex toCmplx (const ZeroFloat &) { return Complex(); }

  const Real ZERO = Real(0.0);
  const Real INV8 = Real(0.125);
  const Real INV4 = Real(0.25);
  const Real HALF = Real(0.5);
  const Real ONE = Real(1.);
  const Real ONEDOTFIVE = Real(1.5);
  const Real TWO = Real(2.);
  const Real THREE = Real(3.);
  const Real FOUR = Real(4.);
  const Real FIVE = Real(5.);
  const Real SIX = Real(6.);
  const Real EIGHT = Real(8.);
  const Real TWELVE = Real(12.);
  const Real SIXTEEN = Real(16.);
  const Real SQRT2 = Real(std::sqrt(2.));
  const Real SQRT3 = Real(std::sqrt(3.));
  const Real INVSQRT2 = Real(0.5*std::sqrt(2.));
  const Real INVSQRT3 = Real(1./std::sqrt(3.));
  const Real INVSQRT6 = Real(1./std::sqrt(6.));
  const Real PI = Real(M_PI);

} // namespace vninja

#endif // NINJA_TYPES_HH
