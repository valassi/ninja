// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// C API of vninja (see vninja_batch.cc). Arrays of nb lanes: tensor[i],
// smat[i] (n*n, column-major), p[i] (4*n), m2[i] (n) are the arguments of
// lane i as for ninja_tensor_evaluate_smat_cm_; the results are tot[3*i+k]
// (k=0,1,2), totr[i] and status[i].

#ifndef VNINJA_BATCH_H
#define VNINJA_BATCH_H

#include <complex>

extern "C"
{
  int vninja_width();
  // The version of vninja, of the Ninja it was built from, and the SIMD backend (e.g. for the logs)
  const char* vninja_version();
  void vninja_tensor_evaluate_batch_smat_cm( int nb, int n, int rank, int ncoef,
                                             const std::complex<double>* const tensor[],
                                             double* const smat[], const double* const p[],
                                             const std::complex<double>* const m2[], const double mur2[],
                                             std::complex<double> tot[], std::complex<double> totr[], int status[] );
  // Empty the cache of the master integrals (if ENV_VFOLD_VNINJA_MICACHE is exact or sym, see vmicache.hh)
  void vninja_clear_integral_cache();
  void vninja_print_counters();
}

#endif // VNINJA_BATCH_H
