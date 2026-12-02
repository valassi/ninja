# Copyright (C) 2026 CERN.
# Licensed under the GNU General Public License (version 3 or later), as Ninja.
# Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
# Developed within project MadVfold (arXiv:2609.23500).
#
# Generate the vninja sources (Ninja with Real=RealV, Complex=ComplexV, in
# namespace vninja) from the Ninja sources, as src/quadsources/genquadsources.sed
# does for quadninja. The internal headers are found in the generated
# directory itself (it comes first in the include path).

# public headers and namespaces
s;#[ ]*include[ ]*<ninja/;#include <vninja/;g
s/namespace [ ]*ninja/namespace vninja/g
s/namespace [ ]*samurai/namespace vsamurai/g
s/ninja::/vninja::/g
s/samurai::/vsamurai::/g

# ninja.cc: the forwarding quadninja::printBanner must not be defined twice
s/^namespace quadninja {/namespace vninja_noquad {/

# ninja.cc: no default integral library (vninja_batch.cc sets its own)
s/IntegralLibrary \* Options::mis = & avh_olo;/IntegralLibrary * Options::mis = 0;/
s/IntegralLibrary \* Options::mis = & loop_tools;/IntegralLibrary * Options::mis = 0;/

# cuts.cc (Options::chop, only used for verbose output): Real, not double
s/^    double x, y;$/    Real x, y;/

# basis.cc: sign(x,s) lane by lane (instead of a data-dependent branch)
s/^    return sign < 0\. ? -x : x;$/    return vninja_simd::select(sign < 0., -x, x);/

# ninja_implem.cxx: the largest invariant (only its value is used), lane by lane
s/^  Real scale_choice = \*max_element(invariants,invariants + 10);$/  Real scale_choice = vninja_simd::maxElementV(invariants, 10);/

# spinors.cc: the square roots of p^+ and 2*p^0 (real, or imaginary if negative) lane by lane
s/(p\[0\] < 0\. ? I\*sqrt(-TWO\*p\[0\]) : sqrt(TWO\*p\[0\]))/vninja_simd::select(p[0] < 0., I*sqrt(-TWO*p[0]), Complex(sqrt(TWO*p[0])))/
s/(p\[0\]+p\[3\] < 0\. ? I\*sqrt(-p\[0\]-p\[3\])    : sqrt(p\[0\]+p\[3\]))/vninja_simd::select(p[0]+p[3] < 0., I*sqrt(-p[0]-p[3]), Complex(sqrt(p[0]+p[3])))/
