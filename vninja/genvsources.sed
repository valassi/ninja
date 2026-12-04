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

# Step 18e: the arrays allocated in each call come from a memory pool (vpool.hh)
# cuts_vector.hh: the cuts
s/data_ = new T\[n\];/data_ = vninja_pool::newArray<T>(n);/
/~CutsVectorBase_()/,/}/s/delete \[\] data_;/vninja_pool::deleteArray(data_);/
# cuts.hh: the partitions cp of each cut
s/cp = new PartitionInt\[nlegs - legs\];/cp = vninja_pool::newArray<PartitionInt>(nlegs - legs);/
s/delete \[\] cp;/vninja_pool::deleteArray(cp);/
# tensor_ninja.cc and ninja/tensor_ninja.hh: the tensors of TensorNumerator
s/new Complex\[ten_ncoeff(r)\]/vninja_pool::newArray<Complex>(ten_ncoeff(r))/
s/delete \[\] \(t[0-7]_\);/vninja_pool::deleteArray(\1);/

# Step 18i: basis.cc, the branches on massless momenta lane by lane if the lanes disagree (vbasis.hh)
s/^#include <basis.hh>$/#include <basis.hh>\n#include <vbasis.hh>/
s/^    bool \(k1n\|k2n\|kn\) = abs(/    const MaskV \1 = abs(/
s/^    if (k1n && k2n) {$/    if (vninja_simd::mixed(k1n) || vninja_simd::mixed(k2n)) {\n      basisLanes(k1,k2,k1q,k2q,k1k2,k1n,k2n,e1,e2,r1,r2,mpee12);\n    } else if (k1n \&\& k2n) {/
s/^    if (kn) {$/    if (vninja_simd::mixed(kn)) {\n      basisLanes(k2,kq,k1k2,kn,e1,e2,r1,mpee12);\n    } else if (kn) {/

# Step 18m: spinors.cc, the branches of Spinor(RealMomentum) on momenta along z lane by lane if the lanes disagree (vspinors.hh)
s/^#include <vninja\/spinors.hh>$/#include <vninja\/spinors.hh>\n#include <vspinors.hh>/
s/^    if (taxicab_norm(p\[0\] - p\[3\]) < INFRARED_EPS) {$/    const MaskV vA = taxicab_norm(p[0] - p[3]) < INFRARED_EPS;\n    const MaskV vB = taxicab_norm( p[0] + p[3]) < INFRARED_EPS;\n    if (vninja_simd::mixed(vA) || vninja_simd::mixed(!vA \&\& vB)) {\n      spinorLanes(p,vA,vB,ap,ame,bp,bme);\n    } else if (vA) {/

# Step 18o: tensor_ninja.cc, ten_build and ten_build_add read the components of v once (local copies), instead of
# reloading them for each coefficient (the compiler cannot exclude that the stores to t0 modify v): same operations
/^    inline void ten_build\(_add\)\?(unsigned rank,$/,/^    }$/{
s/^      const unsigned r3 = ten_ncoeff_comp3(rank);$/&\n      const Complex v1 = v[1], v2 = v[2], v3 = v[3];/
s/v\[\([123]\)\]\*t1\[i\]/v\1*t1[i]/
}
