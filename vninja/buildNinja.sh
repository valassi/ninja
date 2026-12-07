#!/bin/bash
# Copyright (C) 2026 CERN.
# Licensed under the GNU General Public License (version 3 or later), as Ninja.
# Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
# Developed within project MadVfold (arXiv:2609.23500).
#
# Build this Ninja with the same configuration as the MadGraph HEPTools
# installer (HEPToolsInstallers/installNinja.sh: OneLOop, higher rank,
# quadninja, -O2 -fcx-fortran-rules -fno-exceptions -fno-rtti), out of the
# git tree: the sources are copied to <builddir>/Ninja (autotools files are
# generated there) and installed in <builddir>/install (always from scratch).
#
# Usage: buildNinja.sh <MadGraph dir> [<builddir>]
#   (default builddir: build in the top directory of this repo)
set -e
if [ "$1" == "" ] || [ "$3" != "" ]; then echo "Usage: $0 <MadGraph dir> [<builddir>]"; exit 1; fi
topdir=$(cd $(dirname $0)/..; pwd -P)
mgdir=$(cd $1; pwd -P)
olo=${mgdir}/HEPTools/oneloop
if [ ! -f ${olo}/libavh_olo.a ]; then echo "ERROR! ${olo}/libavh_olo.a not found"; exit 1; fi
# At runtime, the references of libvninja_<backend>.so to scalar Ninja (the
# master integrals, the fallbacks) are resolved by the libninja of HEPTools
# that madevent is linked to: this must be the same version of Ninja, with the
# same configuration, as the Ninja built here (no check is possible at runtime)
ver=$(sed -n 's/^AC_INIT(\[Ninja\], *\[\([^]]*\)\]).*/\1/p' ${topdir}/configure.ac)
hnj=${mgdir}/HEPTools/ninja
hver=$(${hnj}/bin/ninja-config --version 2>/dev/null || true)
if [ "${hver}" != "${ver}" ]; then
  echo "ERROR! this is Ninja ${ver}, but the Ninja of ${mgdir}/HEPTools is '${hver}'"; exit 1
fi
if [ "$(${hnj}/bin/ninja-config --quadninja)" != "true" ]; then
  echo "ERROR! the Ninja of ${mgdir}/HEPTools has no quadninja (this build has it)"; exit 1
fi
bld=${2:-${topdir}/build}
# Always a clean build: file times on some file systems are not reliable
# enough for incremental builds (e.g. ahead of the system clock)
mkdir -p ${bld}
bld=$(cd ${bld}; pwd -P)
rm -rf ${bld}/Ninja ${bld}/install
mkdir -p ${bld}/Ninja
rsync -a --exclude=.git --exclude='/build*' --exclude=vninja ${topdir}/ ${bld}/Ninja/
cd ${bld}/Ninja
autoreconf -fi > ${bld}/autoreconf.log 2>&1
./configure --prefix=${bld}/install --enable-higher_rank --with-avholo="-L${olo} -lavh_olo" \
  FCINCLUDE=-I${olo} CXX=g++ CXXFLAGS="-O2 -fcx-fortran-rules -fno-exceptions -fno-rtti" \
  CPPFLAGS="-DNINJA_NO_EXCEPTIONS -fPIC" --enable-quadninja LIBS=-lstdc++ > ${bld}/configure.log 2>&1
make > ${bld}/make.log 2>&1
make install > ${bld}/install.log 2>&1
# The same configuration as in HEPTools (the generated ninja_config.h)
cfg=include/ninja/ninja_config.h
if ! cmp -s ${hnj}/${cfg} ${bld}/install/${cfg}; then
  echo "ERROR! ${bld}/install/${cfg} differs from ${hnj}/${cfg}"; exit 1
fi
echo "Ninja ${ver} installed in ${bld}/install (the same version and configuration as in ${mgdir}/HEPTools)"
