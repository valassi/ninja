// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Reader of the dumps of MadLoop's Ninja calls (see patchCTinterface.py).

#ifndef VNINJA_DUMP_READER_H
#define VNINJA_DUMP_READER_H

#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <vector>

typedef std::complex<double> cplx;

namespace dumpreader
{
  // One record of the dump: a Ninja call or a cache clearing
  struct Record
  {
    int type = 0; // 1 = call, 2 = clear cache
    int n = 0, rank = 0, ncoef = 0, id = 0, ctmode = 0, status = 0;
    double mur2 = 0;
    std::vector<cplx> tensor;
    std::vector<double> smat, p;
    std::vector<cplx> m2;
    cplx tot[3];
    cplx totr;
  };

  template<typename T>
  bool readn( std::ifstream& in, T* data, size_t n )
  {
    in.read( reinterpret_cast<char*>( data ), sizeof( T ) * n );
    return (bool)in;
  }

  bool readRecord( std::ifstream& in, Record& r )
  {
    int i4[6];
    if( !readn( in, &r.type, 1 ) ) return false;
    if( r.type == 2 ) return true;
    if( r.type != 1 )
    {
      std::fprintf( stderr, "ERROR! bad record type %d\n", r.type );
      std::exit( 1 );
    }
    if( !readn( in, i4, 6 ) ) return false;
    r.n = i4[0];
    r.rank = i4[1];
    r.ncoef = i4[2];
    r.id = i4[3];
    r.ctmode = i4[4];
    r.status = i4[5];
    r.tensor.resize( r.ncoef );
    r.smat.resize( r.n * r.n );
    r.p.resize( 4 * r.n );
    r.m2.resize( r.n );
    return readn( in, &r.mur2, 1 ) && readn( in, r.tensor.data(), r.ncoef ) &&
           readn( in, r.smat.data(), r.n * r.n ) && readn( in, r.p.data(), 4 * r.n ) &&
           readn( in, r.m2.data(), r.n ) && readn( in, r.tot, 3 ) && readn( in, &r.totr, 1 );
  }

  double relDiff( cplx a, cplx b )
  {
    double d = std::abs( a - b ), s = std::max( std::abs( a ), std::abs( b ) );
    return ( s == 0 ? 0 : d / s );
  }

  bool sameBits( cplx a, cplx b ) { return std::memcmp( &a, &b, sizeof( cplx ) ) == 0; }

}

#endif // VNINJA_DUMP_READER_H
