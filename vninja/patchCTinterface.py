#!/usr/bin/env python3
# Copyright (C) 2026 CERN.
# Licensed under the GNU General Public License (version 3 or later), as Ninja.
# Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
# Developed within project MadVfold (arXiv:2609.23500).
"""Patch a MadLoop CT_interface.f (V0_* directory of a MadGraph NLO process,
optimized loop output, Ninja reduction) so that it dumps every
double-precision NINJA_TENSOR_EVALUATE call (inputs and outputs) and every
CLEAR_CACHES call (one per phase-space point) to a binary file.

The dump is written only if the environment variable VNINJA_DUMP is set to
the output file name (at most VNINJA_DUMP_MAXCALLS records, default 10^6).
Rebuild the process after patching (make in the P directory relinks
libMadLoop.a and madevent). Replay the dump with ninja_replay.

Record layout (Fortran stream I/O, native byte order, no record markers):
  int32 type: 1 = NINJA_TENSOR_EVALUATE call, 2 = CLEAR_CACHES
  type 1: int32 n, rank, ncoef, id, ctmode, status
          real64 mur2
          complex128 tensor(ncoef)   (as passed to Ninja, after the q->-q inversion)
          real64 s_mat(n,n)          (column-major)
          real64 p(0:3,n)
          complex128 m2(n)
          complex128 tot(0:2), totr  (Ninja results)
  type 2: nothing else

Usage: patchCTinterface.py <V0 dir>/CT_interface.f   (keeps a .orig copy)
"""
import shutil
import sys

DUMPSUB = '''
C     VNINJA (vectorized Ninja project): dump of the Ninja calls, see
C     test-ninja/vninja/patchCTinterface.py (enabled by env VNINJA_DUMP)
      SUBROUTINE VNINJA_DUMP(ITYPE,N,RANK,NCOEF,ID,CTMODE,STATUS,MUR2
     $ ,TENSOR,SMAT,P,M2,TOT,TOTR)
      IMPLICIT NONE
      INTEGER ITYPE,N,RANK,NCOEF,ID,CTMODE,STATUS
      REAL*8 MUR2,SMAT(N,N),P(0:3,N)
      COMPLEX*16 TENSOR(NCOEF),M2(N),TOT(0:2),TOTR
      INTEGER*4 I4(6)
      INTEGER, SAVE :: IUNIT=-1, NREC=0, MAXREC=1000000
      LOGICAL, SAVE :: FIRST=.TRUE., ON=.FALSE.
      CHARACTER(LEN=1024) FNAME
      INTEGER LEN, ISTAT
      IF (FIRST) THEN
        FIRST=.FALSE.
        CALL GET_ENVIRONMENT_VARIABLE('VNINJA_DUMP',FNAME,LEN,ISTAT)
        IF (ISTAT.EQ.0 .AND. LEN.GT.0) THEN
          ON=.TRUE.
          OPEN(NEWUNIT=IUNIT,FILE=FNAME(1:LEN),ACCESS='STREAM'
     $     ,FORM='UNFORMATTED',STATUS='REPLACE')
          CALL GET_ENVIRONMENT_VARIABLE('VNINJA_DUMP_MAXCALLS',FNAME
     $     ,LEN,ISTAT)
          IF (ISTAT.EQ.0 .AND. LEN.GT.0) READ(FNAME(1:LEN),*) MAXREC
          WRITE(*,*) 'VNINJA: dumping Ninja calls to VNINJA_DUMP, max'
     $     ,MAXREC
        ENDIF
      ENDIF
      IF (.NOT.ON) RETURN
      IF (NREC.GE.MAXREC) RETURN
      I4(1)=ITYPE
      WRITE(IUNIT) I4(1)
      IF (ITYPE.EQ.1) THEN
        NREC=NREC+1
        I4(1)=N
        I4(2)=RANK
        I4(3)=NCOEF
        I4(4)=ID
        I4(5)=CTMODE
        I4(6)=STATUS
        WRITE(IUNIT) I4, MUR2, TENSOR, SMAT, P, M2, TOT, TOTR
      ENDIF
      END
'''

def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    fname = sys.argv[1]
    txt = open(fname).read()
    if 'VNINJA_DUMP' in txt:
        print('ERROR! %s is already patched' % fname)
        sys.exit(1)
    # 1. The DP call in NINJA_LOOP (the MP call has MP_ arguments)
    call = ('      CALL NINJA_TENSOR_EVALUATE(TENSORCOEFS,NLOOPLINE,RANK,REAL_S_MAT\n'
            '     $ ,P_NINJA,M2L,MU_R**2,NINJA_RES,R1,NINJA_STATUS)\n')
    if txt.count(call) != 1:
        print('ERROR! the DP NINJA_TENSOR_EVALUATE call was found %d times' % txt.count(call))
        sys.exit(1)
    txt = txt.replace(call, call +
                      'C     VNINJA: dump this call (if env VNINJA_DUMP is set)\n'
                      '      CALL VNINJA_DUMP(1,NLOOPLINE,RANK,CURR_MAXCOEF,ID,CTMODE\n'
                      '     $ ,NINJA_STATUS,MU_R**2,TENSORCOEFS,REAL_S_MAT,P_NINJA,M2L\n'
                      '     $ ,NINJA_RES,R1)\n')
    txt += DUMPSUB
    # 2. The cache clearing (one per phase-space point): CLEAR_CACHES is in
    # loop_matrix.f in the same directory
    clear = '      CALL NINJA_CLEAR_INTEGRAL_CACHE()\n'
    lmname = fname.replace('CT_interface.f', 'loop_matrix.f')
    lm = open(lmname).read()
    if lm.count(clear) != 1:
        print('ERROR! NINJA_CLEAR_INTEGRAL_CACHE found %d times in %s' % (lm.count(clear), lmname))
        sys.exit(1)
    lm = lm.replace(clear, clear +
                    'C     VNINJA: dump the cache clearing (if env VNINJA_DUMP is set)\n'
                    '      CALL VNINJA_DUMP_CLEAR()\n')
    lm += '''
C     VNINJA (vectorized Ninja project): cache clearing marker in the dump
      SUBROUTINE VNINJA_DUMP_CLEAR()
      IMPLICIT NONE
      REAL*8 DUM(1)
      COMPLEX*16 CDUM(3)
      CALL VNINJA_DUMP(2,1,0,1,0,0,0,0D0,CDUM,DUM,DUM,CDUM,CDUM,CDUM(1))
      END
'''
    # Write both files only after both patches succeeded
    shutil.copy(fname, fname + '.orig')
    open(fname, 'w').write(txt)
    print('Patched %s (NINJA_TENSOR_EVALUATE dump)' % fname)
    shutil.copy(lmname, lmname + '.orig')
    open(lmname, 'w').write(lm)
    print('Patched %s (CLEAR_CACHES marker)' % lmname)

if __name__ == '__main__':
    main()
