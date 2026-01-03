! Copyright

! The University Montpellier 2, a scientific, cultural and professional
! public establishment whose registered office is at
! Place Eugène Bataillon - 34095 Montpellier CEDEX 05 - France.
! N° SIREN 193 410 883, APE Code 803Z
! represented by its President, Danièle HERIN.

! Authors : Dr. Sébastien Le Roux (sebastien.leroux@ipcms.unistra.fr)
!           Pr. Philippe Jund (pjund@univ-montp2.fr)

! This software is a computer program whose purpose is to analyse
! the results of molecular dynamics simulations.
! This code is named R.I.N.G.S “Rigorous Investigation of Networks
! Generated using Simulations” and its main feature is the analysis of
! the connectivity using ring statistics.

! This software is governed by the CeCILL-B license under French law and
! abiding by the rules of distribution of free software.
! You can  use, modify and/ or redistribute the software under the terms
! of the [CeCILL|CeCILL-B|CeCILL-C] license as circulated by CEA, CNRS
! and INRIA at the following URL:
! "http://www.cecill.info".

! As a counterpart to the access to the source code and  rights to copy,
! modify and redistribute granted by the license, users are provided only
! with a limited warranty  and the software's author, the holder of the
! economic rights,  and the successive licensors have only limited
! liability.

! In this respect, the user's attention is drawn to the risks associated
! with loading,  using,  modifying and/or developing or reproducing the
! software by the user in light of its specific status of free software,
! that may mean  that it is complicated to manipulate,  and  that  also
! therefore means  that it is reserved for developers  and  experienced
! professionals having in-depth computer knowledge. Users are therefore
! encouraged to load and test the software's suitability as regards their
! requirements in conditions enabling the security of their systems and/or
! data to be ensured and,  more generally, to use and operate it in the
! same conditions as regards security.

! The fact that you are presently reading this means that you have had
! knowledge of the CeCILL-B license and that you accept its terms.

#include "header-mpi.h"

SUBROUTINE DISTMTX(NAN, LAN, INFP)

!
! Compute the distance matrix - neighbors table
!

USE PARAMETERS

INTEGER, INTENT(IN) :: NAN, INFP
INTEGER, DIMENSION(NAN), INTENT(IN) :: LAN

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Distance matrix"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(VOISJ(MAXN,NAN,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "VOISJ"
  STOP
endif
allocate(CONTJ(NAN,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CONTJ"
  STOP
endif

CONTJ(:,:)=0
VOISJ(:,:,:)=0

do k=1, NS

  do i=1, NAN-1

    do j=i+1, NAN

      if (LAN(i).ne.LAN(j) .or. .not.ABAB) then
        if (INFP .eq. 0) then
          call CALCRIJ(i,j,k,k)
        else
! Box has been developped
! To apply new PBC
          call CALCRIJ(i,j,-2,k)
! Not to apply new PBC
!        call CALCRIJ(i,j,-3,k)
        endif

! / g(r) Partielles
        if (Dij .le. Gr_CUT(LAN(i),LAN(j))) then
          if (Dij .le. Gr_cutoff) then
            CONTJ(i,k)=CONTJ(i,k)+1
            VOISJ(CONTJ(i,k),i,k)=j
            CONTJ(j,k)=CONTJ(j,k)+1
            VOISJ(CONTJ(j,k),j,k)=i
          endif
        endif
      endif

    enddo

  enddo

enddo

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
  if (NAN .eq. NA) NBX=1
  write (6, '(/,13x," => Distance matrix ",I1,"x",I1,"x",I1," computed <= ")') NBX, NBX, NBX
endif

#else

if (NAN .eq. NA) NBX=1
write (6, '(/,13x," => Distance matrix ",I1,"x",I1,"x",I1," computed <= ")') NBX, NBX, NBX

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DMTX allocation of ",a15)

END SUBROUTINE
