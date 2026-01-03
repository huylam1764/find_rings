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

SUBROUTINE BARYCR (BRG, BTRG, BARYCRD, NBARYC)

USE PARAMETERS

LOGICAL :: CHANGED
LOGICAL :: MODB

INTEGER :: seed
INTEGER, INTENT(IN) :: BRG
INTEGER, INTENT(INOUT), DIMENSION(NS,TAILLD) :: NBARYC

CHARACTER(LEN=3), INTENT(IN) :: BTRG
DOUBLE PRECISION :: keep
DOUBLE PRECISION, INTENT(INOUT), DIMENSION(NS,NUMA,3,TAILLD) :: BARYCRD


  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  call CHARINT(Nom, BRG)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  NAME_SUB(NSUB) = "      Choose rings BC "//BTRG//" "//Nom(2:LEN_TRIM(Nom))
  TIME_PANEL(NSUB) = COUNTER

MODB=.false.
! If MODB=.true. then too close ring's barycenters will be deleted from further evaluation
! This is still experimental and must be used with caution
if (MODB) then

do m=1, NS

do h=3, TAILLD

  CHANGED=.true. 
  do while (CHANGED)

    CHANGED=.false.

    do i=1, NBARYC(m,h)-1

      do j=i+1, NBARYC(m,h)

        do l=1, 3

          Rij(l)=BARYCRD(m,i,l,h)-BARYCRD(m,j,l,h)

        enddo

        call CALCRIJ (0,0,0,h)

        if (Dij .le. 1.75) then 

          seed=1725465
          call RAN3(seed+h**3+j**2+l**5, keep)

          if (keep .ge. 0.5) then

            do k=1, 3
              BARYCRD(m,i,k,h)=BARYCRD(m,j,k,h)
            enddo
            IDBAR(m,i,h)=IDBAR(m,j,h)

          endif

          do k=j, NBARYC(m,h)-1
            do l=1, 3
              BARYCRD(m,k,l,h)=BARYCRD(m,k+1,l,h)
            enddo
            IDBAR(m,k,h)=IDBAR(m,k+1,h)
          enddo
          IDBAR(m,NBARYC(m,h),h)=0
          NBARYC(m,h)=NBARYC(m,h)-1
          CHANGED=.true.
          goto 002

        endif

      enddo

    enddo

    002 continue

  enddo

enddo

enddo

endif

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
endif

#endif

END SUBROUTINE
