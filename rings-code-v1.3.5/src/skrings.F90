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

SUBROUTINE SQKBRNGS(RNG, STRG, BARYCOORD, NUMBARYC)

! For rings barycenters
! Total structure factor
! Partials structure factors

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: RNG
INTEGER, INTENT(IN), DIMENSION(NS,TAILLD) :: NUMBARYC

CHARACTER(LEN=3), INTENT(IN) :: STRG

DOUBLE PRECISION :: SCATB
DOUBLE PRECISION :: facttot

DOUBLE PRECISION, INTENT(IN), DIMENSION(NS,NUMA,3,TAILLD) :: BARYCOORD


call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
Nom=''
call CHARINT(Nom, RNG)
NSUB = NSUB+1
NTSUB = NTSUB+1
NAME_SUB(NSUB) = "      Ring's barycenters s(q) "//Nom(2:LEN_TRIM(Nom))
TIME_PANEL(NSUB) = COUNTER

call COMP_Q_VAL_FULL
! The tables "qvect" and "degeneracy" 
! obtained by the COMP_Q_VAL_FULL subroutine are not 
! deallocated at the end of the SKRINGS subroutine
! to be used in the optional-following SKR subroutine 

! Part 1 : Ring's barycenters S(k)
if (allocated(RS)) deallocate(RS)
allocate(RS(TAILLD,NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, STRG, "RS"
  STOP
endif
RS(:,:)=0.0d0

call FOURIER_TRANS2

if (allocated(STOTR)) deallocate(STOTR)
allocate(STOTR(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, STRG, "RSTOTR"
  STOP
endif
STOTR(:)=0.0d0

SCATB = 0.0d0
do i=1, NSP
SCATB = SCATB + NSCATTL(i)/dble(NSP)
enddo
SCATB=SCATB**2

! Compute part of the normalisation factor
! MBARY represents the average number of rings
! barycenters per step. 

facttot=0.0d0
do l=3, TAILLD
  facttot = facttot + MBARY(l)*SCATB
enddo
facttot=facttot*NS

do i=1,  NUMBER_OF_Q_POINTS

  do l=3, TAILLD

    STOTR(i)=STOTR(i)+RS(l,i)*SCATB

  enddo
  STOTR(i) = STOTR(i)/(facttot*degeneracy(i))

  do l=3, TAILLD

    RS(l,i)=RS(l,i)/(degeneracy(i)*MBARY(l)*NS)

  enddo

enddo

! To smooth total S(k)
call SMOOTH(STOTR, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)

! To smooth partials Sij(k)
if (allocated(Ss)) deallocate(Ss)
allocate(Ss(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, STRG, "Ss 2"
  STOP
endif

do i=3, TAILLD
do k=1, NUMBER_OF_Q_POINTS
  Ss(k)=RS(i,k)
enddo
call SMOOTH(Ss, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)


do k=1, NUMBER_OF_Q_POINTS
  RS(i,k)=Ss(k)
enddo
enddo

deallocate(Ss)

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SQKBRNGS ",1x,i1,1x,a3," allocation of ",a10)

CONTAINS

!************************************************************
!
! this subroutine computes the sine and cosine sums from the
! configuration for all q-vectors needed
!
SUBROUTINE FOURIER_TRANS2

  USE PARAMETERS

  IMPLICIT NONE

  DOUBLE PRECISION :: qx, qy, qz, qtr, sini, cosi
  DOUBLE PRECISION, DIMENSION (:), ALLOCATABLE :: cij, sik

  allocate(cij(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RNG, STRG, "cij F2" 
    STOP
  endif
  allocate(sik(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RNG, STRG, "sik F2"
    STOP
  endif

!
! now compute the various fourier transforms
!

  do m=1, NS

  do k=3, TAILLD

    if (NUMBARYC(m,k) .ne. 0) then

      do j=1, NUMBER_OF_QVECT

        l=AnINT((modq(j)-qvmin)/DELTA_Q)+1

        if (l .le. NUMBER_OF_Q_POINTS) then

          cij(k)=0.d0
          sik(k)=0.d0
          qx=qvectx(j)
          qy=qvecty(j)
          qz=qvectz(j)

          do i=1, NUMBARYC(m,k)

            qtr=qx*BARYCOORD(m,i,1,k)+qy*BARYCOORD(m,i,2,k)+qz*BARYCOORD(m,i,3,k)
            sini=sin(qtr)
            cosi=cos(qtr)
            sik(k)=sik(k)+sini
            cij(k)=cij(k)+cosi

          enddo

          RS(k,l)=RS(k,l) + cij(k)**2 + sik(k)**2

        endif

      enddo

    endif

  enddo

  enddo

  deallocate(cij)
  deallocate(sik)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FOURIER_TRANS2 ",1x,i1,1x,a3," allocation of ",a10)

END SUBROUTINE

END SUBROUTINE SQKBRNGS
