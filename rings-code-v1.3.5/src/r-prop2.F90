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

SUBROUTINE RINGS_PROP2(RPT, TPRNG)

!
! Advanced properties from ring statistics part 2
!

USE PARAMETERS

INTEGER, INTENT(IN) :: RPT

CHARACTER (LEN=3), INTENT(IN) :: TPRNG

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  call CHARINT(Nom, RPT)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  TSUB = NSUB
  NAME_SUB(NSUB) = "    RP2 "//Nom(2:LEN_TRIM(Nom))//" "//TPRNG
  TIME_PANEL(NSUB) = COUNTER

! Find ring's barycenters

call FINDBC(RPT, TPRNG)

! Use to extract extract particle list from ring's list and if needed 
! closer ring's from analysis (in the case of barycenter analysis)

call BARYCR(RPT, TPRNG, BARYFULL, BNUMFULL)

! Compure ring's barycenters radial distribution function ...

call GR_RINGS(RPT, BARYFULL, BNUMFULL)

! ... compure ring's barycenters structure factor ...

call SQKBRNGS(RPT, TPRNG, BARYFULL, BNUMFULL)

deallocate(BARYFULL)
deallocate(IDBAR)
deallocate(BNUMFULL)

if (.not.RING_P3 .and. .not.RING_P4 .and. .not.RING_P5) then
  deallocate(degeneracy)
  deallocate(qvectx)
  deallocate(qvecty)
  deallocate(qvectz)
  deallocate(modq)
endif

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(TSUB) = COUNTER - TIME_PANEL(TSUB)

#ifdef MPI
  NOA=0
  call MPI_REDUCE(TIME_PANEL(TSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) then 
    TIME_PANEL(TSUB)=NOA
    do i=0, 2
      TIME_PANEL(TSUB)=TIME_PANEL(TSUB)-TIME_PANEL(NSUB-i)
    enddo
  endif
#else
  do i=0, 2
    TIME_PANEL(TSUB)=TIME_PANEL(TSUB)-TIME_PANEL(NSUB-i)
  enddo
#endif

END SUBROUTINE


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE FINDBC !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE FINDBC(RNG, IDRG)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDRG

! In the first time compute and store
! the ring's barycenters positions

allocate(BARYFULL(NS,NUMA,3,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "BARYFULL"
  STOP
endif
allocate(BNUMFULL(NS,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "BNUMFULL"
  STOP
endif
allocate(IDBAR(NS,NUMA,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "IDBAR"
  STOP
endif

IDBAR(:,:,:)=0
BARYFULL(:,:,:,:)=0.0d0
BNUMFULL(:,:)=0

do i=1, NS
do l=3, TAILLD

  if (NRING(l,i) .ne. 0) then

    if (IDRG .eq. 'red') then

      do j=1, NRING(l,i)

        BASE=0.0d0
        do m=1, l
          BASE=BASE+MASS(LOT(RINGORD(l,j,m,i)))
        enddo

        do m=1,3
          Ril(m)=FULLPOS(RINGORD(l,j,1,i), m, i)
          Rim(m)=Ril(m)*MASS(LOT(RINGORD(l,j,1,i)))
        enddo

        do n=2, l

          NOA=RINGORD(l,j,n,i)
          call CALCRIJ(0, NOA, 0 ,i)

          do m=1,3
            Ril(m)=Ril(m)+Rij(m)
            Rim(m)=Rim(m)+Ril(m)*MASS(LOT(NOA))
          enddo

        enddo

        BNUMFULL(i,l)=BNUMFULL(i,l)+1
        IDBAR(i,BNUMFULL(i,l),l)=j
        do m=1, 3
          BARYFULL(i,BNUMFULL(i,l),m,l)=Rim(m)/BASE
        enddo

      enddo

    elseif (IDRG .eq. 'irr') then

      do j=1, NIRR(l,i)

        k=LIRR(l,j,i)

        BASE=0.0d0
        do m=1, l
          BASE=BASE+MASS(LOT(RINGORD(l,k,m,i)))
        enddo

        do m=1,3
          Ril(m)=FULLPOS(RINGORD(l,k,1,i), m, i)
          Rim(m)=Ril(m)*MASS(LOT(RINGORD(l,k,1,i)))
        enddo

        do n=2, l

          NOA=RINGORD(l,k,n,i)
          call CALCRIJ(0, NOA, 0 ,i)

          do m=1,3
            Ril(m)=Ril(m)+Rij(m)
            Rim(m)=Rim(m)+Ril(m)*MASS(LOT(NOA))
          enddo

        enddo

        BNUMFULL(i,l)=BNUMFULL(i,l)+1
        IDBAR(i,BNUMFULL(i,l),l)=j
        do m=1, 3
          BARYFULL(i,BNUMFULL(i,l),m,l)=Rim(m)/BASE
        enddo

      enddo

    endif

  endif

enddo
enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FINDBC ",i3," allocation of ",a15)

END SUBROUTINE 

