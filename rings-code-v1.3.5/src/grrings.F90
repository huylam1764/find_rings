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

SUBROUTINE GR_RINGS(RNG, BARYCOORD, NUMBARYC)

!
! Compute the radial distribution function of the barycenters of the rings
! Evaluation for each size of ring.
!

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG
INTEGER, INTENT(INOUT), DIMENSION(NS,TAILLD) :: NUMBARYC

DOUBLE PRECISION :: DELR
DOUBLE PRECISION, INTENT(INOUT), DIMENSION(NS,NUMA,3,TAILLD) :: BARYCOORD

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  Nom=''
  call CHARINT(Nom, RNG)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  NAME_SUB(NSUB) = "      Ring's barycenters g(r) "//Nom(2:LEN_TRIM(Nom))
  TIME_PANEL(NSUB) = COUNTER

DELR=BOX/NDV

allocate(GREVAC(NDV+1,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "GREVAC"
  STOP
endif
allocate(DNEVAC(NDV+1,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DNEVAC"
  STOP
endif

GREVAC(:,:)=0.0d0
DNEVAC(:,:)=0.0d0

allocate(DVAC(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DVAC"
  STOP
endif

DELTV=dble(BOX)/NDV

! DVAC = Rings volumic density !?

do m=1, NS

do h=3, TAILLD

  DVAC(h)=NUMBARYC(m,h)/VOLUME
  do i=1, NUMBARYC(m,h)-1

    do j=i+1, NUMBARYC(m,h)

      do l=1, 3

        Rij(l)=BARYCOORD(m,i,l,h)-BARYCOORD(m,j,l,h)

      enddo

      call CALCRIJ (0,0,0,h)

      if (Dij <= BOX) then

        SHELL_VOLUME = 4.0d0*PI*(Dij**2*DELTV + Dij*DELTV**2 + DELTV**3)
        NORM_FACT = 1.0d0/(SHELL_VOLUME*dble(NUMBARYC(m,h)-1))
        GR_INDEX=int(Dij/DELTV)+1
        DNEVAC(GR_INDEX,h)=DNEVAC(GR_INDEX,h)+1.0d0
        GREVAC(GR_INDEX,h)=GREVAC(GR_INDEX,h)+NORM_FACT/DVAC(h)

      endif

    enddo

  enddo

enddo

enddo

allocate(NUMBYC(NS))
if (ERR .ne. 0) then
   write (6, 001) t_p, "NUMBYC"
  STOP
endif
allocate(MBARY(TAILLD))
if (ERR .ne. 0) then
   write (6, 001) t_p, "MBARY"
  STOP
endif

do l=3, TAILLD

  do k=1, NS
    NUMBYC(k)=dble(NUMBARYC(k,l))
  enddo
  call MOYENNE(NUMBYC, NS, MBARY(l))
!  write (6,*) "Moyenne T= ",l," moy= ", MBARY(l)

enddo

deallocate(NUMBYC)
deallocate(DVAC)

do k=1, NDV+1

  do l=3, TAILLD

    GREVAC(k,l) = 2.0d0*GREVAC(k,l)/dble(NS)
    DNEVAC(k,l) = 2.0*DNEVAC(k,l)/(MBARY(l)-1)/dble(NS)

  enddo

enddo

do l=3, TAILLD
do i=2, NDV+1

  DNEVAC(i,l)=DNEVAC(i-1,l)+DNEVAC(i,l)

enddo
enddo

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," GR_RINGS allocation of ",a15)

END SUBROUTINE
