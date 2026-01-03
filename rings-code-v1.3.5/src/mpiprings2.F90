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

#ifdef MPI

SUBROUTINE MPIPRINGS2(CRNG)

!
! Get back MPI data for ring statistics advanced properties
!

USE PARAMETERS

INTEGER, DIMENSION(:), ALLOCATABLE :: DRD

CHARACTER(LEN=3), INTENT(IN) :: CRNG


allocate(DRD(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DRD"
  STOP
endif

if (CRNG .eq. 'red') then
  do i=3, TAILLD
  if (DRED(i) .eq. 0) then
    DRD(i)=1
  else
    DRD(i)=DRED(i)
  endif
  enddo
elseif (CRNG .eq. 'irr') then
  do i=3, TAILLD
  if (DIRR(i) .eq. 0) then
    DRD(i)=1
  else
    DRD(i)=DIRR(i)
  endif
  enddo
endif

do i=3, TAILLD

  DC=0.0d0
  call MPI_BARRIER (mpi_comm_world, info_p)
  call MPI_REDUCE(MBARY(i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  MBARY(i)=DC/dble(DRD(i))

  do j=1, NUMBER_OF_Q_POINTS

    DC=0.0d0
    call MPI_BARRIER (mpi_comm_world, info_p)
    call MPI_REDUCE(RS(i,j),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    RS(i,j)=DC/dble(DRD(i))

  enddo

  do j=1, NDV+1

    DC=0.0d0
    call MPI_BARRIER (mpi_comm_world, info_p)
    call MPI_REDUCE(GREVAC(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    GREVAC(j,i)=DC/dble(DRD(i))

    DC=0.0d0
    call MPI_BARRIER (mpi_comm_world, info_p)
    call MPI_REDUCE(DNEVAC(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    DNEVAC(j,i)=DC/dble(DRD(i))

  enddo

enddo


do i=1, NUMBER_OF_Q_POINTS

  DC=0.0d0
  call MPI_BARRIER (mpi_comm_world, info_p)
  call MPI_REDUCE(STOTR(i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  STOTR(i)=DC/dble(nelem_p)

enddo


if (t_p .ne. 0) then

  deallocate(MBARY)
  deallocate(GREVAC)
  deallocate(DNEVAC)
  deallocate(RS)
  deallocate(STOTR)

endif

deallocate(DRD)

001 FORMAT (/," Allocation Problem -> No space left ?! :: MPIPRINGS2 allocation of ",a15)

END SUBROUTINE

SUBROUTINE MPIPRINGS3(CRNG)

USE PARAMETERS

INTEGER, DIMENSION(:), ALLOCATABLE :: DRD

CHARACTER(LEN=3), INTENT(IN) :: CRNG

allocate(DRD(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DRD"
  STOP
endif

if (CRNG .eq. 'red') then
  do i=3, TAILLD
  if (DRED(i) .eq. 0) then
    DRD(i)=1
  else
    DRD(i)=DRED(i)
  endif
  enddo
elseif (CRNG .eq. 'irr') then
  do i=3, TAILLD
  if (DIRR(i) .eq. 0) then
    DRD(i)=1
  else
    DRD(i)=DIRR(i)
  endif
  enddo
endif


do i=3, TAILLD
do j=1, NUMBER_OF_Q_POINTS

DC=0.0d0
call MPI_BARRIER (mpi_comm_world, info_p)
call MPI_REDUCE(FULLSQ(i,j),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
FULLSQ(i,j)=DC/dble(DRD(i))

do k=1, NSP
do l=1, NSP

DC=0.0d0
call MPI_BARRIER (mpi_comm_world, info_p)
call MPI_REDUCE(FULLSQP(i,j,k,l),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
FULLSQP(i,j,k,l)=DC/dble(DRD(i))

DC=0.0d0
call MPI_BARRIER (mpi_comm_world, info_p)
call MPI_REDUCE(FULLFZQ(i,j,k,l),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
FULLFZQ(i,j,k,l)=DC/dble(DRD(i))

enddo
enddo

do k=1, 3

DC=0.0d0
call MPI_BARRIER (mpi_comm_world, info_p)
call MPI_REDUCE(FULLBTQ(i,j,k),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
FULLBTQ(i,j,k)=DC/dble(DRD(i))

enddo
enddo
enddo

if (t_p .ne. 0) then

deallocate(FULLSQ)
deallocate(FULLSQP)
deallocate(FULLFZQ)
deallocate(FULLBTQ)

endif

deallocate(DRD)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIPRINGS3 allocation of ",a15)

END SUBROUTINE

#endif
