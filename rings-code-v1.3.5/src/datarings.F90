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

SUBROUTINE DATARINGS(VALR, IDVR)

!
! Advanced utilization of the results obtained using the ring statistics
! General subroutine used by each ring analysis
!

USE PARAMETERS

INTEGER, INTENT(IN) :: VALR
INTEGER :: TMPSUB

CHARACTER (LEN=3), INTENT(IN) :: IDVR

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
NSUB = NSUB+1
NTSUB = NTSUB+1
TMPSUB = NSUB
call CHARINT(Nom, VALR)
NAME_SUB(NSUB) = "  Datarings "//Nom(2:LEN_TRIM(Nom))//" "//IDVR
TIME_PANEL(NSUB) = COUNTER

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!! First part of data concerning atoms in rings Rij/Dij/Anlges/Diedrals/Coord !!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (RING_P1) then
! Evalutation of the data

call RINGS_PROP(VALR, IDVR)

#ifdef MPI

!      MPIPRINGS launch // calls to get back ring's properties results
  call MPIPRINGS(IDVR)

  if(t_p .eq. 0) then

  NS=nelem_p
!       Outputting
  call WRITE_RINGS_COMPO(IDVR, VALR)
  call WRITE_RINGS_PROP(IDVR, VALR)
  NS=cf_p(t_p)-cd_p(t_p)+1

  endif

#else

!       Outputting
  call WRITE_RINGS_COMPO(IDVR, VALR)
  call WRITE_RINGS_PROP(IDVR, VALR)

#endif

endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!! Second part of data concerning atoms in rings Baryc/g(r)/S(q) !!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (RING_P2) then

! Evalutation of the data
  call RINGS_PROP2(VALR, IDVR)

#ifdef MPI

! To get back data from "ring's barcyenter" calculations
  call MPIPRINGS2(IDVR)
  if(t_p .eq. 0) then
    NS=nelem_p
!         Outputting
    call WRITE_GRRINGS(VALR, IDVR, MBARY)
    call WRITE_SQR(VALR, IDVR, MBARY)
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif

#else

!       Outputting
  call WRITE_GRRINGS(VALR, IDVR, MBARY)
  call WRITE_SQR(VALR, IDVR, MBARY)

#endif

  if (.not.RING_P3 .and. .not.RING_P4 .and. .not.RING_P5) then
    deallocate(Q_POINT)
  endif

endif


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!! Third part of data concerning S(q) of atoms at the origin of rings !!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (RING_P3) then

  call RINGS_PROP3(VALR, IDVR)

#ifdef MPI

! To get back data from "particles in rings" calculations
  call MPIPRINGS3(IDVR)
  if(t_p .eq. 0) then
    NS=nelem_p
!         Outputting
    call WR_SQNG(VALR, IDVR, 'inodes')
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif

#else

!       Outputting
  call WR_SQNG(VALR, IDVR, 'inodes')

#endif

  if (.not.RING_P4 .and. .not.RING_P5) then
    deallocate(Q_POINT)
  endif

endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!! Fourht part of data concerning S(q) of atoms in rings !!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (RING_P4) then

  call RINGS_PROP4(VALR, IDVR)

#ifdef MPI

! To get back data from "particles in rings" calculations
  call MPIPRINGS3(IDVR)
  if(t_p .eq. 0) then
    NS=nelem_p
!         Outputting
    call WR_SQNG(VALR, IDVR, 'atoms')
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif

#else

!       Outputting
  call WR_SQNG(VALR, IDVR, 'atoms')

#endif

  if (.not.RING_P5) then
    deallocate(Q_POINT)
  endif

endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!! Fifth part of data concerning S(q) of isolated rings !!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (RING_P5) then

! Evalutation of the data
  call RINGS_PROP5(VALR, IDVR)

#ifdef MPI

! To get back data from "single rings" calculations
  call MPIPRINGS3(IDVR)
  if(t_p .eq. 0) then
    NS=nelem_p
!         Outputting
    call WR_SQNG(VALR, IDVR, 'rings')
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif

#else

!       Outputting
  call WR_SQNG(VALR, IDVR, 'rings')

#endif

  deallocate(Q_POINT)

endif

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(TMPSUB) = COUNTER - TIME_PANEL(TMPSUB)
#ifdef MPI
NOA=0
call MPI_REDUCE(TIME_PANEL(TMPSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(TMPSUB)=NOA
  do i=0, NSUB-TMPSUB-1
    TIME_PANEL(TMPSUB)=TIME_PANEL(TMPSUB)-TIME_PANEL(NSUB-i)
  enddo
endif
#else
do i=0, NSUB-TMPSUB-1
  TIME_PANEL(TMPSUB)=TIME_PANEL(TMPSUB)-TIME_PANEL(NSUB-i)
enddo
#endif

END SUBROUTINE
