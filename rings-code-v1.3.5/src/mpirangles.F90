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

SUBROUTINE MPIRANGLES

!
! Get back MPI data for angle distributions
!

USE PARAMETERS

allocate(MPI_ANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "MPI_ANGLEA"
  STOP
endif

do l=1, NUMBER_OF_DELTA_ANG
do i=1, NSP
do j=1, NSP
do k=1, NSP
  MPI_ANGLEA(k,j,i,l)=0
  call MPI_REDUCE(ANGLEA(k,j,i,l),MPI_ANGLEA(k,j,i,l),1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
enddo
enddo
enddo
enddo

deallocate(ANGLEA)

if (EVOLOUT .and. nelem_p.gt.1) then
  allocate(MPI_SANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MPI_SANGLEA"
    STOP
  endif
  MPI_SANGLEA(:,:,:,:,:)=0
  NTP=nbre_tranche_p5(t_p)
  call MPI_GATHERV(SANGLEA,NTP,MPI_INTEGER,MPI_SANGLEA,nbre_tranche_p5,displs_p5,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(SANGLEA)
  allocate (MPI_SSUM_ANGA(NSP,NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MPI_SSUM_ANGA"
    STOP
  endif
  MPI_SSUM_ANGA(:,:,:,:)=0
  NTP=nbre_tranche_p6(t_p)
  call MPI_GATHERV(SSUM_ANGA,NTP,MPI_INTEGER,MPI_SSUM_ANGA,nbre_tranche_p6,displs_p6,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(SSUM_ANGA)
endif

if (t_p .eq. 0) then

  NS=nelem_p

  allocate(ANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "ANGLEA"
    STOP
  endif
  do j=1, NUMBER_OF_DELTA_ANG
  do k=1, NSP
  do l=1, NSP
  do m=1, NSP
    ANGLEA(m,l,k,j)=MPI_ANGLEA(m,l,k,j)
  enddo
  enddo
  enddo
  enddo
  deallocate(MPI_ANGLEA)

  if (EVOLOUT .and. nelem_p.gt.1) then
    allocate(SANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "SANGLEA"
      STOP
    endif
    do i=1, NS
    do j=1, NUMBER_OF_DELTA_ANG
    do k=1, NSP
    do l=1, NSP
    do m=1, NSP
      SANGLEA(m,l,k,j,i)=MPI_SANGLEA(m,l,k,j,i)
    enddo
    enddo
    enddo
    enddo
    enddo
    deallocate(MPI_SANGLEA)
    allocate (SSUM_ANGA(NSP,NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "SSUM_ANGA"
      STOP
    endif
    do i=1, NS
    do j=1, NSP
    do k=1, NSP
    do l=1, NSP
      SSUM_ANGA(l,k,j,i)=MPI_SSUM_ANGA(l,k,j,i)
    enddo
    enddo
    enddo
    enddo
    deallocate(MPI_SSUM_ANGA)
  endif
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRANGLES allocation of ",a15)

END SUBROUTINE MPIRANGLES

SUBROUTINE MPIRDIHEDRALS

!
! Get back MPI data for angle distributions
!

USE PARAMETERS

do j_p=0,n_p-1
! Angles properties
  nbre_tranche_p5(j_p)=NUMBER_OF_DELTA_ANG*NSP*NSP*NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
  displs_p5(j_p)=NUMBER_OF_DELTA_ANG*NSP*NSP*NSP*NSP*(cd_p(j_p)-1)
  nbre_tranche_p6(j_p)=NSP*NSP*NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
  displs_p6(j_p)=NSP*NSP*NSP*NSP*(cd_p(j_p)-1)
enddo

allocate(MPI_ANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "MPI_ANGLED"
  STOP
endif

MPI_ANGLED(:,:,:,:,:) = 0
do o=1, NUMBER_OF_DELTA_ANG
do i=1, NSP
do j=1, NSP
do k=1, NSP
do l=1, NSP
  call MPI_REDUCE(ANGLED(k,j,i,l,o),MPI_ANGLED(k,j,i,l,o),1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
enddo
enddo
enddo
enddo
enddo
deallocate(ANGLED)

if (EVOLOUT .and. nelem_p.gt.1) then
  allocate(MPI_SANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MPI_SANGLED"
    STOP
  endif
  MPI_SANGLED(:,:,:,:,:,:)=0
  NTP=nbre_tranche_p5(t_p)
  call MPI_GATHERV(SANGLED,NTP,MPI_INTEGER,MPI_SANGLED,nbre_tranche_p5,displs_p5,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(SANGLED)
  allocate (MPI_SSUM_ANGD(NSP,NSP,NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MPI_SSUM_ANGD"
    STOP
  endif
  MPI_SSUM_ANGD(:,:,:,:,:)=0
  NTP=nbre_tranche_p6(t_p)
  call MPI_GATHERV(SSUM_ANGD,NTP,MPI_INTEGER,MPI_SSUM_ANGD,nbre_tranche_p6,displs_p6,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(SSUM_ANGD)
endif

if (t_p .eq. 0) then

  NS=nelem_p

  allocate(ANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "ANGLED"
    STOP
  endif
  do j=1, NUMBER_OF_DELTA_ANG
  do k=1, NSP
  do l=1, NSP
  do m=1, NSP
  do n=1, NSP
    ANGLED(n,m,l,k,j)=MPI_ANGLED(n,m,l,k,j)
  enddo
  enddo
  enddo
  enddo
  enddo
  deallocate(MPI_ANGLED)

  if (EVOLOUT .and. nelem_p.gt.1) then
    allocate(SANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "SANGLED"
      STOP
    endif
    do i=1, NS
    do j=1, NUMBER_OF_DELTA_ANG
    do k=1, NSP
    do l=1, NSP
    do m=1, NSP
    do n=1, NSP
      SANGLED(n,m,l,k,j,i)=MPI_SANGLED(n,m,l,k,j,i)
    enddo
    enddo
    enddo
    enddo
    enddo
    enddo
    deallocate(MPI_SANGLED)
    allocate (SSUM_ANGD(NSP,NSP,NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "SSUM_ANGD"
      STOP
    endif
    do i=1, NS
    do j=1, NSP
    do k=1, NSP
    do l=1, NSP
    do m=1, NSP
      SSUM_ANGD(m,l,k,j,i)=MPI_SSUM_ANGD(m,l,k,j,i)
    enddo
    enddo
    enddo
    enddo
    enddo
    deallocate(MPI_SSUM_ANGD)
  endif
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRDIHEDRALS allocation of ",a15)

END SUBROUTINE MPIRDIHEDRALS

#endif
