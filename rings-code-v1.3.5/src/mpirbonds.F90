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

SUBROUTINE MPIRBONDS

!
! Get back MPI data for bond properties
!

USE PARAMETERS
USE EXTRA

allocate(MPI_LA_COUNT(NA,NSP,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_LA_COUNT"
  STOP
endif
MPI_LA_COUNT(:,:,:)=0
NTP=nbre_tranche_p7(t_p)
call MPI_GATHERV(LA_COUNT,NTP,MPI_INTEGER,MPI_LA_COUNT,nbre_tranche_p7,displs_p7,MPI_INTEGER,0,mpi_comm_world,info_p)
! The LA_COUNT table is not deallocated because it will be used 
! in the case of the calculation of detailed ring properties
if (t_p .eq. 0) deallocate(LA_COUNT)

allocate(MPI_SA_COUNT(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_SA_COUNT"
  STOP
endif
MPI_SA_COUNT(:)=0
call MPI_REDUCE(SA_COUNT,MPI_SA_COUNT,NSP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if(t_p .eq. 0) deallocate(SA_COUNT)

NTP=NSP*NSP

allocate(MPI_MA_COUNT(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_MA_COUNT"
  STOP
endif
MPI_MA_COUNT(:,:)=0
call MPI_REDUCE(MA_COUNT,MPI_MA_COUNT,NTP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
deallocate(MA_COUNT)

allocate(MPI_CORTA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_CORTA"
  STOP
endif
MPI_CORTA(:,:)=0
call MPI_REDUCE(CORTA,MPI_CORTA,NTP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
deallocate(CORTA)

allocate(MPI_EDGETA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_EDGETA"
  STOP
endif
MPI_EDGETA(:,:)=0
call MPI_REDUCE(EDGETA,MPI_EDGETA,NTP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
deallocate(EDGETA)

allocate(MPI_DEFTA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_DEFTA"
  STOP
endif
MPI_DEFTA(:,:)=0
call MPI_REDUCE(DEFTA,MPI_DEFTA,NTP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
deallocate(DEFTA)

allocate(MPI_TDA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_TDA"
  STOP
endif
MPI_TDA(:,:)=0
call MPI_REDUCE(TDA,MPI_TDA,NTP,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
deallocate(TDA)

if (DXOUT) then

  allocate(MPI_MAT_COUNT(NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_MAT_COUNT"
    STOP
  endif
  MPI_MAT_COUNT(:,:,:)=0
  NTP=nbre_tranche_p4(t_p)
  call MPI_GATHERV(MAT_COUNT,NTP,MPI_INTEGER,MPI_MAT_COUNT,nbre_tranche_p4,displs_p4,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(MAT_COUNT)

endif

if (DXTETRA) then

  allocate(MPI_NTETRA(nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_NTETRA"
    STOP
  endif
  do k=1, nelem_p
  MPI_NTETRA(k)=0
  enddo
  NTP=nbre_tranche_p9(t_p)
  call MPI_GATHERV(NTETRA,NTP,MPI_INTEGER,MPI_NTETRA,nbre_tranche_p9,displs_p9,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(NTETRA)

  allocate(MPI_TETRA(4*NA,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_TETRA"
    STOP
  endif
  MPI_TETRA(:,:)=0
  NTP=nbre_tranche_p15(t_p)
  call MPI_GATHERV(TETRA,NTP,MPI_INTEGER,MPI_TETRA,nbre_tranche_p15,displs_p15,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(TETRA)

endif

if (nelem_p .gt. 1 .and. NS .ge. 1) then

  NTP=nbre_tranche_p4(t_p)
  allocate(MPI_CORNERA(NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_CORNERA"
    STOP
  endif
  MPI_CORNERA(:,:,:)=0
  call MPI_GATHERV(CORNERA,NTP,MPI_INTEGER,MPI_CORNERA,nbre_tranche_p4,displs_p4,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(CORNERA)

  allocate(MPI_EDGEA(NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_EDGEA"
    STOP
  endif
  MPI_EDGEA(:,:,:)=0
  call MPI_GATHERV(EDGEA,NTP,MPI_INTEGER,MPI_EDGEA, nbre_tranche_p4, displs_p4,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(EDGEA)

  allocate(MPI_DEFA(NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p,  "MPI_DEFA"
    STOP
  endif
  MPI_DEFA(:,:,:)=0
  call MPI_GATHERV(DEFA,NTP,MPI_INTEGER,MPI_DEFA, nbre_tranche_p4, displs_p4,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(DEFA)

  allocate(MPI_TDSA(NSP,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_TDSA"
    STOP
  endif
  MPI_TDSA(:,:,:)=0
  call MPI_GATHERV(TDSA,NTP,MPI_INTEGER,MPI_TDSA, nbre_tranche_p4, displs_p4,MPI_INTEGER,0,mpi_comm_world,info_p)
  deallocate(TDSA)

endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (t_p .eq. 0) then
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  NS=nelem_p

  allocate(LA_COUNT(NA,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "LA_COUNT MPIRB"
    STOP
  endif
  do i=1, NA
  do j=1, NSP
  do k=1, NS
  LA_COUNT(i,j,k)=MPI_LA_COUNT(i,j,k)
  enddo
  enddo
  enddo
  if(.not.CALC_RPROP .and. .not.(FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN)) deallocate (MPI_LA_COUNT)

  allocate(SA_COUNT(NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "SA_COUNT MPIRB"
    STOP
  endif
  do i=1,NSP
  SA_COUNT(i)=MPI_SA_COUNT(i)
  enddo
  deallocate(MPI_SA_COUNT)

  allocate(MA_COUNT(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MA_COUNT MPIRB"
    STOP
  endif
  do i=1,NSP
  do j=1,NSP
  MA_COUNT(j,i)=MPI_MA_COUNT(j,i)
  enddo
  enddo
  deallocate(MPI_MA_COUNT)

  allocate(CORTA(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "CORTA MPIRB"
    STOP
  endif
  do i=1,NSP
  do j=1,NSP
  CORTA(j,i)=MPI_CORTA(j,i)
  enddo
  enddo
  deallocate(MPI_CORTA)

  allocate(EDGETA(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "EDGETA MPIRB"
    STOP
  endif
  do i=1,NSP
  do j=1,NSP
  EDGETA(j,i)=MPI_EDGETA(j,i)
  enddo
  enddo
  deallocate(MPI_EDGETA)

  allocate(DEFTA(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "DEFTA MPIRB"
    STOP
  endif
  do i=1,NSP
  do j=1,NSP
  DEFTA(j,i)=MPI_DEFTA(j,i)
  enddo
  enddo
  deallocate(MPI_DEFTA)

  allocate(TDA(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "TDA MPIRB"
    STOP
  endif
  do i=1,NSP
  do j=1,NSP
  TDA(j,i)=MPI_TDA(j,i)
  enddo
  enddo
  deallocate(MPI_TDA)

  if (DXOUT) then

    allocate(MAT_COUNT(NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "MAT_COUNT MPIRB"
      STOP
    endif
    do i=1,NSP
    do j=1,NSP
    do k=1,NS
    MAT_COUNT(i,j,k)=MPI_MAT_COUNT(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_MAT_COUNT)

  endif

  if (DXTETRA) then

    allocate(NTETRA(NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "NTETRA"
      STOP
    endif
    do i=1,NS
      NTETRA(i)=MPI_NTETRA(i)
    enddo
    deallocate(MPI_NTETRA)
    allocate(TETRA(4*NA,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "TETRA"
      STOP
    endif
    do i=1,NS
      do j=1, 4*NA
        TETRA(j,i)=MPI_TETRA(j,i)
      enddo
    enddo
    deallocate(MPI_TETRA)
  endif

  if (NS .gt. 1) then

    allocate(CORNERA(NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "CORNERA MPIRB"
      STOP
    endif
    do i=1,NSP
    do j=1,NSP
    do k=1, NS
    CORNERA(i,j,k)=MPI_CORNERA(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_CORNERA)

    allocate(EDGEA(NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "EDGEA MPIRB"
      STOP
    endif

    do i=1,NSP
    do j=1,NSP
    do k=1, NS
    EDGEA(i,j,k)=MPI_EDGEA(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_EDGEA)

    allocate(DEFA(NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "DEFA MPIRB"
      STOP
    endif
    do i=1,NSP
    do j=1,NSP
    do k=1, NS
    DEFA(i,j,k)=MPI_DEFA(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_DEFA)

    allocate(TDSA(NSP,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "TDSA MPIRB"
      STOP
    endif
    do i=1,NSP
    do j=1,NSP
    do k=1, NS
    TDSA(i,j,k)=MPI_TDSA(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_TDSA)

  endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
else
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  deallocate(MPI_LA_COUNT)
  if (DXTETRA) then
    deallocate(MPI_NTETRA)
    deallocate(MPI_TETRA)
  endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRBONDS allocation of ",a15)

END SUBROUTINE

#endif
