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

SUBROUTINE ALLOCBONDS

!
! Memory allocation for bond properties
!

USE PARAMETERS
USE EXTRA

! For neighbors and environments 

allocate(LA_COUNT(NA,NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LA_COUNT"
  STOP
endif
allocate(VOISK(NA,NSP,MAXN), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "VOISK"
  STOP
endif

allocate(SA_COUNT(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SA_COUNT"
  STOP
endif
allocate(MA_COUNT(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MA_COUNT"
  STOP
endif

SA_COUNT(:)=0
MA_COUNT(:,:)=0
LA_COUNT(:,:,:)=0
VOISK(:,:,:)=0

if (DXOUT) then
  allocate(MAT_COUNT(NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MAT_COUNT"
    STOP
  endif
  MAT_COUNT(:,:,:)=0
endif

if (DXTETRA) then
  allocate(TETRA(NA*4,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "TETRA"
    STOP
  endif
  allocate(NTETRA(NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "NTETRA"
    STOP
  endif
  NTETRA(:)=0
  TETRA(:,:)=0
endif

! Edge and Corner sharing !

allocate(EDGETA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "EDGETA"
  STOP
endif
EDGETA(:,:)=0
allocate(CORTA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CORTA"
  STOP
endif
CORTA(:,:)=0
allocate(DEFTA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DEFTA"
  STOP
endif
DEFTA(:,:)=0
allocate(TDA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "TDA"
  STOP
endif
TDA(:,:)=0

#ifdef MPI
if (nelem_p .gt. 1 .and. NS .ge. 1) then
#else
if (NS .gt. 1) then
#endif

  allocate(CORNERA(NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "CORNERA"
    STOP
  endif
  CORNERA(:,:,:)=0

  allocate(EDGEA(NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "EDGEA"
    STOP
  endif
  EDGEA(:,:,:)=0

  allocate(DEFA(NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "DEFA"
    STOP
  endif
  DEFA(:,:,:)=0

  allocate(TDSA(NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "TDSA"
    STOP
  endif
  TDSA(:,:,:)=0

endif

if (t_p .eq. 0) write (6, '(/,13x," => Allocation of memory complete <= ")')

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ALLOCBONDS allocation of ",a15)

END SUBROUTINE
