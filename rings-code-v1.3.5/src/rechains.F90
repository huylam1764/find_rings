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

SUBROUTINE RECHAINS

!
! Get back MPI data for chain statistics
!

USE PARAMETERS

#ifdef MPI

allocate(MPI_NRING(TAILLC,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_NRING"
  STOP
endif

!if (DOAMPAT) then
!  allocate(MPI_AMPAT(NTLT,nelem_p), STAT=ERR)
!  if (ERR .ne. 0) then
!    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_AMPAT"
!    STOP
!  endif
!  MPI_AMPAT(:,:)=0
!endif

MPI_NRING(:,:)=0

NTP=nbre_tranche_p16(t_p)

call MPI_GATHERV(NRING,NTP,MPI_INTEGER,MPI_NRING,nbre_tranche_p16,displs_p16,MPI_INTEGER,0,mpi_comm_world,info_p)

!if (DOAMPAT) then
!  NTP=nbre_tranche_p13(t_p)
!  call MPI_GATHERV(AMPAT,NTP,MPI_INTEGER,MPI_AMPAT,nbre_tranche_p13,displs_p13,MPI_INTEGER,0,mpi_comm_world,info_p)
!endif

do i=1, TAILLC
  DRED(i)=0
enddo

if (t_p .eq. 0) then

 do i=2, TAILLC
 do j_p=0, n_p-1
   allocate (MTABL(cf_p(j_p)-cd_p(j_p)+1), STAT=ERR)
   if (ERR .ne. 0) then
     write (6, 001) t_p, "MTABL"
     STOP
   endif
   do j=cd_p(j_p), cf_p(j_p)
     MTABL(j-cd_p(j_p)+1)=MPI_NRING(i,j)
   enddo
   MOY=0.0d0
   call MOYENNE(MTABL, cf_p(j_p)-cd_p(j_p)+1, MOY)
   if (MOY .ne. 0.0) DRED(i)=DRED(i)+1
   deallocate(MTABL)
 enddo
 enddo

! Output of the full list of chains for 
! MD step indice = wich step (number)
  call WRITE_CHAINS_LIST(1)

  NS=nelem_p

!  if (DOAMPAT) then
!    deallocate(AMPAT)
!    allocate(AMPAT(NTLT,NS), STAT=ERR)
!    if (ERR .ne. 0) then
!      write (6, 001) t_p, NAME_SUB(NSUB), "AMPAT-2"
!      STOP
!    endif
!    do j=1, NTLT
!      do k=1, NS
!        AMPAT(j,k)=MPI_AMPAT(j,k)
!      enddo
!    enddo
!    deallocate(MPI_AMPAT)
!  endif

! Output of chains number or proportion
  call WRITE_CHAINS
  !if (DOAMPAT .and. .not.(RNGOUT .or. DRNGOUT)) deallocate(AMPAT)
  NS=cf_p(t_p)-cd_p(t_p)+1

else

  !if (DOAMPAT) then
  !  deallocate(AMPAT)
  !  deallocate(MPI_AMPAT)
  !endif

endif
 
#else

! Output of the full list of chains for 
! MD step indice = wich step (number)
call WRITE_CHAINS_LIST (1)
call WRITE_CHAINS

!if (DOAMPAT) deallocate(AMPAT)

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," RECHAINS allocation of ",a15)

END SUBROUTINE

