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

SUBROUTINE MPIRGR

!
! Get back MPI data for radial distrbution functions
!

USE PARAMETERS

allocate(MPI_Gij(NUMBER_OF_DELTA_R+1,NSP,NSP,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_Gij"
  STOP
endif
allocate(MPI_Dn(NUMBER_OF_DELTA_R+1,NSP,NSP,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_Dn"
  STOP
endif
allocate(MPI_TOT_Gr(NUMBER_OF_DELTA_R+1,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_TOT_Gr"
  STOP
endif

MPI_Gij(:,:,:,:)=0.0d0
MPI_Dn(:,:,:,:)=0.0d0
MPI_TOT_Gr(:,:)=0.0d0

NTP=nbre_tranche_p2(t_p)

call MPI_GATHERV(Gij,NTP,MPI_REAL8,MPI_Gij,nbre_tranche_p2,displs_p2,MPI_REAL8,0,mpi_comm_world,info_p)
call MPI_GATHERV(Dn,NTP,MPI_REAL8,MPI_Dn,nbre_tranche_p2,displs_p2,MPI_REAL8,0,mpi_comm_world,info_p)
deallocate(Gij)
deallocate(Dn)

NTP=nbre_tranche_p3(t_p)

call MPI_GATHERV(TOT_Gr,NTP,MPI_REAL8,MPI_TOT_Gr,nbre_tranche_p3,displs_p3,MPI_REAL8,0,mpi_comm_world,info_p)
deallocate(TOT_Gr)

if (t_p .eq. 0) then

  NS=nelem_p

  allocate(Gij(NUMBER_OF_DELTA_R+1,NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Gij"
    STOP
  endif
  allocate(Dn(NUMBER_OF_DELTA_R+1,NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Dn"
    STOP
  endif
  allocate(TOT_Gr(NUMBER_OF_DELTA_R+1,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "TOT_Gr"
    STOP
  endif

  do i=1, NS
  do j=1, NUMBER_OF_DELTA_R+1
    do k=1, NSP
    do l=1, NSP
      Gij(j,l,k,i)=MPI_Gij(j,l,k,i)
      Dn(j,l,k,i)=MPI_Dn(j,l,k,i)
    enddo
    enddo
  TOT_Gr(j,i)=MPI_TOT_Gr(j,i)
  enddo
  enddo

endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRGR allocation of ",a15)

END SUBROUTINE

#endif
