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

SUBROUTINE MPIRMSD

!
! Get back MPI data for mean square displacement
!
USE PARAMETERS

do i=1, NS
  do j=1, NSP

    DC=0.0d0
    call MPI_REDUCE(D2i(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    D2i(j,i)=DC/NBSPBS(j)

    DC=0.0d0
    call MPI_REDUCE(D2iNAC(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    D2iNAC(j,i)=DC/NBSPBS(j)

    do k=1, 6

      DC=0.0d0
      call MPI_REDUCE(D2dir(j,k,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
      D2dir(j,k,i)=DC/NBSPBS(j)

      DC=0.0d0
      call MPI_REDUCE(D2dirNAC(j,k,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
      D2dirNAC(j,k,i)=DC/NBSPBS(j)

    enddo
  enddo

  do j=1, 3

    if (allocated(MDRIFT)) then
      DC=0.0d0
      call MPI_REDUCE(MDRIFT(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
      MDRIFT(j,i)=DC
    endif

    DC=0.0d0
    call MPI_REDUCE(DRIFT(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    DRIFT(j,i)=DC
    DC=0.0d0
    COR(j,i)=COR(j,i)*nelem_p/NA
    call MPI_REDUCE(COR(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
    COR(j,i)=DC
    
  enddo
enddo

do i=1, NSP

  DC=0.0d0
  call MPI_REDUCE(Dcte(i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
!  Dcte(i)=DC/dble(n_p)

enddo

if (MSDEA) then

  allocate(MPI_D2ij(NS,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_D2ij"
    STOP
  endif
  allocate(MPI_D2ijNAC(NS,NSP,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MPI_D2ijNAC"
    STOP
  endif

  MPI_D2ij(:,:,:)=0.0d0
  MPI_D2ijNAC(:,:,:)=0.0d0

  NTP=nbre_tranche_p(t_p)
  call MPI_GATHERV(D2ij,NTP,MPI_REAL8,MPI_D2ij,nbre_tranche_p,displs_p,MPI_REAL8,0,mpi_comm_world,info_p)
  call MPI_GATHERV(D2ijNAC,NTP,MPI_REAL8,MPI_D2ijNAC,nbre_tranche_p,displs_p,MPI_REAL8,0,mpi_comm_world,info_p)

  deallocate(D2ij)
  deallocate(D2ijNAC)

endif

if (t_p .eq. 0) then

  if (MSDEA) then

    allocate(D2ij(NS,NSP,nelem_p), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "D2ij"
      STOP
    endif
    allocate(D2ijNAC(NS,NSP,nelem_p), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "D2ijNAC"
      STOP
    endif

    do i=1, NS
    do j=1, NSP
    do k=1, nelem_p
      D2ij(i,j,k)=MPI_D2ij(i,j,k)
      D2ijNAC(i,j,k)=MPI_D2ijNAC(i,j,k)
    enddo
    enddo
    enddo

    deallocate(MPI_D2ij)
    deallocate(MPI_D2ijNAC)

  endif

else

  deallocate(Dcte)
  deallocate(D2i)
  deallocate(D2iNAC)
  deallocate(D2dir)
  deallocate(D2dirNAC)
  deallocate(COR)

endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRMSD allocation of ",a15)

END SUBROUTINE

#endif
