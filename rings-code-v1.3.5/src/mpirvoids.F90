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

SUBROUTINE MPIRVAC1

!
! Get back MPI data for void statistics
!

USE PARAMETERS

k=0
do i=1, n_p
  if (NS .ne. 0) k=k+1
enddo
DC=0.0d0
call MPI_REDUCE(MNVAC,DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
MNVAC=DC/nelem_p

do i=1, NDV+1

  k=0
  call MPI_REDUCE(DAC(i),k,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  DAC(i)=k

  DC=0.0d0
  call MPI_REDUCE(DNVAC(i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  DNVAC(i)=DC

  DC=0.0d0
  call MPI_REDUCE(GRVAC(i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  GRVAC(i)=DC

enddo

if (t_p .ne. 0) then

  deallocate(DAC)
  deallocate(DNVAC)
  deallocate(GRVAC)

endif

END SUBROUTINE

SUBROUTINE MPIRVAC2

USE PARAMETERS

do j=1, NDV+1
do i=1, DTV

  DC=0.0d0
  call MPI_REDUCE(GREVAC(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  GREVAC(j,i)=DC

  DC=0.0d0
  call MPI_REDUCE(DNEVAC(j,i),DC,1,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)
  DNEVAC(j,i)=DC

enddo
enddo

if (t_p .ne. 0) then

  deallocate(DNEVAC)
  deallocate(GREVAC)

endif

END SUBROUTINE

SUBROUTINE MPIRVAC3

USE PARAMETERS

! We need to (re)build the full number of voids list 
! before writting openx input file with voids

do j_p=0,n_p-1
  nbre_tranche_p5(j_p)=(cf_p(j_p)-cd_p(j_p)+1)*NDV**3
  displs_p5(j_p)=(cd_p(j_p)-1)*NDV**3
!  nbre_tranche_p10(j_p)=(cf_p(j_p)-cd_p(j_p)+1)*NDV**3*3
!  displs_p10(j_p)=(cd_p(j_p)-1)*NDV**3*3
enddo

!NTP=nbre_tranche_p10(t_p)
!allocate(MPI_GVAC(NDV**3,3,nelem_p), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "MPI_GVAC"
!  STOP
!endif
!do i=1,NDV**3
!do j=1,3
!do k=1, nelem_p
!  MPI_GVAC(i,j,k)=0.0d0
!enddo
!enddo
!enddo
!call MPI_GATHERV(GVAC,NTP,MPI_REAL8,MPI_GVAC,nbre_tranche_p10,displs_p10,MPI_REAL8,0,mpi_comm_world,info_p)
!deallocate(GVAC)

!allocate(MPI_NVAC(nelem_p), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "MPI_NVAC"
!  STOP
!endif
!do k=1, nelem_p
!  MPI_NVAC(k)=0
!enddo
!NTP=nbre_tranche_p9(t_p)
!call MPI_GATHERV(NVAC,NTP,MPI_INTEGER,MPI_NVAC,nbre_tranche_p9,displs_p9,MPI_INTEGER,0,mpi_comm_world,info_p)
!deallocate(NVAC)

allocate(MPI_VVAC(NDV**3,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "MPI_VVAC"
  STOP
endif
MPI_VVAC(:,:)=0.0d0
NTP=nbre_tranche_p5(t_p)
call MPI_GATHERV(VVAC,NTP,MPI_REAL8,MPI_VVAC,nbre_tranche_p5,displs_p5,MPI_REAL8,0,mpi_comm_world,info_p)
deallocate(VVAC)

!allocate(MPI_IDVAC(NDV,NDV,NDV,nelem_p), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "MPI_IDVAC"
!  STOP
!endif
!  MPI_IDVAC(:,:,:,:)=0
!NTP=nbre_tranche_p5(t_p)
!call MPI_GATHERV(IDVAC,NTP,MPI_INTEGER,MPI_IDVAC,nbre_tranche_p5,displs_p5,MPI_INTEGER,0,mpi_comm_world,info_p)
!deallocate(IDVAC)

if(t_p .eq. 0) then

!  allocate(GVAC(NDV**3,3,nelem_p), STAT=ERR)
!  if (ERR .ne. 0) then
!    write (6, 001) t_p, "GVAC"
!    STOP
!  endif
!  do i=1,NDV**3
!  do j=1,3
!  do k=1, nelem_p
!    GVAC(i,j,k)=MPI_GVAC(i,j,k)
!  enddo
!  enddo
!  enddo
!  deallocate(MPI_GVAC)

!  allocate(NVAC(nelem_p), STAT=ERR)
!  if (ERR .ne. 0) then
!    write (6, 001) t_p, "NVAC"
!    STOP
!  endif
!  do k=1, nelem_p
!    NVAC(k)=MPI_NVAC(k)
!  enddo
!  deallocate(MPI_NVAC)

  allocate(VVAC(NDV**3,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "VVAC"
    STOP
  endif
  do k=1, NDV**3
  do j=1, nelem_p
    VVAC(k,j)=MPI_VVAC(k,j)
  enddo
  enddo
  deallocate(MPI_VVAC)

!  allocate(IDVAC(NDV,NDV,NDV,nelem_p), STAT=ERR)
!  if (ERR .ne. 0) then
!    write (6, 001) t_p, "IDVAC"
!    STOP
!  endif
!  do h=1, nelem_p
!  do j=1, NDV
!  do k=1, NDV
!  do l=1, NDV
!    IDVAC(j,k,l,h)=MPI_IDVAC(j,k,l,h)
!  enddo
!  enddo
!  enddo
!  enddo

endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MPIRVAC3 allocation of ",a15)

END SUBROUTINE


#endif
