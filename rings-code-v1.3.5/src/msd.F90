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

SUBROUTINE MSD

!
! Mean Square Displacement
!

USE PARAMETERS
USE EXTRA

DOUBLE PRECISION :: MASSTOT

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Mean Square Displacement"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(D2i(NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "D2i"
  STOP
endif
D2i(:,:)=0.0d0

allocate(D2iNAC(NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "D2iNAC"
  STOP
endif
D2iNAC(:,:)=0.0d0

allocate(D2dir(NSP,6,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "D2dir"
  STOP
endif
D2dir(:,:,:)=0.0d0

allocate(D2dirNAC(NSP,6,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "D2dirNAC"
  STOP
endif
D2dirNAC(:,:,:)=0.0d0

allocate(Dcte(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Dcte"
  STOP
endif
Dcte(:)=0.0d0

if (allocated(FULLVEL)) then
! DATA_FORM .eq. 'MSF' .or. DATA_FROM .eq. 'CAR'
  allocate(MDRIFT(3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MDRIFT"
    STOP
  endif
  MDRIFT(:,:)=0.0d0
endif

allocate(DRIFT(3,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "DRIFT"
  STOP
endif
DRIFT(:,:)=0.0d0

if (MSDEA) then
  allocate(D2ij(NS,NSP,NA), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "D2ij"
    STOP
  endif
  allocate(D2ijNAC(NS,NSP,NA), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "D2ijNAC"
    STOP
  endif
  D2ij(:,:,:)=0.0d0
  D2ijNAC(:,:,:)=0.0d0
endif

allocate(COR(3,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "COR"
  STOP
endif
COR(:,:)=0.0d0

! Calcul du déplacement carré moyen

MASSTOT=0.0d0
do j=1, NSP
  MASSTOT=MASSTOT+NBSPBS(j)*MASS(j)
enddo

do j=1, NS-1

  do m=1, 3
    RCm(m)=0.0d0
  enddo

  do i=1, NA
#ifdef MPI
    k=LOT(i+cd_p(t_p)-1)
#else
    k=LOT(i)
#endif
    do m=1, 3
        RCm(m)=RCm(m)+MASS(k)*FULLPOS(i,m,j)
    enddo
    if (allocated(FULLVEL)) then
      do m=1, 3
        MDRIFT(m,j)=MDRIFT(m,j)+FULLVEL(i,m,j)*MASS(k)
      enddo
    endif
  enddo
  if (allocated(FULLVEL)) then
    do m=1, 3
      MDRIFT(m,j)=MDRIFT(m,j)/MASSTOT
    enddo
  endif

  do m=1, 3
    RCm(m)=RCm(m)/MASSTOT
  enddo

  do k=j+1, NS

    do m=1, 3
      RCm2(m)=0.0d0
    enddo

    do i=1, NA
#ifdef MPI
      n=LOT(i+cd_p(t_p)-1)
#else
      n=LOT(i)
#endif
      do m=1, 3
          RCm2(m)=RCm2(m)+MASS(n)*FULLPOS(i,m,k)
      enddo
    enddo

    do m=1, 3
      RCm2(m)=RCm2(m)/MASSTOT
    enddo

    do i=1, NA
#ifdef MPI
      o=LOT(i+cd_p(t_p)-1)
#else
      o=LOT(i)
#endif

      Dij=0.0d0
      do m=1,3
        Rij(m)=FULLPOS(i,m,k)-FULLPOS(i,m,j)
        R2Cor(m) = RCm2(m) - RCm(m)
        D2dir(o,m,k-j)=D2dir(o,m,k-j)+(Rij(m)-R2Cor(m))**2
        Dij=Dij+(Rij(m)-R2Cor(m))**2
      enddo

      if (MSDEA) then
        D2ij(k-j,o,i)=D2ij(k-j,o,i)+Dij
      endif
      D2i(o,k-j)=D2i(o,k-j)+Dij

      p=4
      do m=1, 2
      do n=m+1, 3
        D2dir(o,p,k-j)=D2dir(o,m,k-j)+D2dir(o,n,k-j)
        p=p+1
      enddo
      enddo

    enddo

    if (k .eq. j+1) then
      do i=1, NA
#ifdef MPI
        o=LOT(i+cd_p(t_p)-1)
#else
        o=LOT(i)
#endif
        do m=1,3
          DRIFT(m,k-1)=DRIFT(m,k-1)+1e5*(FULLPOS(i,m,k)-FULLPOS(i,m,j))*MASS(o)/(NSBG*DELTA_T)
        enddo
      enddo
      do m=1,3
        DRIFT(m,k-1)=DRIFT(m,k-1)/MASSTOT
      enddo
    endif

  enddo
enddo

do k=1, NS-1

  l=k+1
  RCm(:)=0.0d0
  RCm2(:)=0.0d0

  do i=1, NA
#ifdef MPI
    o=LOT(i+cd_p(t_p)-1)
#else
    o=LOT(i)
#endif
    do m=1, 3
        RCm(m)=RCm(m)+ MASS(o)*FULLPOS(i,m,k)
        RCm2(m)=RCm2(m)+ MASS(o)*FULLPOS(i,m,l)
    enddo
  enddo

  do m=1, 3
    RCm(m)=RCm(m)/MASSTOT
    RCm2(m)=RCm2(m)/MASSTOT
  enddo

  do i=1, NA

#ifdef MPI
  o=LOT(i+cd_p(t_p)-1)
#else
  o=LOT(i)
#endif

    Dij=0.0d0
    do m=1,3
      R2Cor(m) = RCm2(m) - RCm(m)
      Rij(m)=FULLPOS(i,m,l)-FULLPOS(i,m,k)
      D2dirNAC(o,m,k)=(Rij(m)-R2Cor(m))**2
      Dij=Dij+(Rij(m)-R2Cor(m))**2
      COR(m,k)=COR(m,k)+R2Cor(m)
    enddo
    p=4

    do m=1, 2
    do n=m+1, 3
      D2dirNAC(o,p,k)=D2dirNAC(o,m,k)+D2dirNAC(o,n,k)
      p=p+1
    enddo
    enddo

    if (MSDEA) then
      D2ijNAC(k,o,i)=D2ijNAC(k,o,i)+Dij
    endif

    D2iNAC(o,k)=D2iNAC(o,k)+Dij

  enddo
enddo

do k=1, NS-1
  do i=1, 6
    do l=1, NSP
#ifdef MPI
      D2dir(l,i,k)=D2dir(l,i,k)/(NS-k)
      D2dirNAC(l,i,k)=D2dirNAC(l,i,k)
#else
      D2dir(l,i,k)=D2dir(l,i,k)/(NS-k)/NBSPBS(l)
      D2dirNAC(l,i,k)=D2dirNAC(l,i,k)/NBSPBS(l)
#endif
    enddo
  enddo
enddo

do k=1, NS-1

  do i=1, NSP

#ifdef MPI
    D2i(i,k)=D2i(i,k)/(NS-k)
    D2iNAC(i,k)=D2iNAC(i,k)
#else
    D2i(i,k)=D2i(i,k)/(NS-k)/NBSPBS(i)
    D2iNAC(i,k)=D2iNAC(i,k)/NBSPBS(i)
#endif

  enddo

enddo

#ifdef MPI

! Before outputting data we have to get back from all nodes
call MPIRMSD
! Then outputting results
if(t_p .eq. 0) then
  NA=nelem_p
else
  goto 002
endif

#endif

! Evalutation of the diffusion constant D 
! A minimum of dynamic time is needed for a 'physical' meaning of D
! so if the simulation time is big enought we compute D
! Here arbitray we choose 30ps as time limit (30000 fs)
! We also decide to evaluate only if there is more than 1000 MD steps
if (NS*NSBG*DELTA_T .gt. 30000 .and. NS.gt.1000) then
! then take car to cut the first 1 ps of the simulation
! not to be anymore in the balistic regime
! afterwards take care to cut the last 1 ps of the calculation
! usually the correlations are unclear in this zone of the MSD
  z=NS*NSBG*DELTA_T
  z=z-1.0
  k=INT(z/(NSBG*DELTA_T))
  l=INT(1.0/(NSBG*DELTA_T))
  do i=1, NSP
  Dcte(i)=(D2i(i,k)-D2i(i,l))/((k-l)*NSBG*DELTA_T)
  enddo

else

  do i=1, NSP
  Dcte(i)=0.d0
  enddo

endif

call WRITE_MSD

002 continue

if (MSDEA) then
  if (PATHDX) then
    call DXPATH
  endif
  if (t_p .eq. 0) deallocate(D2ij)
endif

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
 TIME_PANEL(NSUB)=NOA
 NA=cf_p(t_p)-cd_p(t_p)+1
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," MSD allocation of ",a15)

END SUBROUTINE MSD
