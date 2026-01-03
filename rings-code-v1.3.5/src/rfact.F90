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

SUBROUTINE RINGFACT(TRG, NPA)

!
! Compute the connectivity factor - cf. thesis Sébastien Le Roux
!

USE PARAMETERS

INTEGER, INTENT(IN) :: TRG, NPA
INTEGER :: VJ, TAILLS

if (DOAMPAT) then
  TAILLS=TAILLD+1
else
  TAILLS=TAILLD
endif

allocate(TOTRING(TAILLS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TRG, "TOTRING"
  STOP
endif
allocate(FCTRTOT(TAILLS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TRG, "FCTRTOT"
  STOP
endif
if (.not.allocated(RATRING)) then
  allocate(RATRING(TAILLS,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TRG, "RATRING"
    STOP
  endif
endif
if (.not.allocated(DRATRING) .and. TLT.eq.NSP+1) then
  allocate(DRATRING(TAILLS,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TRG, "DRATRING"
    STOP
  endif
endif

allocate(CONTX(NPA,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TRG, "CONTX"
  STOP
endif
allocate(VOISX(MAXN,NPA,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TRG, "VOISX"
  STOP
endif

#ifdef MPI

do i=1, NS
  do j=1, NPA
    CONTX(j,i)=MPI_CONTJ(j,i)
    do k=1, MAXN
      VOISX(k,j,i)=MPI_VOISJ(k,j,i)
    enddo
  enddo
enddo

#else

do i=1, NS
  do j=1, NPA
    CONTX(j,i)=CONTJ(j,i)
    do k=1, MAXN
      VOISX(k,j,i)=VOISJ(k,j,i)
    enddo
  enddo
enddo

#endif

allocate(CMRING(NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TRG, "CMRING"
  STOP
endif
CMRING(:,:)=0.0

do i=1, NS
do j=1, NTLT
do k=3, TAILLD
  if (MATPNA(k,j,i) .ne. 0) MATPNA(k,j,i)=1
enddo
enddo
enddo

! ATRING(Taille,Atome,Pas) = NAN(Taille,Atome,Pas)
! MATPNA(Taille,Atome,Pas) = PNA(Taille,Atome,Pas)
! ATRMAX(Taille,Atome,Pas) = RNAmax(Taille,Atome,Pas)
! ATRMIN(Taille,Atome,Pas) = RNAmin(Taille,Atome,Pas)
! RATRING(Taille,Atome)= NAN(Taille,Atome) Moyenne tot

do i=1, NS
do j=1, NTLT
do k=3, TAILLD
  CMRING(LOT(j),i)=CMRING(LOT(j),i)+dble(MATPNA(k,j,i))
enddo
enddo
do j=1, NSP
CMRING(j,i)=dble(AnINT(CMRING(j,i)/NBSPBS(j)))
enddo
enddo
RATRING(:,:,:)=0.0

do i=1, NS

  do j=1, NTLT


!    do k=3, TAILLD
!      write (6, '(i4,2x)', advance='no') MATPNA(k,j,i)
!    enddo
!    write (6,*)
    FCTRTOT(:)=0.0d0
    if (FACTATRING) then
!      do k=3, TAILLS
!        FCTRTOT(k)=FCTRTOT(k-1)+k*ATRING(k,j,i)
!        FCTRTOT(k)=FCTRTOT(k-1)+ATRING(k,j,i)
!        FCTRTOT(k)=FCTRTOT(k-1)+k
!        RATRING(k,j,i)=RATRING(k-1,j,i)+ATRING(k,j,i)
!        RATRING(k,j,i)=RATRING(k-1,j,i)+ATRING(k,j,i)*k
!      enddo
    endif
    if (FACTATPNA) then

      do k=3, TAILLD
!        FCTRTOT(k)=FCTRTOT(k-1)+k
!        RATRING(k,j,i)=RATRING(k-1,j,i)+k*MATPNA(k,j,i)
!        RATRING(k,j,i)=RATRING(k-1,j,i)+dble(MATPNA(k,j,i))/k
        RATRING(k,j,i)=RATRING(k-1,j,i)+MATPNA(k,j,i)
      enddo
      if (DOAMPAT) RATRING(TAILLD+1,j,i)=RATRING(TAILLD,j,i)+AMPAT(j,i)
    endif
!    if (FACTATRMAX) then
!      do k=3, TAILLS
!        FCTRTOT(k)=FCTRTOT(k-1)+k
!        RATRING(k,j,i)=ATRMAX(j,i)
!      enddo
!    endif

!    if (FACTATRMIN) then
!      do k=3, TAILLS
!        RATRING(k,j,i)=ATRMIN(j,i)
!      enddo
!    endif

!    if (ATRMIN(j,i) .ne. 0) write (6,*) j, ATRMIN(j,i), ATRMAX(j,i), ATRMAX(j,i)/ATRMIN(j,i)
      
  enddo

!  do j=1, NTLT

!    if (FACTATRMIN) then
!      do k=3, TAILLS
!        FCTRTOT(k)=FCTRTOT(k-1)+k
!         if (RATRING(k,j,i) .ne. 0.0d0) then
!           RATRING(k,j,i)=ATRMIN(j,i)/RATRING(k,j,i)
!         else
!          RATRING(k,j,i)=RATRING(k,j,i)
!         endif
!        RATRING(k,j,i)=RATRING(k-1,j,i)+ATRMIN(j,i)
!         endif
!      enddo
!    endif
!    do k=3, TAILLS
!      if (FCTRTOT(k) .eq. 0) then
!        RATRING(k,j,i)=0.0
!      else
!        RATRING(k,j,i)=RATRING(k,j,i)!/FCTRTOT(k)
!      endif

!  enddo

enddo

if (TLT .eq. NSP+1) then
  do i=1, NS
    o=0
    do j=1, NA
      z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
      do k=3, TAILLS
        DRATRING(k,j,i)=0.0
        do l=1, CONTX(j,i)
          VJ=mod(VOISX(l,j,i),NA)
          if (VJ .eq. 0) VJ=NA
           y=(CMOY(LOT(VJ))*(CMOY(LOT(VJ))-1))/2.0
!          DRATRING(k,j,i)=DRATRING(k,j,i)+RATRING(k,VJ,i)/dble(CONTX(VJ,i))
          DRATRING(k,j,i)=DRATRING(k,j,i)+(RATRING(k,VJ,i)/y)/dble(CONTX(VJ,i))
        enddo
        DRATRING(k,j,i)=DRATRING(k,j,i)+RATRING(k,j,i)/z
      enddo
    enddo
  enddo
endif

if (CALC_LOWD) then
  call COMPDQSRLOW(TRG, 0, TAILLS, RATRING, 'lowd')
  if (TLT .eq. NSP+1) call COMPDQSRLOW(TRG, 1, TAILLS, DRATRING, 'lowd')
endif
if (CALC_DQSR) then
  call COMPDQSRLOW(TRG, 0, TAILLS, RATRING, 'dqsr')
  if (TLT .eq. NSP+1) call COMPDQSRLOW(TRG, 1, TAILLS, DRATRING, 'dqsr')
endif

deallocate(TOTRING)
deallocate(FCTRTOT)

if (TLT .eq. NSP+1) then
  do n=1, NS
    do i=1, NA
!      z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
      do j=3, TAILLS
!         RATRING(j,i,n)=RATRING(j,i,n)/CMOY(LOT(i))
!         RATRING(j,i,n)=RATRING(j,i,n)/CONTX(i,n)
!         RATRING(j,i,n)=RATRING(j,i,n)/z
         RATRING(j,i,n)=RATRING(j,i,n)/CMRING(LOT(i),n)
      enddo
    enddo
  enddo
endif

deallocate(CONTX)
deallocate(VOISX)
deallocate(CMRING)
if (.not.RNGOUT) deallocate(RATRING)
if (TLT.eq.NSP+1 .and. .not.DRNGOUT) deallocate(DRATRING)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," RINGFACT ",I1," allocation of ",a15)

END SUBROUTINE
