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

SUBROUTINE RECRINGS(VES)

!
! Get back MPI data for ring statistics
!

USE PARAMETERS

INTEGER, INTENT(IN) :: VES
INTEGER :: NPAT

if (TBR) then
  write (6, *)
  write (6, '("/*************************************************************/")')
  write (6, '("/*************************************************************/")')
  write (6, '("/**************** WARNING: results incomplete ****************/")')
  write (6, '("/*************************************************************/")')
  write (6, '("/************     Too many rings found ...   *****************/")')
  write (6, '("/************ ...not enough memory allocated *****************/")')
  write (6, '("/************      Please increase: NUMA     *****************/")')
  write (6, '("/************     See file: initrings.F90    *****************/")')
  write (6, '("/*************************************************************/")')
  write (6, '("/*************************************************************/")')
  write (6, *)
endif

if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) then
  if (VES .lt. 5) then
    NPAT=NA
  else
    NPAT=NNA
  endif
endif

#ifdef MPI

allocate(MPI_NRING(TAILLD,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_NRING"
  STOP
endif
allocate(MPI_NIRR(TAILLD,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_NIRR"
  STOP
endif

if (VES .lt. 5) then
  allocate(MPI_INDRAT(TAILLD,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_INDRAT"
    STOP
  endif
  allocate(MPI_NIRRAT(TAILLD,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_NIRRAT"
    STOP
  endif
  MPI_INDRAT(:,:)=0
  MPI_NIRRAT(:,:)=0
endif

allocate(MPI_PNA(TAILLD,TAILLD,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_PNA"
  STOP
endif
allocate(MPI_MAXPNA(TAILLD,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_MAXPNA"
  STOP
endif
allocate(MPI_MINPNA(TAILLD,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MPI_MINPNA"
  STOP
endif

MPI_MINPNA(:,:)=0
MPI_MAXPNA(:,:)=0
MPI_PNA(:,:,:)=0

if (DOAMPAT) then
  allocate(MPI_AMPAT(NTLT,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_AMPAT"
    STOP
  endif
  MPI_AMPAT(:,:)=0
endif

if (FACTATRING) then
  allocate(MPI_ATRING(TAILLD,NTLT,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_ATRING"
    STOP
  endif
  MPI_ATRING(:,:,:)=0
endif

if (FACTATPNA) then
  allocate(MPI_ATPNA(TAILLD,NTLT,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_ATPNA"
    STOP
  endif
  MPI_ATPNA(:,:,:)=0
endif

if (FACTATRMAX) then
  allocate(MPI_ATRMAX(NTLT,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_ATRMAX"
    STOP
  endif
  MPI_ATRMAX(:,:)=0
endif

if (FACTATRMIN) then
  allocate(MPI_ATRMIN(NTLT,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_ATRMIN"
    STOP
  endif
  MPI_ATRMIN(:,:)=0
endif

if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) then
  if (VES .lt. 6) then
    allocate(MPI_VOISJ(MAXN,NPAT,nelem_p), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "MPI_VOISJ"
      STOP
    endif
    allocate(MPI_CONTJ(NPAT,nelem_p), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "MPI_CONTJ"
      STOP
    endif
    do i=1, nelem_p
      do j=1, NPAT
        MPI_CONTJ(j,i)=0
        do k=1, MAXN
          MPI_VOISJ(k,j,i)=0
        enddo
      enddo
    enddo
    do j_p=0,n_p-1
      nbre_tranche_p11(j_p)=NPAT*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p11(j_p)=NPAT*(cd_p(j_p)-1)
      nbre_tranche_p12(j_p)=NPAT*MAXN*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p12(j_p)=NPAT*MAXN*(cd_p(j_p)-1)
    enddo
  endif
endif

if (BARYCROUT .and. VES.lt.6) then
  allocate(MPI_BARYC(TAILLD,NUMA,3,nelem_p), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MPI_BARYC"
    STOP
  endif
  MPI_BARYC(:,:,:,:)=0.0d0
  if (VES .lt. 5) then
    allocate(MPI_IBARYC(TAILLD,NUMA,3,nelem_p), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "MPI_BARYC"
      STOP
    endif
    MPI_IBARYC(:,:,:,:)=0.0d0
  endif
endif

MPI_NRING(:,:)=0
MPI_NIRR(:,:)=0

NTP=nbre_tranche_p(t_p)

call MPI_GATHERV(NRING,NTP,MPI_INTEGER,MPI_NRING,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
call MPI_GATHERV(NIRR,NTP,MPI_INTEGER,MPI_NIRR,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
if(VES .lt. 5) then
  call MPI_GATHERV(INDRAT,NTP,MPI_INTEGER,MPI_INDRAT,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
  call MPI_GATHERV(NIRRAT,NTP,MPI_INTEGER,MPI_NIRRAT,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (DOAMPAT) then
  NTP=nbre_tranche_p13(t_p)
  call MPI_GATHERV(AMPAT,NTP,MPI_INTEGER,MPI_AMPAT,nbre_tranche_p13,displs_p13,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (FACTATRING) then
  NTP=nbre_tranche_p0(t_p)
  call MPI_GATHERV(ATRING,NTP,MPI_INTEGER,MPI_ATRING,nbre_tranche_p0,displs_p0,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (FACTATPNA) then
  NTP=nbre_tranche_p0(t_p)
  call MPI_GATHERV(ATPNA,NTP,MPI_INTEGER,MPI_ATPNA,nbre_tranche_p0,displs_p0,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (FACTATRMAX) then
  NTP=nbre_tranche_p1(t_p)
  call MPI_GATHERV(ATRMAX,NTP,MPI_INTEGER,MPI_ATRMAX,nbre_tranche_p1,displs_p1,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (FACTATRMIN) then
  NTP=nbre_tranche_p1(t_p)
  call MPI_GATHERV(ATRMIN,NTP,MPI_INTEGER,MPI_ATRMIN,nbre_tranche_p1,displs_p1,MPI_INTEGER,0,mpi_comm_world,info_p)
endif

if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) then
  if( VES .lt. 6) then
    NTP=nbre_tranche_p11(t_p)
    call MPI_GATHERV(CONTJ,NTP,MPI_INTEGER,MPI_CONTJ,nbre_tranche_p11,displs_p11,MPI_INTEGER,0,mpi_comm_world,info_p)
    NTP=nbre_tranche_p12(t_p)
    call MPI_GATHERV(VOISJ,NTP,MPI_INTEGER,MPI_VOISJ,nbre_tranche_p12,displs_p12,MPI_INTEGER,0,mpi_comm_world,info_p)
  endif
endif

if (BARYCROUT .and. VES.lt.6) then
  NTP=nbre_tranche_p10(t_p)
  call MPI_GATHERV(BARYC,NTP,MPI_REAL8,MPI_BARYC,nbre_tranche_p10,displs_p10,MPI_REAL8,0,mpi_comm_world,info_p)
  if(VES .lt. 5) call MPI_GATHERV(IBARYC,NTP,MPI_REAL8,MPI_IBARYC,nbre_tranche_p10,displs_p10,MPI_REAL8,0,mpi_comm_world,info_p)
endif

NTP=nbre_tranche_p(t_p)
call MPI_GATHERV(MINPNA,NTP,MPI_INTEGER,MPI_MINPNA,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
call MPI_GATHERV(MAXPNA,NTP,MPI_INTEGER,MPI_MAXPNA,nbre_tranche_p,displs_p,MPI_INTEGER,0,mpi_comm_world,info_p)
deallocate(MAXPNA)
deallocate(MINPNA)

NTP=nbre_tranche_p14(t_p)
call MPI_GATHERV(PNA,NTP,MPI_INTEGER,MPI_PNA,nbre_tranche_p14,displs_p14,MPI_INTEGER,0,mpi_comm_world,info_p)
deallocate(PNA)

DRED(:)=0
DIRR(:)=0

if (t_p .eq. 0) then

 do i=3, TAILLD
 do j_p=0, n_p-1
   allocate (MTABL(cf_p(j_p)-cd_p(j_p)+1), STAT=ERR)
   if (ERR .ne. 0) then
     write (6, 001) t_p, NAME_SUB(NSUB), "MTABL"
     STOP
   endif
   do j=cd_p(j_p), cf_p(j_p)
     MTABL(j-cd_p(j_p)+1)=MPI_NRING(i,j)
   enddo
   MOY=0.0d0
   call MOYENNE(MTABL, cf_p(j_p)-cd_p(j_p)+1, MOY)
   if (MOY .ne. 0.0) DRED(i)=DRED(i)+1
   do j=cd_p(j_p), cf_p(j_p)
     MTABL(j-cd_p(j_p)+1)=MPI_NIRR(i,j)
   enddo
   MOY=0.0d0
   call MOYENNE(MTABL, cf_p(j_p)-cd_p(j_p)+1, MOY)
   if (MOY .ne. 0.0) DIRR(i)=DIRR(i)+1
   deallocate(MTABL)
 enddo
 enddo

! Output of the full list of the rings for 
! first indice = search-type (do not change !!!)
! second indice = Wich step (number)
  call WRITE_RINGS_LIST(VES, 1)

  NS=nelem_p

  if (BARYCROUT .and. VES.lt.6) then

    deallocate(BARYC)
    allocate(BARYC(TAILLD,NUMA,3,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "BARYC-2"
      STOP
    endif
    do i=3, TAILLD
      do j=1, NUMA
        do k=1, 3
          do l=1, NS
            BARYC(i,j,k,l)=MPI_BARYC(i,j,k,l)
          enddo
        enddo
      enddo
    enddo
    deallocate(MPI_BARYC)
    call DXBC(VES, 'red')
    deallocate(BARYC)

    if (VES .lt. 5) then
      deallocate(IBARYC)
      allocate(IBARYC(TAILLD,NUMA,3,NS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 001) t_p, NAME_SUB(NSUB), "BARYC-2"
        STOP
      endif
      do i=3, TAILLD
        do j=1, NUMA
          do k=1, 3
            do l=1, NS
              IBARYC(i,j,k,l)=MPI_IBARYC(i,j,k,l)
            enddo
          enddo
        enddo
      enddo
      deallocate(MPI_IBARYC)
      call DXBC(VES, 'irr')
      deallocate(IBARYC)
    endif

   endif

   if (DOAMPAT) then
    deallocate(AMPAT)
    allocate(AMPAT(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "AMPAT-2"
      STOP
    endif
    do j=1, NTLT
      do k=1, NS
        AMPAT(j,k)=MPI_AMPAT(j,k)
      enddo
    enddo
    deallocate(MPI_AMPAT)
  endif

  if (FACTATRING) then
    deallocate(ATRING)
    allocate(ATRING(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "ATRING"
      STOP
    endif
    do i=3, TAILLD
      do j=1, NTLT
        do k=1, NS
          ATRING(i,j,k)=MPI_ATRING(i,j,k)
        enddo
      enddo
    enddo
    deallocate (MPI_ATRING)
!    call RINGFACT(VES, NPAT)
    deallocate (ATRING)
  endif

  if (FACTATPNA) then
    allocate(MATPNA(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "MATPNA"
      STOP
    endif
    do i=3, TAILLD
      do j=1, NTLT
        do k=1, NS
          MATPNA(i,j,k)=MPI_ATPNA(i,j,k)
        enddo
      enddo
    enddo
    deallocate(MPI_ATPNA)
    call RINGFACT(VES, NPAT)
    deallocate(MATPNA)
    if (.not.RING_P3) deallocate(ATPNA)
  endif

  if (FACTATRMAX) then
    deallocate(ATRMAX)
    allocate(ATRMAX(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "ATRMAX"
      STOP
    endif
    do j=1, NTLT
      do k=1, NS
        ATRMAX(j,k)=MPI_ATRMAX(j,k)
      enddo
    enddo
    deallocate(MPI_ATRMAX)
!    call RINGFACT(VES, NPAT)
    deallocate (ATRMAX)
  endif

  if (FACTATRMIN) then
    deallocate(ATRMIN)
    allocate(ATRMIN(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, NAME_SUB(NSUB), "ATRMIN"
      STOP
    endif
    do j=1, NTLT
      do k=1, NS
        ATRMIN(j,k)=MPI_ATRMIN(j,k)
      enddo
    enddo
    deallocate(MPI_ATRMIN)
!    call RINGFACT(VES, NPAT)
    deallocate (ATRMIN)
  endif

  if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) then
    if (VES .lt. 5) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    elseif (VES .eq. 5 .and. .not.CALC_STRINGS) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    elseif (VES .eq. 6) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    endif
  endif

! Output of rings number or proportion
  call WRITE_RINGS(VES)
  if (DOAMPAT .and. .not.(RNGOUT .or. DRNGOUT)) deallocate(AMPAT)
  NS=cf_p(t_p)-cd_p(t_p)+1

else

  deallocate(MPI_PNA)
  deallocate(MPI_MAXPNA)
  deallocate(MPI_MINPNA)

  if (DOAMPAT) then
    deallocate(AMPAT)
    deallocate(MPI_AMPAT)
  endif

  if (FACTATRING) then
    deallocate(ATRING)
    deallocate(MPI_ATRING)
  endif

  if (FACTATPNA) then
    if (.not.RING_P3) deallocate(ATPNA)
    deallocate(MPI_ATPNA)
  endif

  if (FACTATRMAX) then
    deallocate(ATRMAX)
    deallocate(MPI_ATRMAX)
  endif

  if (FACTATRMIN) then
    deallocate(ATRMIN)
    deallocate(MPI_ATRMIN)
  endif

  if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) then
    if (VES .lt. 5) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    elseif (VES .eq. 5 .and. .not.CALC_STRINGS) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    elseif (VES .eq. 6) then
      deallocate(MPI_CONTJ)
      deallocate(MPI_VOISJ)
    endif
  endif

  if (BARYCROUT .and. VES.lt.6) then
    deallocate(BARYC)
    deallocate(MPI_BARYC)
    if (VES .lt. 5) then
      deallocate(IBARYC)
      deallocate(MPI_IBARYC)
    endif
  endif

endif
 
#else

if (FACTATRING) then
!  call RINGFACT(VES, NPAT)
  deallocate(ATRING)
endif

if (FACTATPNA) then
  allocate(MATPNA(TAILLD,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "MATPNA"
    STOP
  endif
  do i=3, TAILLD
    do j=1, NTLT
      do k=1, NS
        MATPNA(i,j,k)=ATPNA(i,j,k)
      enddo
    enddo
  enddo
  call RINGFACT(VES, NPAT)
  deallocate(MATPNA)
  if (.not.RING_P3) deallocate(ATPNA)
endif

if (FACTATRMAX) then
!  call RINGFACT(VES, NPAT)
  deallocate(ATRMAX)
endif

if (FACTATRMIN) then
!  call RINGFACT(VES, NPAT)
  deallocate(ATRMIN)
endif

if (BARYCROUT .and. VES.lt.6) then
  call DXBC(VES,'red')
  deallocate(BARYC)
  if (VES .lt. 5) then
    call DXBC(VES,'irr')
    deallocate(IBARYC)
  endif
endif


! Output of the full list of the rings for 
! first indice = search-type (do not change !!!)
! second indice = Wich step (number)
call WRITE_RINGS_LIST(VES, 1)
! Output of rings number or proportion

call WRITE_RINGS(VES)
if (DOAMPAT .and. .not.(RNGOUT .or. DRNGOUT)) deallocate(AMPAT)

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," RECRINGS from ",a15," allocation of ",a15)

END SUBROUTINE

