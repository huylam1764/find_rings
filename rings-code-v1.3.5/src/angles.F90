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

SUBROUTINE ANGLES

USE PARAMETERS

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Angles distribution"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(ANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "ANGLEA"
  STOP
endif
ANGLEA(:,:,:,:)=0

#ifdef MPI
if (nelem_p.gt.1 .and. EVOLOUT) then
#else
if (NS.gt.1 .and. EVOLOUT) then
#endif
  allocate(SANGLEA(NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "SANGLEA"
    STOP
  endif
  SANGLEA(:,:,:,:,:)=0
  allocate (SSUM_ANGA(NSP,NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "SSUM_ANGA"
    STOP
  endif
  SSUM_ANGA(:,:,:,:)=0
endif

DELTA_ANG=180.0/dble(NUMBER_OF_DELTA_ANG)

do i=1, NS
  do j=1, NA
    if (CONTJ(j,i) .gt. 1) then
      do k=1, CONTJ(j,i)-1
      do l=k+1, CONTJ(j,i)
        m=VOISJ(k,j,i)
        n=VOISJ(l,j,i)
        call ANGIJK(m, j, n, i)
        ANG_I=int(TETA/DELTA_ANG)
        if (ANG_I.le.0) ANG_I=1
        if (ANG_I.gt.NUMBER_OF_DELTA_ANG) ANG_I=NUMBER_OF_DELTA_ANG
#ifdef MPI
        if (nelem_p.gt.1 .and. EVOLOUT) then
#else
        if (NS.gt.1 .and. EVOLOUT) then
#endif
          SANGLEA(LOT(m),LOT(j),LOT(n),ANG_I,i)=SANGLEA(LOT(m),LOT(j),LOT(n),ANG_I,i)+1
          if (LOT(m) .ne. LOT(n)) SANGLEA(LOT(n),LOT(j),LOT(m),ANG_I,i)=SANGLEA(LOT(n),LOT(j),LOT(m),ANG_I,i)+1
        endif
        ANGLEA(LOT(m),LOT(j),LOT(n),ANG_I)=ANGLEA(LOT(m),LOT(j),LOT(n),ANG_I)+1
        if (LOT(m) .ne. LOT(n)) ANGLEA(LOT(n),LOT(j),LOT(m),ANG_I)=ANGLEA(LOT(n),LOT(j),LOT(m),ANG_I)+1
      enddo
      enddo
    endif
  enddo
#ifdef MPI
  if (nelem_p.gt.1 .and. EVOLOUT) then
#else
  if (NS.gt.1 .and. EVOLOUT) then
#endif
    do j=1, NSP
      do k=1, NSP
        do l=1, NSP
          do m=1, NUMBER_OF_DELTA_ANG
            SSUM_ANGA(j,k,l,i) = SSUM_ANGA(j,k,l,i) + SANGLEA(j,k,l,m,i)
          enddo
        enddo
      enddo
    enddo
  endif
enddo

#ifdef MPI

call MPIRANGLES
if(t_p .ne. 0) goto 002

#endif

allocate (SUM_ANGA(NSP,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SUM_ANGA"
  STOP
endif

do i=1, NSP
  do j=1, NSP
    do k=1, NSP
      SUM_ANGA(i,j,k) = 0
      do l=1, NUMBER_OF_DELTA_ANG
        SUM_ANGA(i,j,k) = SUM_ANGA(i,j,k) + ANGLEA(i,j,k,l)
      enddo
    enddo
  enddo
enddo

call WRITE_ANGLES
#ifdef MPI
NS=cf_p(t_p)-cd_p(t_p)+1
#endif

002 continue

allocate(ANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, ANGLED
  STOP
endif

ANGLED(:,:,:,:,:)=0

#ifdef MPI
if (nelem_p.gt.1 .and. EVOLOUT) then
#else
if (NS.gt.1 .and. EVOLOUT) then
#endif
  allocate(SANGLED(NSP,NSP,NSP,NSP,NUMBER_OF_DELTA_ANG,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "SANGLED"
    STOP
  endif
  SANGLED(:,:,:,:,:,:)=0
  allocate (SSUM_ANGD(NSP,NSP,NSP,NSP,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "SSUM_ANGD"
    STOP
  endif
  SSUM_ANGD(:,:,:,:,:)=0
endif

do i=1, NS
  do j=1, NA
    do k=1, CONTJ(j,i)
      m=VOISJ(k,j,i)
      if (CONTJ(m,i) .ge. 2) then
        do l=1, CONTJ(m,i)
          n=VOISJ(l,m,i)
          if (n .ne. j) then
            if (CONTJ(n,i) .ge. 2) then
              do o=1, CONTJ(n,i)
                p = VOISJ(o,n,i)
                if (p.ne.j .and. p.ne.m) then
                  call DIEDRE(j, m, n, p, i)
                  ANG_I=AnINT (TETA/DELTA_ANG)
                  if (ANG_I.le.0) ANG_I=1
                  if (ANG_I.gt.NUMBER_OF_DELTA_ANG) ANG_I=NUMBER_OF_DELTA_ANG
                  ANGLED(LOT(j),LOT(m),LOT(n),LOT(p),ANG_I)=ANGLED(LOT(j),LOT(m),LOT(n),LOT(p),ANG_I)+1
                  if (LOT(j).ne.LOT(m) .or. LOT(j).ne.LOT(n) .or. LOT(j).ne.LOT(p)) then
                    ANGLED(LOT(p),LOT(n),LOT(m),LOT(j),ANG_I)=ANGLED(LOT(p),LOT(n),LOT(m),LOT(j),ANG_I)+1
                  endif
#ifdef MPI
                  if (nelem_p.gt.1 .and. EVOLOUT) then
#else
                  if (NS.gt.1 .and. EVOLOUT) then
#endif
                    SANGLED(LOT(j),LOT(m),LOT(n),LOT(p),ANG_I,i)=SANGLED(LOT(j),LOT(m),LOT(n),LOT(p),ANG_I,i)+1
                    if (LOT(j).ne.LOT(m) .or. LOT(j).ne.LOT(n) .or. LOT(j).ne.LOT(p)) then
                      SANGLED(LOT(p),LOT(n),LOT(m),LOT(j),ANG_I,i)=SANGLED(LOT(p),LOT(n),LOT(m),LOT(j),ANG_I,i)+1
                    endif
                  endif
                endif
              enddo
            endif
          endif
        enddo
      endif
    enddo
  enddo
#ifdef MPI
  if (nelem_p.gt.1 .and. EVOLOUT) then
#else
  if (NS.gt.1 .and. EVOLOUT) then
#endif
    do j=1, NSP
      do k=1, NSP
        do l=1, NSP
          do m=1, NSP
            do n=1, NUMBER_OF_DELTA_ANG
              SSUM_ANGD(j,k,l,m,i) = SSUM_ANGD(j,k,l,m,i) + SANGLED(j,k,l,m,n,i)
            enddo
          enddo
        enddo
      enddo
    enddo
  endif
enddo

#ifdef MPI

call MPIRDIHEDRALS
if(t_p .ne. 0) goto 003

#endif

allocate (SUM_ANGD(NSP,NSP,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "SUM_ANGD"
  STOP
endif

do i=1, NSP
  do j=1, NSP
    do k=1, NSP
      do l=1, NSP
        SUM_ANGD(i,j,k,l) = 0
        do m=1, NUMBER_OF_DELTA_ANG
          SUM_ANGD(i,j,k,l) = SUM_ANGD(i,j,k,l) + ANGLED(i,j,k,l,m)
        enddo
      enddo
    enddo
  enddo
enddo

call WRITE_DIHEDRALS

003 continue

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
  NS=cf_p(t_p)-cd_p(t_p)+1
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ANGLES allocation of ",a15)

END SUBROUTINE ANGLES

