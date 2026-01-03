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

SUBROUTINE VOIDS

!
! Voids statistics
!

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

INTEGER :: TVAC

!LOGICAL :: CHANGED

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Voids distribution"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

DTV=5
RMOY=0.0d0
Dcut=RVDW(1)

do i=1, NSP

  RMOY=RMOY+RVDW(i)
  Dcut=min(Dcut,RVDW(i))

enddo

RMOY=RMOY/NSP

allocate(VVAC(NDV**3,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "VVAC"
  STOP
endif
allocate(GVAC(NDV**3,3,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "GVAC"
  STOP
endif
allocate(NVAC(NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NVAC"
  STOP
endif

MINVAC=5
MAXVAC=0.0d0
TVAC=0

!if (VACOUT) then
!  allocate(IDVAC(NDV,NDV,NDV,NS), STAT=ERR)
!  if (ERR .ne. 0) then
!    write (6, 001) t_p, "IDVAC"
!    STOP
!  endif
!  IDVAC(:,:,:,:)=0
!endif

do h=1, NS
  NVAC(h)=0
  m=0
  do i=1, NDV
    do j=1, NDV
      do k=1, NDV
        m=m+1
        x= (i-0.5)*lvect(1,1)+(j-0.5)*lvect(2,1)+(k-0.5)*lvect(3,1)
        y= (i-0.5)*lvect(1,2)+(j-0.5)*lvect(2,2)+(k-0.5)*lvect(3,2)
        z= (i-0.5)*lvect(1,3)+(j-0.5)*lvect(2,3)+(k-0.5)*lvect(3,3)
        Ril(1)= x/NDV
        Ril(2)= y/NDV
        Ril(3)= z/NDV
        do l=1, NA
          call CALCRIJ(0,l,0,h)
          if (l .eq. 1) then
            MVAC=Dij
          else
            MVAC=min(MVAC,Dij)
          endif
        enddo
        VVAC(m,h)=MVAC
        if (MVAC .ge. Dcut/2.0+RMOY) then
          NVAC(h)=NVAC(h)+1
          GVAC(NVAC(h),1,h)= x/NDV
          GVAC(NVAC(h),2,h)= y/NDV
          GVAC(NVAC(h),3,h)= z/NDV
!          if (VACOUT) IDVAC(i,j,k,h)=1
          MAXVAC=max(MAXVAC,MVAC)
          MINVAC=min(MINVAC,MVAC)
        endif
      enddo
    enddo
  enddo
  MNVAC=MNVAC+NVAC(h)
enddo
TVAC=MNVAC

!if (VACOUT) then
!  do h=1, NS
!    do i=1, NDV
!      do j=1, NDV
!        do k=1, NDV
!          if (IDVAC(i,j,k,h) .gt. 0) then
!            o=0
!            do l=-1, 1, 1
!            do m=-1, 1, 1
!            do n=-1, 1, 1
!              if (l.eq.0 .and. m.eq.0 .and. n.eq.0) then
!                CHANGED=.false.
!              else
!                CHANGED=.true.
!              endif
!              if (CHANGED) then
!                if (i.eq.1 .and. l.eq.-1) then
!                  p=NDV
!                elseif (i.eq.NDV .and. l.eq.1) then
!                  p=1
!                else
!                  p=l+i
!                endif
!                if (j.eq.1 .and. m.eq.-1) then
!                  t=NDV
!                elseif (j.eq.NDV .and. m.eq.1) then
!                  t=1
!                else
!                  t=m+j
!                endif
!                if (k.eq.1 .and. n.eq.-1) then
!                  r=NDV
!                elseif (k.eq.NDV .and. n.eq.1) then
!                  r=1
!                else
!                  r=n+k
!                endif
!                if (IDVAC(p,t,r,h) .gt. 0) o=o+1
!              endif
!            enddo
!            enddo
!            enddo
!            if (o .eq. 26) IDVAC(i,j,k,h)=2
!          endif
!        enddo
!      enddo
!    enddo
!  enddo
!endif

DELV=(MAXVAC-MINVAC)/NDV

allocate(DAC(NDV+1), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "DAC"
  STOP
endif

do h=1, NDV+1
  DAC(h)=0
enddo

do h=1, NS
do i=1, NDV**3
  if (VVAC(i,h) .ge. MINVAC) then
    m=AnINT((VVAC(i,h)-MINVAC)/DELV)+1
    DAC(m)=DAC(m)+1
  endif
enddo
enddo

allocate(GRVAC(NDV+1), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "GRVAC"
  STOP
endif
allocate(DNVAC(NDV+2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DNVAC"
  STOP
endif

DNVAC(:)=0.0d0
GRVAC(:)=0.0d0

allocate(GREVAC(NDV+1,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "GREVAC 1"
  STOP
endif
allocate(DNEVAC(NDV+1,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "DNEVAC 1"
  STOP
endif

GREVAC(:,:)=0.0d0
DNEVAC(:,:)=0.0d0

allocate(DVAC(NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "DVAC 1"
  STOP
endif

DELTV=dble(BOX)/NDV

! DVAC = Vacuum volumic density !?

do h=1, NS

  DVAC(h)=NVAC(h)/VOLUME
  do i=1, NVAC(h)-1
    do j=i+1, NVAC(h)

      do l=1, 3
        Rij(l)=GVAC(i,l,h)-GVAC(j,l,h)
      enddo

      call CALCRIJ (0,0,0,h)

      if (Dij <= BOX) then

        SHELL_VOLUME = 4.0d0*PI*(Dij**2*DELTV + Dij*DELTV**2 + DELTV**3)
        NORM_FACT = 1.0d0/(SHELL_VOLUME*dble(NVAC(h)-1))
        GR_INDEX=int(Dij/DELTV)+1
        DNEVAC(GR_INDEX,h)=DNEVAC(GR_INDEX,h)+1.0d0
        GREVAC(GR_INDEX,h)=GREVAC(GR_INDEX,h)+NORM_FACT/DVAC(h)

      endif

    enddo
  enddo
enddo

do k=1, NDV+1
  do l=1, NS

    GRVAC(k) = GRVAC(k) + 2.0d0*GREVAC(k,l)
    DNVAC(k) = DNVAC(k) + 2.0*DNEVAC(k,l)/(NVAC(l)-1)

  enddo
enddo

deallocate(DVAC)
deallocate(GREVAC)
deallocate(DNEVAC)

do i=2, NDV+1

  DNVAC(i)=DNVAC(i-1)+DNVAC(i)

enddo

#ifdef MPI
  call MPIRVAC1
#endif
if (t_p .eq. 0) then
#ifdef MPI
  NS=nelem_p
#endif
  call WVACUUM
#ifdef MPI
  NS=cf_p(t_p)-cd_p(t_p)+1
#endif
endif

allocate(PVAC(TVAC,3,DTV), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "PVAC"
  STOP
endif
allocate(NPVAC(DTV), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NPVAC"
  STOP
endif

NPVAC(:)=0

do h=1, NS
  do i=1, NDV**3!NVAC(h)
    if (VVAC(i,h) .ge. MINVAC) then
      k=AnINT(DTV*(VVAC(i,h)-MINVAC)/(MAXVAC-MINVAC))
      if (k .eq. 0) k=1
      NPVAC(k)=NPVAC(k)+1
      do j=1, 3
        PVAC(NPVAC(k),j,k)=GVAC(i,j,h)
      enddo
     endif
  enddo
enddo

deallocate(NVAC)
deallocate(GVAC)

if (VACOUT) then
#ifdef MPI
  call MPIRVAC3
#endif
  if (t_p .eq. 0) then
#ifdef MPI
    NS=nelem_p
#endif
    call DXVOIDS
#ifdef MPI
    NS=cf_p(t_p)-cd_p(t_p)+1
#endif
   endif
else
  deallocate(VVAC)
endif

allocate(GREVAC(NDV+1,DTV), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "GREVAC 2"
  STOP
endif
allocate(DNEVAC(NDV+1,DTV), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DNEVAC 2"
  STOP
endif

GREVAC(:,:)=0.0d0
DNEVAC(:,:)=0.0d0

allocate(DVAC(DTV), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DVAC 2"
  STOP
endif

! DVAC = Vacuum volumic density !?

do h=1, DTV

  DVAC(h)=NPVAC(h)/VOLUME
  do i=1, NPVAC(h)-1
    do j=i+1, NPVAC(h)

      do l=1, 3
        Rij(l)=PVAC(i,l,h)-PVAC(j,l,h)
      enddo

      call CALCRIJ (0,0,0,h)

      if (Dij <= BOX) then

        SHELL_VOLUME = 4.0d0*PI*(Dij**2*DELTV + Dij*DELTV**2 + DELTV**3)
        NORM_FACT = 1.0d0/(SHELL_VOLUME*dble(NPVAC(h)-1))
        GR_INDEX=int(Dij/DELTV)+1
        DNEVAC(GR_INDEX,h)=DNEVAC(GR_INDEX,h)+1.0d0
        GREVAC(GR_INDEX,h)=GREVAC(GR_INDEX,h)+NORM_FACT/DVAC(h)

      endif

    enddo
  enddo
enddo

deallocate(DVAC)
deallocate(PVAC)

do k=1, NDV+1
  do l=1, DTV
    GREVAC(k,l) = 2.0d0*GREVAC(k,l)
    DNEVAC(k,l) = 2.0d0*DNEVAC(k,l)/(NPVAC(l)-1)
  enddo
enddo

do i=2, NDV+1
do l=1, DTV
  DNEVAC(i,l)=DNEVAC(i-1,l)+DNEVAC(i,l)
enddo
enddo

#ifdef MPI
  call MPIRVAC2
#endif
if (t_p .eq. 0) then
#ifdef MPI
  NS=nelem_p
#endif
  call WVACUUM2
#ifdef MPI
  NS=cf_p(t_p)-cd_p(t_p)+1
#endif
endif
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA 
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," VOIDS allocation of ",a15)

END SUBROUTINE

SUBROUTINE PUTVINBOXG

USE PARAMETERS

INTEGER :: PIB, PIA, PIC, PID 
INTEGER :: NX, NY, NZ
LOGICAL :: CHANGE
DOUBLE PRECISION, DIMENSION (3) :: CREF

CREF(1)=lvect(1,1)+lvect(2,1)+lvect(3,1)
CREF(2)=lvect(1,2)+lvect(2,2)+lvect(3,2)
CREF(3)=lvect(1,3)+lvect(2,3)+lvect(3,3)

do PIC=1, NS
  do PIB=1, NVAC(PIC)
    if (GLASS) then
      do PIA=1, 3
        GVAC(PIB,PIA,PIC)=GVAC(PIB,PIA,PIC)-ANint(GVAC(PIB,PIA,PIC)/(modv(PIA)))*(modv(PIA))
      enddo
    else
      002 continue
      CHANGE=.false.
      NX=ANint(GVAC(PIB,1,PIC)/CREF(1))*CREF(1)
      NY=ANint(GVAC(PIB,2,PIC)/CREF(2))*CREF(2)
      NZ=ANint(GVAC(PIB,3,PIC)/CREF(3))*CREF(3)
      if (NX .ne. 0) then
        CHANGE=.true.
        do PID=1, 3
          GVAC(PIB,PID,PIC)=GVAC(PIB,PID,PIC) - lvect(1,PID)*(NX/abs(NX))
        enddo
      endif
      if (CHANGE) goto 002
      if (NY .ne. 0) then
        CHANGE=.true.
        do PID=1, 3
          GVAC(PIB,PID,PIC)=GVAC(PIB,PID,PIC) - lvect(2,PID)*(NY/abs(NY))
        enddo
      endif
      if (CHANGE) goto 002
      if (NZ .ne. 0) then
        CHANGE=.true.
        do PID=1, 3
          GVAC(PIB,PID,PIC)=GVAC(PIB,PID,PIC) - lvect(3,PID)*(NZ/abs(NZ))
        enddo
      endif
      if (CHANGE) goto 002
    endif
  enddo
enddo

END SUBROUTINE
