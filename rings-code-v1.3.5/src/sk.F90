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

SUBROUTINE S_QK

! Total structure factor
! Partials structure factors from k-points

USE PARAMETERS

IMPLICIT NONE

INTEGER :: SAB

DOUBLE PRECISION :: factor, xfactor
DOUBLE PRECISION, DIMENSION (:), ALLOCATABLE :: cij, sik

  NSUB = NSUB+1
  SAB=NSUB
  NAME_SUB(NSUB) = "S(q) from Debye equation"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

call COMP_Q_VAL_FULL

allocate(Ss_ij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Ss_ij"
  STOP
endif

allocate(cij(NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "cij"
  STOP
endif
allocate(sik(NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "sik"
  STOP
endif

Ss_ij(:,:,:)=0.0d0

do k=1, NS
  call FOURIER_TRANS
enddo

deallocate(qvectx)
deallocate(qvecty)
deallocate(qvectz)
deallocate(modq)
deallocate(cij)
deallocate(sik)

#ifdef MPI

allocate(MPI_Ss_ij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MPI_Ss_ij"
  STOP
endif

MPI_Ss_ij(:,:,:)=0.0d0

  NTP=NUMBER_OF_Q_POINTS*NSP*NSP
  call MPI_REDUCE(Ss_ij,MPI_Ss_ij,NTP,MPI_REAL8,MPI_SUM,0,mpi_comm_world,info_p)

if (t_p .eq. 0) then

  NS=nelem_p
  Ss_ij=MPI_Ss_ij

else

  deallocate(Ss_ij)
  deallocate(Q_POINT)
  deallocate(degeneracy)
  goto 002

endif

#endif

allocate(Ss(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Ss"
  STOP
endif
allocate(XSs(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "XSs"
  STOP
endif

factor=0.0d0
xfactor=0.0d0
do i=1, NSP
  factor=factor +  NBSPBS(i)*NSCATTL(i)**2
  xfactor=xfactor + NBSPBS(i)*XSCATTL(i)**2
enddo

factor=factor*NS
xfactor=xfactor*NS

  Ss(:)=0.0d0
  XSs(:)=0.0d0

  do i=1,  NUMBER_OF_Q_POINTS

    do k=1, NSP
    do j=1, NSP

      Ss(i)=Ss(i)+Ss_ij(i,k,j)*NSCATTL(k)*NSCATTL(j)

      if (XCOR) then
        XSs(i)=XSs(i)+Ss_ij(i,k,j)*XSCATTL(k)*XSCATTL(j)
      else
        XSs(i)=XSs(i)+Ss_ij(i,k,j)*FQX(INT(XSCATTL(k)),Q_POINT(i))*FQX(INT(XSCATTL(j)),Q_POINT(i))
      endif

    enddo
    enddo

    Ss(i)=Ss(i)/(factor*degeneracy(i))
    if (XCOR) then
      XSs(i)=XSs(i)/(xfactor*degeneracy(i))
    else
      xfactor=0.0d0
      do k=1, NSP
        xfactor=xfactor + NBSPBS(k)*FQX(INT(XSCATTL(k)),Q_POINT(i))**2
      enddo
      XsS(i)=XsS(i)/(xfactor*degeneracy(i)*NS)
    endif

    do j=1, NSP
    do k=1, NSP
      Ss_ij(i,j,k)=Ss_ij(i,j,k)/(degeneracy(i)*sqrt(dble(NBSPBS(k)*NBSPBS(j)))*NS)
    enddo
    enddo

  enddo

deallocate(degeneracy)

!  To smooth partials Sij(k)
allocate(S(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "S"
  STOP
endif
allocate(XS(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "XS"
  STOP
endif
allocate(Sij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Sij"
  STOP
endif

!  To smooth total S(k)
do k=1, NUMBER_OF_Q_POINTS
  if (Ss(k).eq.0.0d0 .and. k.gt.1) then
    Ss(k)=-999999.0
  endif
  if (XSs(k).eq.0.0d0 .and. k.gt.1) then
    XSs(k)=-999999.0
  endif
  S(k)=Ss(k)
  XS(k)=XSs(k)
enddo

!  To smooth total S(k)
call SMOOTH(S, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)
call SMOOTH(XS, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)

do k=1, NUMBER_OF_Q_POINTS
  if (Ss(k) .eq. -999999.0) S(k)=-999999.0
  if (XSs(k) .eq. -999999.0) XS(k)=-999999.0
enddo

do i=1, NSP
  do j=1, NSP
    do k=1, NUMBER_OF_Q_POINTS
      if (Ss(k).eq.-999999.0) then
        Ss_ij(k,i,j)=-999999.0
      endif
      Sij(k,i,j)=Ss_ij(k,i,j)
    enddo
  enddo
enddo

!  Tompute FZ and BT partials
call FZBT(2)
do i=1, NSP
  do j=1, NSP
    do k=1, NUMBER_OF_Q_POINTS
      if (Sij(k,i,j) .eq. -999999.0) then
        FZSij(k,i,j)=-999999.0
        if (NSP .eq. 2) then
          do l=1, 4
            BTij(k,l)=-999999.0
          enddo
        endif
      endif
    enddo
  enddo
enddo

do i=1, NSP
  do j=1, NSP
    do k=1, NUMBER_OF_Q_POINTS
      S(k)=Ss_ij(k,i,j)
    enddo
    call SMOOTH(S, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)
    do k=1, NUMBER_OF_Q_POINTS
      Ss_ij(k,i,j)= S(k)
      if (Ss_ij(k,i,j) .eq. -999999.0) Ss_ij(k,i,j)=-999999.0
    enddo
  enddo
enddo

call WRITE_SQ(2)

002 continue

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(SAB) = COUNTER - TIME_PANEL(SAB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
  NS=cf_p(t_p)-cd_p(t_p)+1
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," S_QK allocation of ",a15)

CONTAINS

!************************************************************
!
! this subroutine computes the sine and cosine sums from the
! configuration for all q-vectors needed
!
SUBROUTINE FOURIER_TRANS

  USE PARAMETERS

  IMPLICIT NONE

  DOUBLE PRECISION :: qx, qy, qz, qtr, sini, cosi

! now compute the various fourier transforms
!
  do j=1, NUMBER_OF_QVECT

    l=AnINT((modq(j)-qvmin)/DELTA_Q)+1

    if (l .le. NUMBER_OF_Q_POINTS) then

      qx=qvectx(j)
      qy=qvecty(j)
      qz=qvectz(j)

      do i=1, NSP
      cij(i)=0.d0
      sik(i)=0.d0
      enddo

      do i=1, NA

        qtr=qx*FULLPOS(i,1,k)+qy*FULLPOS(i,2,k)+qz*FULLPOS(i,3,k)
        sini=sin(qtr)
        cosi=cos(qtr)
        sik(LOT(i))=sik(LOT(i))+sini
        cij(LOT(i))=cij(LOT(i))+cosi

      enddo

      do i=1, NSP
      do m=1, NSP

        Ss_ij(l,i,m)=Ss_ij(l,i,m) + cij(i)*cij(m) + sik(i)*sik(m)

      enddo
      enddo

   endif

  enddo

END SUBROUTINE

DOUBLE PRECISION FUNCTION FQX(TA, Q)

USE MENDELEIEV

INTEGER, INTENT(IN) :: TA
DOUBLE PRECISION, INTENT(IN) :: Q
DOUBLE PRECISION :: SINLA
DOUBLE PRECISION, PARAMETER :: PI=acos(-1.0)
!
! Acta Cryst. (1968). A24, 321
!
! SINLA = ((sin(THETA)/LAMBDA)**2
! and 2 d Sin(THETA) = LAMBDA
! so 2 d = LAMBDA / Sin(THETA)
! with d = 2 PI / Q we get:
! 4.0 PI / Q =  LAMBDA / Sin(THETA)
SINLA=(Q/(4.0*PI))**2

FQX = a1(TA)*exp(-b1(TA)*SINLA) &
    + a2(TA)*exp(-b2(TA)*SINLA) &
    + a3(TA)*exp(-b3(TA)*SINLA) &
    + a4(TA)*exp(-b4(TA)*SINLA) + c(TA)

END FUNCTION

END SUBROUTINE S_QK

