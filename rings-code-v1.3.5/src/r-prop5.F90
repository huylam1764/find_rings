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

SUBROUTINE RINGS_PROP5(RPT, TPRNG)

!
! Advanced properties from ring statistics part 5
!

USE PARAMETERS

LOGICAL :: FFT

INTEGER :: NST
INTEGER, INTENT(IN) :: RPT

CHARACTER (LEN=3), INTENT(IN) :: TPRNG

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  call CHARINT(Nom, RPT)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  NAME_SUB(NSUB) = "    RP5: s(q) of n-rings "//Nom(2:LEN_TRIM(Nom))//" "//TPRNG
  TIME_PANEL(NSUB) = COUNTER

if (.not.RING_P2 .and. .not.RING_P3 .and. .not.RING_P4) then
  call COMP_Q_VAL_FULL
endif

! The value NUMBER_OF_Q_POINTS is obtained in the SQKBRNGS subroutine
! after the run of the COMPQVAL subroutine

allocate(FULLSQP(TAILLD,NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "FSQP"
  STOP
endif
allocate(FULLSQ(TAILLD,NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "FULLSQ"
  STOP
endif
allocate(S(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "S"
  STOP
endif

FULLSQ(:,:)=0.0d0
FULLSQP(:,:,:,:)=0.0d0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
do o=3, TAILLD             ! TAILLD DO LOOP !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  allocate(POA(o,3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "POA"
    STOP
  endif

  NSI=0
  NST=0
  do p=1, NS

    if (TPRNG .eq. 'red') then

      if (NRING(o,p) .ne. 0) then
        NST=NST+NRING(o,p)
        FFT=.true.
      else
        FFT=.false.
      endif

    elseif (TPRNG .eq. 'irr') then

      if (NIRR(o,p) .ne. 0) then
        NST=NST+NIRR(o,p)
        FFT=.true.
      else
        FFT=.false.
      endif

    endif

    if (FFT) then
      NSI=NSI+1
      call SKRNGISO(o, p, TPRNG)
    endif

  enddo

  if (NSI .ne. O) then

! The evaluation of the NORM_FACT can be discuss 
! depending of the number of chemical species
! here we make the approx that there is the same proportion 
! of each chemical species in each ring of size 'o'

    NORM_FACT=0.0d0
    do m=1, NSP
      NORM_FACT=NORM_FACT + dble(NST*o)*NSCATTL(m)**2/dble(NSP)
    enddo

    do j=1, NUMBER_OF_Q_POINTS

      do k=1, NSP
      do l=1, NSP
        FULLSQ(o,j)=FULLSQ(o,j)+FULLSQP(o,j,k,l)*NSCATTL(k)*NSCATTL(l)
      enddo
      enddo
      FULLSQ(o,j)=FULLSQ(o,j)/(NORM_FACT*degeneracy(j))

      do k=1, NSP
      do l=1, NSP
        FULLSQP(o,j,k,l)=FULLSQP(o,j,k,l)/(degeneracy(j)*NST*o)
      enddo
      enddo

    enddo

!     Now we compute the total structure factor for each 
!     size of ring, curves are smoothed
    do i=1, NSP
      do j=1, NSP
        do k=1, NUMBER_OF_Q_POINTS
          S(k)=FULLSQP(o,k,i,j)
        enddo
        call SMOOTH(S, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)
        do k=1, NUMBER_OF_Q_POINTS
          FULLSQP(o,k,i,j)=S(k)
        enddo
      enddo
    enddo
    do k=1, NUMBER_OF_Q_POINTS
       S(k)=FULLSQ(o,k)
    enddo
    call SMOOTH(S, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)
    do k=1, NUMBER_OF_Q_POINTS
      FULLSQ(o,k)=S(k)
    enddo

  endif

  deallocate(POA)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
enddo                      ! TAILLD DO LOOP !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

deallocate(S)
deallocate(degeneracy)
deallocate(qvectx)
deallocate(qvecty)
deallocate(qvectz)
deallocate(modq)

! At the end we compute the BT and FZ partials

allocate(FULLFZQ(TAILLD,NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "FULLFZQ"
  STOP
endif
allocate(FULLBTQ(TAILLD,NUMBER_OF_Q_POINTS,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "FULLBTQ"
  STOP
endif
FULLFZQ(:,:,:,:)=0.0d0
FULLBTQ(:,:,:)=0.0d0

allocate(Sij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-1), RPT, "Ssij"
  STOP
endif
Sij(:,:,:)=0.0d0

do o=3, TAILLD

  do i=1, NUMBER_OF_Q_POINTS
  do j=1, NSP
  do k=1, NSP
    Sij(i,j,k)=FULLSQP(o,i,j,k)
  enddo
  enddo
  enddo

  call FZBT(4)

  do i=1, NUMBER_OF_Q_POINTS

    do j=1, NSP
      do k=1, NSP
        FULLFZQ(o,i,j,k)=FZSij(i,j,k)
      enddo
    enddo

    if (NSP .eq. 2) then 
      do j=1, 3
        FULLBTQ(o,i,j)=BTij(i,j)
      enddo
    endif

  enddo

  deallocate(FZSij)
  if (NSP .eq. 2) deallocate(BTij)

enddo

deallocate(Sij)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI
  NOA=0
  call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) TIME_PANEL(NSUB)=NOA
#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ",a15," ",i3," allocation of ",a15)

END SUBROUTINE
