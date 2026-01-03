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

SUBROUTINE G_OF_R_FFT

USE PARAMETERS

IMPLICIT NONE

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: R_PFFT, GRTAB, SQTAB

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "g(r) from FFT[S(q) Debye]"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(Gr_ij(NUMBER_OF_DELTA_R,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Gr_ij"
  STOP
endif
allocate(Ggr_ij(NUMBER_OF_DELTA_R,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Ggr_ij"
  STOP
endif
allocate(GrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "GrTOT"
  STOP
endif
allocate(GgrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "GgrTOT"
  STOP
endif
allocate(XGrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "XGrTOT"
  STOP
endif
allocate(XGgrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "XGgrTOT"
  STOP
endif
allocate(Dn_ij(NUMBER_OF_DELTA_R,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Dn_ij"
  STOP
endif

allocate(R_PFFT(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "R_PFFT"
  STOP
endif

GrTOT(:)=0.0d0
XGrTOT(:)=0.0d0

do i=1, NUMBER_OF_DELTA_R
  R_PFFT(i)= 1.0 / (2.0*PI*PI*NA/VOLUME*(i-0.5)*DELTA)
enddo

call FFT_TO_GR (Ss, GrTOT)
do i=1, NUMBER_OF_DELTA_R
  GgrTOT(i)=(GrTOT(i)-1.0)*4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA
enddo

call FFT_TO_GR (XSs, XGrTOT)
do i=1, NUMBER_OF_DELTA_R
  XGgrTOT(i)=(XGrTOT(i)-1.0)*4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA
enddo

call GRSCATT(2)

allocate(GRTAB(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "GRTAB"
  STOP
endif
allocate(SQTAB(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "SQTAB"
  STOP
endif

do n=1, NSP
do m=1, NSP
  do i=1, NUMBER_OF_Q_POINTS
    SQTAB(i)=Ss_ij(i,n,m)
  enddo
  GRTAB(:)=0.0d0
  call FFT_TO_GR (SQTAB, GRTAB)
  do i=1, NUMBER_OF_DELTA_R
    Gr_ij(i,n,m)=GRTAB(i)
    Ggr_ij(i,n,m)=(Gr_ij(i,n,m)-1.0)*4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA
    Dn_ij(i,n,m)= 4.0*PI*(((i-0.5)*DELTA)**2)*DELTA*Gr_ij(i,n,m)/VOLUME
    if (i .gt. 1) Dn_ij(i,n,m)= Dn_ij(i,n,m) + Dn_ij(i-1,n,m)
  enddo
  if (n .eq. m) then
    k = (NBSPBS(n)-1)
  else
    k = NBSPBS(m)
  endif
  do i=1, NUMBER_OF_DELTA_R
    Dn_ij(i,n,m)= Dn_ij(i,n,m)*k
  enddo
enddo
enddo

if (NSP .eq. 2) call GRBT

deallocate(R_PFFT)
deallocate(GRTAB)
deallocate(SQTAB)

  call WRITE_GR(2)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," G_OF_R_FFT allocation of ",a15)

CONTAINS

SUBROUTINE FFT_TO_GR (TAB, RTAB)

USE PARAMETERS

DOUBLE PRECISION, DIMENSION(NUMBER_OF_Q_POINTS), INTENT(IN) :: TAB
DOUBLE PRECISION, DIMENSION(NUMBER_OF_DELTA_R), INTENT(INOUT) :: RTAB
LOGICAL :: GDEBUG=.false.

!if (m.eq.1 .and. n.eq.2) GDEBUG=.true.

do i=1, NUMBER_OF_DELTA_R
  RTAB(i)= 0.0d0
  do k=1, NUMBER_OF_Q_POINTS-1
    if (TAB(k) .ne. -999999.0) then
!      if (GDEBUG) write (6, '("k= ",i4,", TAB(k)= ",f20.10)') k, TAB(k)
      Phi = Q_POINT(k)*(i-0.5)*DELTA
      do l=k+1,  NUMBER_OF_Q_POINTS
        if (TAB(l) .ne. -999999.0) then
           RTAB(i) = RTAB(i) + Q_POINT(k)*(TAB(k) - 1.0)*sin(Phi)*(Q_POINT(l) - Q_POINT(k))
          exit
        endif
      enddo
!      if (GDEBUG) write (6, '("Phi= ",f15.10,", Q_POINT(k)= ",f15.10, ", Q_POINT(l)= ",f15.10)') Phi, Q_POINT(k), Q_POINT(l)
!      RTAB(i) = RTAB(i) + Q_POINT(k)*(TAB(k) - 1.0)*sin(Phi)*(Q_POINT(k+1) - Q_POINT(k))
!      if (GDEBUG) write (6, '("i= ",i4,", RTAB(i)= ",f15.10)') i, RTAB(i)
    endif
  enddo
  RTAB(i) = 1.0 + R_PFFT(i) * RTAB(i)
enddo

END SUBROUTINE

END SUBROUTINE
