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

SUBROUTINE CHEMISTRY

!
! Density, number density, concentrations, empirical formula
!

USE PARAMETERS

IMPLICIT NONE

INTEGER :: REF1, REF2, REF3

LOGICAL :: UNCLEAR

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Chemistry"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(VOL_DENSITY(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "VOL_DENSITY"
  STOP
endif
allocate(Xi(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Xi"
  STOP
endif
allocate(INDEX_FORM(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDEX_FORM"
  STOP
endif

  if (DATA_FORM .eq. 'ANI' .or. DATA_FORM .eq. 'MSF') then
    call READ_ANI(1)
  elseif (DATA_FORM .eq. 'TRJ') then
    call READ_TRJ(1)
  elseif (DATA_FORM .eq. 'VAS') then
    call READ_VAS(1)
  elseif (DATA_FORM .eq. 'PDB') then
    call READ_PDB
  endif

!
! Evaluation of the volumic densities
! Calcul des densités volumiques
!


  REAL_DENSITY=0.0d0
  do i=1, NSP

    VOL_DENSITY(i) = dble(NBSPBS(i))/VOLUME           ! Densité volumique 
    REAL_DENSITY=REAL_DENSITY+NBSPBS(i)*MASS(i)

  enddo

  TOTAL_DENSITY = dble(NA)/VOLUME
  REAL_DENSITY=REAL_DENSITY/AVOGADRO
  REAL_DENSITY=REAL_DENSITY/VOLUME
  REAL_DENSITY=REAL_DENSITY*10

!
! Evalution of Xi number fraction of species i
!
!

  do k=1, NSP

    Xi(k) = dble(NBSPBS(k)) / dble(NA)

  enddo


!
! Deterlination of the Formula 
! Détermination de la formule brute
!

allocate(REFP(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "REFP"
  STOP
endif

do i=1, NSP
  REFP(i)=NBSPBS(i)
enddo

  do i=1, NSP

    if (i .eq. 1)then

      REF1=NBSPBS(i)
      REF2=i

    else

      REF3=REF1
      REF1=min(NBSPBS(i),REF1)
      if (REF3 .ne. REF1) REF2=i

    endif

  enddo

  UNCLEAR=.true.
  l=1
  do while (UNCLEAR)

    UNCLEAR=.false.
    do i=1, NSP

      m=1
      do while (mod(m*REFP(i),REF1) .ne. 0)
        m=m+1
      enddo
      if (i .ne. REF2) then
        INDEX_FORM(i)=m*REFP(i)/REF1
        UNCLEAR=.true.
      else
        INDEX_FORM(i)=REFP(i)/NBSPBS(i)
      endif

    enddo

    if (UNCLEAR) then

      UNCLEAR=.false.
      do i=1, NSP
        do j=1, NSP
          if (j .ne. i) then
            y=dble(INDEX_FORM(i))/dble(INDEX_FORM(j))
            z=dble(NBSPBS(i))/dble(NBSPBS(j))
            if (y .ne. z) UNCLEAR=.true.
          endif
        enddo
      enddo
      if (UNCLEAR) then
        REFP=REFP/l
        l=l+1
        REFP=REFP*l
      endif

    endif

  enddo

deallocate(REFP)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)

if (t_p .eq. 0) then

  TIME_PANEL(NSUB)=NOA

endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," CHEMISTRY allocation of ",a15)

END SUBROUTINE
