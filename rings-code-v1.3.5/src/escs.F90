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

SUBROUTINE ESCS(ESCS_STEP)

!
! Edge vs. Corner sharing tetrahedra/bonds distributions
!

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

INTEGER, INTENT(IN) :: ESCS_STEP

do j=1, NA-1
  do l=j+1, NA
    if (LOT(j) .eq. LOT(l))then

      p=0
      do n=1, NSP
        p=p+LA_COUNT(j,n,ESCS_STEP)
      enddo
      if (p .eq. 4) then
        r=0
        do n=1, NSP
          r=r+LA_COUNT(l,n,ESCS_STEP)
        enddo
        if (r .eq. 4) then
          do o=1, NSP
            if (LA_COUNT(j,o,ESCS_STEP).eq.4 .and. LA_COUNT(l,o,ESCS_STEP).eq.4) then
              t=LOT(j)
              u=0
              do m=1, 4
                do n=1, 4
                  if (VOISK(j,o,m) .eq. VOISK(l,o,n)) then
                    u=u+1
                  endif
                enddo
              enddo
              if (u.eq.1) then
                CORTA(t,o)=CORTA(t,o)+1
#ifdef MPI
                if (nelem_p .gt. 1 .and. NS .ge. 1) CORNERA(t,o,ESCS_STEP)=CORNERA(t,o,ESCS_STEP)+1
#else
                if (NS .gt. 1) CORNERA(t,o,ESCS_STEP)=CORNERA(t,o,ESCS_STEP)+1
#endif
              elseif (u.eq.2) then
                EDGETA(t,o)=EDGETA(t,o)+1
#ifdef MPI
                if (nelem_p .gt. 1 .and. NS .ge. 1) EDGEA(t,o,ESCS_STEP)=EDGEA(t,o,ESCS_STEP)+1
#else
                if (NS .gt. 1) EDGEA(t,o,ESCS_STEP)=EDGEA(t,o,ESCS_STEP)+1
#endif
              elseif (u.ge.3) then
                CORTA(t,o)=CORTA(t,o)+1
                EDGETA(t,o)=EDGETA(t,o)+1
                DEFTA(t,o)=DEFTA(t,o)+1
#ifdef MPI
                if (nelem_p .gt. 1 .and. NS .ge. 1) then
#else
                if (NS .gt. 1) then
#endif
!                  CORNERA(t,o,ESCS_STEP)=CORNERA(t,o,ESCS_STEP)+1
                  EDGEA(t,o,ESCS_STEP)=EDGEA(t,o,ESCS_STEP)+1
                  DEFA(t,o,ESCS_STEP)=DEFA(t,o,ESCS_STEP)+1
                endif
              endif
            endif
          enddo
        endif
      endif
    endif
  enddo
enddo

do j=1, NA

  p=0
  do o=1, NSP
    p=p+LA_COUNT(j,o,ESCS_STEP)
  enddo

  if (p .eq. 4) then

    do o=1, NSP

      if (LA_COUNT(j,o,ESCS_STEP) .eq. 4) then

        if (DXTETRA) call FINDTETRA(ESCS_STEP)

#ifdef MPI
        if(nelem_p .gt. 1 .and. NS .ge. 1) TDSA(LOT(j),o,ESCS_STEP)=TDSA(LOT(j),o,ESCS_STEP)+1
#else
        if(NS .gt. 1) TDSA(LOT(j),o,ESCS_STEP)=TDSA(LOT(j),o,ESCS_STEP)+1
#endif
        TDA(LOT(j),o) = TDA(LOT(j),o)+1

      endif

    enddo

  endif

enddo 

END SUBROUTINE ESCS

SUBROUTINE EESCS

USE PARAMETERS

IMPLICIT NONE

allocate (ETYPEA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "ETYPEA"
  STOP
endif
allocate (CTYPEA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CTYPEA"
  STOP
endif
allocate (DETYPEA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "DETYPEA"
  STOP
endif
allocate (ETDA(NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "ETDA"
  STOP
endif

ETYPEA(:,:)=0.0d0
CTYPEA(:,:)=0.0d0
DETYPEA(:,:)=0.0d0
ETDA(:,:)=0.0d0

allocate(MTABL(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MTABL"
  STOP
endif

do j=1, NSP
  do o=1, NSP

    do i=1, NS
      MTABL(i)=EDGEA(j,o,i)
    enddo
    z=0.0d0
    call MOYENNE(MTABL, NS, z)
    call ECT_TYPE(z, MTABL, NS, ETYPEA(j,o))

    do i=1, NS
      MTABL(i)=CORNERA(j,o,i)
    enddo
    z=0.0d0
    call MOYENNE(MTABL, NS, z)
    call ECT_TYPE(z, MTABL, NS, CTYPEA(j,o))

    do i=1, NS
      MTABL(i)=DEFA(j,o,i)
    enddo
    z=0.0d0
    call MOYENNE(MTABL, NS, z)
    call ECT_TYPE(z, MTABL, NS, DETYPEA(j,o))
    
    do i=1, NS
      MTABL(i)=TDSA(j,o,i)
    enddo
    call MOYENNE(MTABL, NS, z)
    call ECT_TYPE(z, MTABL, NS, ETDA(j,o))

  enddo
enddo

deallocate(MTABL)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," EESCS allocation of ",a15)

END SUBROUTINE
