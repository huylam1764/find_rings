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

SUBROUTINE DXBC(RTYPE, RRR)

!
! Output the ring barycenter positions in OpenDX format
!

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

LOGICAL :: OUTP

INTEGER, INTENT(IN) :: RTYPE
INTEGER :: VAL

INTEGER, DIMENSION(TAILLD,NS) :: VNRING

CHARACTER (LEN=3), INTENT(IN) :: RRR
CHARACTER (LEN=15) :: NomA, NomB

VNRING(:,:)=0

NomA=''
NomA='mkdir -p dx'
call SYSTEM (NomA)
call CHARINT(NomA, RTYPE)
FILE0=''
FILE0='dx/'//'rings-bc-'//SYSTLABEL(1:LEN_TRIM(SYSTLABEL))//'-'//NomA(2:LEN_TRIM(NomA))//'-'//RRR//'.dx'
open (unit=11, file=FILE0, form='formatted', action="write", status='unknown')

minspec=1.0d0*dble(NSBG)*DELTA_T/1000
maxspec=dble(NS)*dble(NSBG)*DELTA_T/1000

if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

call WMM

write (11, 012)
write (11, *) TAILLD-2
write (11, *)
write (11, 019) TAILLD-2
do m=2, TAILLD-1
  write (11, *) m
enddo
write (11, *)
write (11, 014) TAILLD-2
do m=3, TAILLD
  call CHARINT(Nom, m)
  write (11, '(A10)') """"//Nom(2:LEN_TRIM(Nom))//" nodes"""
enddo
write (11,*)
write (11, 015)
write (11, 016)
write (11, 017)
write (11, 018)
write (11,*)

#ifdef MPI
if (RRR .eq. 'red') then
  do i=1, NSTP
    if (i .eq. 1) then
      o=1
    elseif (i .eq. NSTP) then
      o=NS
    else
      o=i*DELTA_S
    endif
    do j=3,TAILLD
      VNRING(j,o)=MPI_NRING(j,o)
    enddo
  enddo
elseif (RRR .eq. 'irr') then
  do i=1, NSTP
    if (i .eq. 1) then
      o=1
    elseif (i .eq. NSTP) then
      o=NS
    else
      o=i*DELTA_S
    endif
    do j=3,TAILLD
      VNRING(j,o)=MPI_NIRR(j,o)
    enddo
  enddo
endif
#else
if (RRR .eq. 'red') then
  do i=1, NSTP
    if (i .eq. 1) then
      o=1
    elseif (i .eq. NSTP) then
      o=NS
    else
      o=i*DELTA_S
    endif
    do j=3,TAILLD
      VNRING(j,o)=NRING(j,o)
    enddo
  enddo
elseif (RRR .eq. 'irr') then 
  do i=1, NSTP
    if (i .eq. 1) then
      o=1
    elseif (i .eq. NSTP) then
      o=NS
    else
      o=i*DELTA_S
    endif
    do j=3,TAILLD
      VNRING(j,o)=NIRR(j,o)
    enddo
  enddo
endif
#endif

do o=3, TAILLD

  n=0
  do l=1, NSTP
    n=n+VNRING(o,l)
  enddo

  if (n .eq. 0) then 
    VAL=1
  else
    VAL=n
  endif

  call CHARINT(NomB, VAL)
  call CHARINT(NomA, o)

  TEXT=OBJ//"""cbc"//NomA(2:LEN_TRIM(NomA))//CLASS3//NomB(1:LEN_TRIM(NomB))//DATAF
  write (11, *) TEXT(1:LEN_TRIM(TEXT))
  if (n .ne. 0) then
    do l=1, NSTP
      do m=1, VNRING(o,l)
!  Coordinates of the barycenters of the rings
        if (RRR .eq. 'red') then
          write (11, 001)  BARYC(o,m,1,l), BARYC(o,m,2,l), BARYC(o,m,3,l)
        elseif (RRR .eq. 'irr') then
          write (11, 001)  IBARYC(o,m,1,l), IBARYC(o,m,2,l), IBARYC(o,m,3,l)
        endif
      enddo
    enddo
  else
    write (11, 001) 0.0d0, 0.0d0, 0.0d0
  endif
  write (11, 002)
  write (11,*)
  TEXT=OBJ//"""dbc"//NomA(2:LEN_TRIM(NomA))//CLASS0//NomB(2:LEN_TRIM(NomB))//DATAF
  write (11, *) TEXT(1:LEN_TRIM(TEXT))
  if (n .ne. 0) then
    do l=1, NSTP
      if (l .eq. 1) then
        p=l
      elseif (l .eq. NSTP) then
        p=NS
      else
        p=l*DELTA_S
      endif
      do m=1, VNRING(o,l)
        write (11, '(f15.10)') dble(p)*dble(NSBG)*DELTA_T/1000
      enddo
    enddo
  else
    write (11, '(f15.10)') 0.0d0
  endif
  write (11, 002)
  write (11, *)
  write (11, *)"Object ""Baryc_field"//NomA(2:LEN_TRIM(NomA))//""" class field"
  write (11, *)"component ""positions"" ""cbc"//NomA(2:LEN_TRIM(NomA))//""""
  write (11, *)"component ""data"" ""dbc"//NomA(2:LEN_TRIM(NomA))//""""
  write (11, *)

  if (.not.PBC .or. (PBC .and. .not.DPBC)) n=0
  if (n .eq. 0) then 
    VAL=1
  else
    VAL=n*26
  endif

  call CHARINT(NomB, VAL)
  call CHARINT(NomA, o)

  TEXT=OBJ//"""bbc"//NomA(2:LEN_TRIM(NomA))//CLASS3//NomB(1:LEN_TRIM(NomB))//DATAF
  write (11, *) TEXT(1:LEN_TRIM(TEXT))
  if (n .ne. 0) then
    do l=1, NSTP
      do m=1, VNRING(o,l)
!  Coordinates of the barycenters of the rings in all 26 boxes arround the main one
        if (RRR .eq. 'red') then
          do NOA=-1, 1, 1
          do NOB=-1, 1, 1
          do NOC=-1, 1, 1
            if (NOA.eq.0 .and. NOB.eq.0 .and. NOC.eq.0) then
              OUTP=.false.
            else
              OUTP=.true.
            endif
            if(OUTP) then
              x=NOA*lvect(1,1)+NOB*lvect(2,1)+NOC*lvect(3,1)
              y=NOA*lvect(1,2)+NOB*lvect(2,2)+NOC*lvect(3,2)
              z=NOA*lvect(1,3)+NOB*lvect(2,3)+NOC*lvect(3,3)
              write (11, 001)  BARYC(o,m,1,l)+x, BARYC(o,m,2,l)+y, BARYC(o,m,3,l)+z
            endif
          enddo
          enddo
          enddo
        elseif (RRR .eq. 'irr') then
          do NOA=-1, 1, 1
          do NOB=-1, 1, 1
          do NOC=-1, 1, 1
            if (NOA.ne.0 .and. NOB.ne.0 .and. NOC .ne.0) then
              x=NOA*lvect(1,1)+NOB*lvect(2,1)+NOC*lvect(3,1)
              y=NOA*lvect(1,2)+NOB*lvect(2,2)+NOC*lvect(3,2)
              z=NOA*lvect(1,3)+NOB*lvect(2,3)+NOC*lvect(3,3)
              write (11, 001)  IBARYC(o,m,1,l)+x, IBARYC(o,m,2,l)+y, IBARYC(o,m,3,l)+z
            endif
          enddo
          enddo
          enddo
        endif
      enddo
    enddo
  else
    write (11, 001) 0.0d0, 0.0d0, 0.0d0
  endif
  write (11, 002)
  write (11,*)

  TEXT=OBJ//"""dbbc"//NomA(2:LEN_TRIM(NomA))//CLASS0//NomB(2:LEN_TRIM(NomB))//DATAF
  write (11, *) TEXT(1:LEN_TRIM(TEXT))
  if (n .ne. 0) then
    do l=1, NSTP
      if (l .eq. 1) then
        p=l
      elseif (l .eq. NSTP) then
        p=NS
      else
        p=l*DELTA_S
      endif
      do m=1, VNRING(o,l)*26
        write (11, '(f15.10)') dble(p)*dble(NSBG)*DELTA_T/1000
      enddo
    enddo
  else
    write (11, '(f15.10)') 0.0d0
  endif
  write (11, 002)
  write (11, *)

  write (11, *)"Object ""Bboxc_field"//NomA(2:LEN_TRIM(NomA))//""" class field"
  write (11, *)"component ""positions"" ""bbc"//NomA(2:LEN_TRIM(NomA))//""""
  write (11, *)"component ""data"" ""dbbc"//NomA(2:LEN_TRIM(NomA))//""""
  write (11, *)

enddo

write (11, 003)
l=0
!write (11, 004) l
!l=l+1
write (11, 005) l
l=l+1
write (11, 006) l

do o=3, TAILLD

  call CHARINT(NomA, o)
  l=l+1
  write (11, *) "member ",l," value ""Baryc_field"//NomA(2:LEN_TRIM(NomA))//""""
!  if (PBC .and. DPBC) then
    l=l+1
    write (11, *)  "member ",l," value ""Bboxc_field"//NomA(2:LEN_TRIM(NomA))//""""
!  endif
enddo

close(11)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("Object ""fullbaryc"" class group")
!004 FORMAT (" member ",I12,"  value ""liaison_box_field""")
005 FORMAT (" member ",I12,"  value ""minmax_field""")
006 FORMAT (" member ",I12,"  value ""species_field""")
012 FORMAT ("Object ""species_data"" class array type int rank 0 items 1 data follows")
014 FORMAT ("Object ""species_label"" class array type string rank 1 shape 10 items ",I2," data follows")
015 FORMAT ("Object ""species_field"" class field") 
016 FORMAT (" component ""data"" ""species_data""")
017 FORMAT (" component ""label"" ""species_label""")
018 FORMAT (" component ""mark"" ""species_mark""")
019 FORMAT ("Object ""species_mark"" class array type int rank 0 items ",I2," data follows")

END SUBROUTINE

