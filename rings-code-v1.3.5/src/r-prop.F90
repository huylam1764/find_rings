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

SUBROUTINE RINGS_PROP(RPT, IDPT)

!
! Advanced properties from ring statistics part 1
!

USE PARAMETERS

INTEGER, INTENT(IN) :: RPT
CHARACTER (LEN=3), INTENT(IN) :: IDPT

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  call CHARINT(Nom, RPT)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  NAME_SUB(NSUB) = "    RP1 "//Nom(2:LEN_TRIM(Nom))//" "//IDPT
  TIME_PANEL(NSUB) = COUNTER

! Chemical composition
call CHEMCOMPO(RPT,IDPT)

! "Rayon" 
call RADMOY(RPT,IDPT)
!write (6,*) 'Radmoy ok'

! D11 et D22
call DIJIIJJ(RPT,IDPT)
!write (6,*) 'Dij ok'

! Coordination
call COORDIJIIJJ(RPT,IDPT)
!write (6,*) 'Coord ok'

! Angles moyens
call ANGIJIIJJ(RPT,IDPT)
!write (6,*) 'Angles ok'

! Diedres moyens
call DIEDRIJIIJJ(RPT,IDPT)
!write (6,*) 'Diedres ok'

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
endif

#endif

END SUBROUTINE RINGS_PROP

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE CHEMCOMPO !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE CHEMCOMPO(RNG, IDNG)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG

allocate(RINGNSP(TAILLD,0:TAILLD,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, RNG, "RINGNSP"
  STOP
endif

RINGNSP(:,:,:)=0.0d0

if (IDNG .eq. 'red') then
  do i=1, NS
    do l=3, TAILLD
      if (NRING(l,i) .ne. 0) then
        do k=1, NRING(l,i)
          do n=1, NSP
            o=0
            do m=1, l
              if (LOT(RINGORD(l,k,m,i)) .eq. n) o=o+1
            enddo
            RINGNSP(l,o,n)=RINGNSP(l,o,n)+1.0
          enddo
        enddo
      endif
    enddo
  enddo
elseif (IDNG .eq. 'irr') then
  do i=1, NS
    do l=3, TAILLD
      if (NIRR(l,i) .ne. 0) then
        do j=1, NIRR(l,i)
          k=LIRR(l,j,i)
          do n=1, NSP
            o=0
            do m=1, l
              if (LOT(RINGORD(l,k,m,i)) .eq. n) o=o+1
            enddo
            RINGNSP(l,o,n)=RINGNSP(l,o,n)+1.0
          enddo
        enddo
      endif
    enddo
  enddo
endif


001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," CHEMCOMPO ",i3," allocation of ",a15)

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE RADMOY !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE RADMOY(RNG, IDNG)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG
CHARACTER (LEN=20) :: NFILR

allocate(DISTLFULL(TAILLD,TAILLE_REF*NS*NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DISTLFULL"
  STOP
endif
allocate(NUMFULL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "NUMFULL"
  
STOP
endif

DISTLFULL(:,:)=0.0d0
NUMFULL(:)=0

#ifdef MPI
call CHARINT(NOM1, t_p)
NFILR="l"//IDNG//RIF(RNG)(1:LEN_TRIM(RIF(RNG)))//"-"//NOM1(2:LEN_TRIM(NOM1))
#else
NFILR="l"//IDNG//RIF(RNG)(1:LEN_TRIM(RIF(RNG)))
#endif
open (unit=12, file=NFILR, action='write', status='unknown')

do i=1, NS

  write (12, '("Step ",I4)') i
  do l=3, TAILLD

    if (NRING(l,i) .ne. 0) then

      if (mod(l,2) .eq. 0) then
        m=l/2
      else
        m=l/2+1       
      endif

      write (12, '("Size ",i4," nodes")') l

      if (IDNG .eq. 'red') then

        do j=1, NRING(l,i)
        do n=1, m

          NOA=RINGORD(l,j,n,i)
          write (12, '(I4,2x)', advance='no') NOA
          NOB=RINGORD(l,j,n+l/2,i)

          call CALCRIJ(NOA, NOB, i, i)

          NUMFULL(l)=NUMFULL(l)+1
          DISTLFULL(l,NUMFULL(l))=Dij

        enddo
        enddo

      elseif (IDNG .eq. 'irr') then

        do j=1, NIRR(l,i)

          k=LIRR(l,j,i)

          do n=1, m

            NOA=RINGORD(l,k,n,i)
            write (12, '(I4,2x)', advance='no') NOA
            NOB=RINGORD(l,k,n+l/2,i)

            call CALCRIJ(NOA, NOB, i, i)

            NUMFULL(l)=NUMFULL(l)+1
            DISTLFULL(l,NUMFULL(l))=Dij

          enddo
          write (12,*)

        enddo
        write (12,*)

      endif

    endif

  enddo
  write (12,*)

enddo

close(12)

allocate(DISTL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DISTL"
  STOP
endif
allocate(ETDISTL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ETDISTL"
  STOP
endif

DISTL(:)=0.0d0
ETDISTL(:)=0.0d0

do l=3, TAILLD

  if (NUMFULL(l) .ne. 0) then

    allocate (MTABL(NUMFULL(l)), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, RNG, "MTABL 1"
      STOP
    endif

    do i=1, NUMFULL(l)
      MTABL(i)=DISTLFULL(l,i)
    enddo

    call MOYENNE(MTABL, NUMFULL(l), DISTL(l))
    call ECT_TYPE(DISTL(l), MTABL, NUMFULL(l), ETDISTL(l))

    deallocate(MTABL)

  endif

enddo

deallocate(NUMFULL)
deallocate(DISTLFULL)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," RADMOY ",i3," allocation of ",a15)

END SUBROUTINE RADMOY

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE DIJIIJJ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE DIJIIJJ(RNG, IDNG)

! D12 et D1NUMA

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG

allocate(DISTIJFULL(TAILLD,NSP,NSP,TAILLE_REF*NS*NUMA/2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DISTIJFULL"
  STOP
endif
allocate(CNUMFULL(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "CNUMFULL"
  STOP
endif

CNUMFULL(:,:,:)=0
DISTIJFULL(:,:,:,:)=0.0d0

do i=1, NS
do l=3, TAILLD

  if (NRING(l,i) .ne. 0) then

    if (IDNG .eq. 'red') then

      do j=1, NRING(l,i)

        do k=1, l

          NOA=RINGORD(l,j,k,i)
          if (k .eq. l) then
            NOB=RINGORD(l,j,1,i)
            NOC=RINGORD(l,j,2,i)
          elseif (k .eq. l-1)then
            NOB=RINGORD(l,j,k+1,i)
            NOC=RINGORD(l,j,1,i)
          else
            NOB=RINGORD(l,j,k+1,i)
            NOC=RINGORD(l,j,k+2,i)
          endif

          call CALCRIJ(NOA,NOB,i,i)
          CNUMFULL(l,LOT(NOA),LOT(NOB))=CNUMFULL(l,LOT(NOA),LOT(NOB))+1
          DISTIJFULL(l,LOT(NOA),LOT(NOB),CNUMFULL(l,LOT(NOA),LOT(NOB)))=Dij

          call CALCRIJ(NOA,NOC,i,i)
          CNUMFULL(l,LOT(NOA),LOT(NOC))=CNUMFULL(l,LOT(NOA),LOT(NOC))+1
          DISTIJFULL(l,LOT(NOA),LOT(NOC),CNUMFULL(l,LOT(NOA),LOT(NOC)))=Dij

        enddo

      enddo

    elseif(IDNG .eq. 'irr') then

      do j=1, NIRR(l,i)

        k=LIRR(l,j,i)

        do n=1, l

          NOA=RINGORD(l,k,n,i)
          if (n .eq. l) then
            NOB=RINGORD(l,k,1,i)
            NOC=RINGORD(l,k,2,i)
          elseif (n .eq. l-1)then
            NOB=RINGORD(l,k,n+1,i)
            NOC=RINGORD(l,k,1,i)
          else
            NOB=RINGORD(l,k,n+1,i)
            NOC=RINGORD(l,k,n+2,i)
          endif

          call CALCRIJ(NOA,NOB,i,i)
          CNUMFULL(l,LOT(NOA),LOT(NOB))=CNUMFULL(l,LOT(NOA),LOT(NOB))+1
          DISTIJFULL(l,LOT(NOA),LOT(NOB),CNUMFULL(l,LOT(NOA),LOT(NOB)))=Dij

          call CALCRIJ(NOA,NOC,i,i)
          CNUMFULL(l,LOT(NOA),LOT(NOC))=CNUMFULL(l,LOT(NOA),LOT(NOC))+1
          DISTIJFULL(l,LOT(NOA),LOT(NOC),CNUMFULL(l,LOT(NOA),LOT(NOC)))=Dij

        enddo

      enddo

    endif

  endif

enddo
enddo

allocate(DISTIJ(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DISTIJ"
  STOP
endif
allocate(ETDISTIJ(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ETDISTIJ"
  STOP
endif

DISTIJ(:,:,:)=0.0d0
ETDISTIJ(:,:,:)=0.0d0

do l=3, TAILLD
do n=1, NSP
do m=1, NSP

  if (CNUMFULL(l,n,m) .ne. 0) then

    allocate (MTABL(CNUMFULL(l,n,m)), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, RNG, "MTABL 1"
      STOP
    endif

    do i=1, CNUMFULL(l,n,m)
      MTABL(i)=DISTIJFULL(l,n,m,i)
    enddo

    call MOYENNE(MTABL, CNUMFULL(l,n,m), DISTIJ(l,n,m))
    call ECT_TYPE(DISTIJ(l,n,m), MTABL, CNUMFULL(l,n,m), ETDISTIJ(l,n,m))

    deallocate(MTABL)

  endif

enddo
enddo
enddo

deallocate(DISTIJFULL)
deallocate(CNUMFULL)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DIJIIJJ ",i3," allocation of ",a15)

END SUBROUTINE DIJIIJJ

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE COORDIJIIJJ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE COORDIJIIJJ(RNG, IDNG)

! Coordination

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG

allocate(COORDINGFULL(TAILLD,NSP,NSP,TAILLE_REF*NS*NUMA/2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "COORDINGFULL"
  STOP
endif
allocate(CNUMFULL(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "CNUMFULL"
  STOP
endif

COORDINGFULL(:,:,:,:)=0
CNUMFULL(:,:,:)=0

do i=1, NS
do l=3, TAILLD

  if (NRING(l,i) .ne. 0) then

    if (IDNG .eq. 'red') then

      do j=1, NRING(l,i)
        do m=1, l

          NOA=RINGORD(l,j,m,i)
          do k=1, NSP
            CNUMFULL(l,LOT(NOA),k)=CNUMFULL(l,LOT(NOA),k)+1
            COORDINGFULL(l,LOT(NOA),k,CNUMFULL(l,LOT(NOA),k))=LA_COUNT(NOA,k,i)
          enddo

        enddo
      enddo

    elseif (IDNG .eq. 'irr') then

      do j=1, NIRR(l,i)

        k=LIRR(l,j,i)
        do m=1, l

          NOA=RINGORD(l,k,m,i)
          do n=1, NSP
            CNUMFULL(l,LOT(NOA),n)=CNUMFULL(l,LOT(NOA),n)+1
            COORDINGFULL(l,LOT(NOA),n,CNUMFULL(l,LOT(NOA),n))=LA_COUNT(NOA,n,i)
          enddo

        enddo

      enddo

    endif

  endif

enddo
enddo

allocate(COORDING(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "COORDING"
  STOP
endif
allocate(ETCOORDING(TAILLD,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ETCOORDING"
  STOP
endif

COORDING(:,:,:)=0.0d0
ETCOORDING(:,:,:)=0.0d0

do l=3, TAILLD
do n=1, NSP
do m=1, NSP

  if (CNUMFULL(l,n,m) .ne. 0) then

    allocate (MTABL(CNUMFULL(l,n,m)), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, RNG, "MTABL 1"
      STOP
    endif

    do i=1, CNUMFULL(l,n,m)
      MTABL(i)=dble(COORDINGFULL(l,n,m,i))
    enddo

    call MOYENNE(MTABL, CNUMFULL(l,n,m), COORDING(l,n,m))
    call ECT_TYPE(COORDING(l,n,m), MTABL, CNUMFULL(l,n,m), ETCOORDING(l,n,m))

    deallocate(MTABL)

  endif

enddo
enddo
enddo

deallocate(COORDINGFULL)
deallocate(CNUMFULL)

001 FORMAT (/," Allocation Problem -> No space left ?! node ",i3," COORDIJIIJJ ",i3," allocation of ",a15)

END SUBROUTINE COORDIJIIJJ

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE ANGIJIIJJ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE ANGIJIIJJ(RNG, IDNG)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG

! Angles

allocate(ANGULARFULL(TAILLD,NSP,TAILLE_REF*NS*NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ANGULARFULL"
  STOP
endif
allocate(BNUMFULL(TAILLD,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "BNUMFULL"
  STOP
endif

ANGULARFULL(:,:,:)=0
BNUMFULL(:,:)=0

do i=1, NS
do l=3, TAILLD

  if (NRING(l,i) .ne. 0) then

    if(IDNG .eq. 'red') then

      do j=1, NRING(l,i)
      do m=1, l

        NOA=RINGORD(l,j,m,i)

        if (m .eq. 1) then
           call ANGIJK(RINGORD(l,j,l,i), NOA, RINGORD(l,j,m+1,i), i)
        elseif (m .le. l-1) then
           call ANGIJK(RINGORD(l,j,m-1,i), NOA, RINGORD(l,j,m+1,i), i)
        else
           call ANGIJK(RINGORD(l,j,m-1,i), NOA, RINGORD(l,j,1,i), i)
        endif

        BNUMFULL(l,LOT(NOA))=BNUMFULL(l,LOT(NOA))+1
        ANGULARFULL(l,LOT(NOA),BNUMFULL(l,LOT(NOA)))=TETA

      enddo
      enddo

    elseif(IDNG .eq. 'irr') then

      do j=1, NIRR(l,i)

        k=LIRR(l,j,i)

        do m=1, l

          NOA=RINGORD(l,k,m,i)

          if (m .eq. 1) then
            call ANGIJK(RINGORD(l,k,l,i), NOA, RINGORD(l,k,m+1,i), i)
          elseif (m .le. l-1) then
            call ANGIJK(RINGORD(l,k,m-1,i), NOA, RINGORD(l,k,m+1,i), i)
          else
            call ANGIJK(RINGORD(l,k,m-1,i), NOA, RINGORD(l,k,1,i), i)
          endif

          BNUMFULL(l,LOT(NOA))=BNUMFULL(l,LOT(NOA))+1
          ANGULARFULL(l,LOT(NOA),BNUMFULL(l,LOT(NOA)))=TETA

        enddo

      enddo

    endif

  endif

enddo
enddo

allocate(ANGULAR(TAILLD,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ANGULAR"
  STOP
endif
allocate(ETANGULAR(TAILLD,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ETANGULAR"
  STOP
endif

ANGULAR(:,:)=0.0d0
ETANGULAR(:,:)=0.0d0

do l=3, TAILLD
do n=1, NSP

  if (BNUMFULL(l,n) .ne. 0) then

    allocate (MTABL(INT(BNUMFULL(l,n))), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, RNG, "MTABL 1"
      STOP
    endif

    do i=1, BNUMFULL(l,n)
      MTABL(i)=ANGULARFULL(l,n,i)
    enddo

    call MOYENNE(MTABL, BNUMFULL(l,n), ANGULAR(l,n))
    call ECT_TYPE(ANGULAR(l,n), MTABL, BNUMFULL(l,n), ETANGULAR(l,n))

    deallocate(MTABL)

  endif

enddo
enddo

deallocate(ANGULARFULL)
deallocate(BNUMFULL)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ANGIJIIJJ ",i3," allocation of ",a15)

END SUBROUTINE ANGIJIIJJ

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE DIEDRIJIIJJ !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE DIEDRIJIIJJ(RNG, IDNG)

! Dièdres

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER (LEN=3), INTENT(IN) :: IDNG

allocate(DIEDRALFULL(TAILLD,TAILLE_REF*NS*NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DIEDRALFULL"
  STOP
endif
allocate(NUMFULL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "BNUMFULL"
  STOP
endif

DIEDRALFULL(:,:)=0
NUMFULL(:)=0

do i=1, NS
do l=3, TAILLD

  if (NRING(l,i) .ne. 0) then

    if (IDNG .eq. 'red') then

      do j=1, NRING(l,i)
      do n=1, l

        NOA=RINGORD(l,j,n,i)

        if (n .le. l-3) then

          NOB=RINGORD(l,j,n+1,i)
          NOC=RINGORD(l,j,n+2,i)
          NOD=RINGORD(l,j,n+3,i)
          call DIEDRE(NOA, NOB, NOC, NOD, i)

        elseif (n .eq. l-2) then

          NOB=RINGORD(l,j,n+1,i)
          NOC=RINGORD(l,j,n+2,i)
          NOD=RINGORD(l,j,1,i)
          call DIEDRE(NOA, NOB, NOC, NOD, i)

        elseif (n .eq. l-1) then

          NOB=RINGORD(l,j,n+1,i)
          NOC=RINGORD(l,j,1,i)
          NOD=RINGORD(l,j,2,i) 
          call DIEDRE(NOA, NOB, NOC, NOD, i)

        else

          NOB=RINGORD(l,j,1,i)
          NOC=RINGORD(l,j,2,i)
          NOD=RINGORD(l,j,3,i)
          call DIEDRE(NOA, NOB, NOC, NOD, i)

        endif

        NUMFULL(l)=NUMFULL(l)+1
        DIEDRALFULL(l,NUMFULL(l))=TETA

      enddo
      enddo

    elseif (IDNG .eq. 'irr') then

      do j=1, NIRR(l,i)

        k=LIRR(l,j,i)

        do n=1, l

          NOA=RINGORD(l,k,n,i)

          if (n .le. l-3) then

            NOB=RINGORD(l,k,n+1,i)
            NOC=RINGORD(l,k,n+2,i)
            NOD=RINGORD(l,k,n+3,i)
            call DIEDRE(NOA, NOB, NOC, NOD, i)

          elseif (n .eq. l-2) then

            NOB=RINGORD(l,k,n+1,i)
            NOC=RINGORD(l,k,n+2,i)
            NOD=RINGORD(l,k,1,i)
            call DIEDRE(NOA, NOB, NOC, NOD, i)

          elseif (n .eq. l-1) then

            NOB=RINGORD(l,k,n+1,i)
            NOC=RINGORD(l,k,1,i)
            NOD=RINGORD(l,k,2,i)
           call DIEDRE(NOA, NOB, NOC, NOD, i)

          else

            NOB=RINGORD(l,k,1,i)
            NOC=RINGORD(l,k,2,i)
            NOD=RINGORD(l,k,3,i)
            call DIEDRE(NOA, NOB, NOC, NOD, i)

          endif

          NUMFULL(l)=NUMFULL(l)+1
          DIEDRALFULL(l,NUMFULL(l))=TETA

        enddo

      enddo

    endif

  endif

enddo
enddo

allocate(DIEDRAL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "DIEDRAL"
  STOP
endif
allocate(ETDIEDRAL(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RNG, "ETDIEDRAL"
  STOP
endif

DIEDRAL(:)=0.0d0
ETDIEDRAL(:)=0.0d0

do l=3, TAILLD

  if (NUMFULL(l) .ne. 0) then

    allocate (MTABL(NUMFULL(l)), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, RNG, "MTABL 1"
      STOP
    endif

    do i=1, NUMFULL(l)
      MTABL(i)=DIEDRALFULL(l,i)
    enddo

    call MOYENNE(MTABL, NUMFULL(l), DIEDRAL(l))
    call ECT_TYPE(DIEDRAL(l), MTABL, NUMFULL(l), ETDIEDRAL(l))

    deallocate(MTABL)

  endif

enddo

deallocate(DIEDRALFULL)
deallocate(NUMFULL)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DIEDRIJIIJJ ",i3," allocation of ",a15)

END SUBROUTINE DIEDRIJIIJJ
