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

SUBROUTINE CHAINS

USE PARAMETERS

  NSUB = NSUB+1
  NTSUB=0
  NAME_SUB(NSUB) = "Chains Stat."
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

! Dynamic allocation of pointers and tables used in the "RINGS" subroutine

call ALLOCHAINS

#ifdef MPI
call CHARINT(Nom1, t_p)
NOM_TMP='tmp/evol-c-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
#else
NOM_TMP='tmp/evol-chains.dat'
#endif

open (unit=15, file=NOM_TMP, action='write', status='unknown')

do i=1, NS

  RINGSAVED(:,:,:)=0

! MD step do-loop
! write (6, '("Step N°: ",I4)') i

  o=0
  do j=1, NA

! All Atoms do-loop

    if (TLT .eq. NSP+1 .or. LOT(j) .eq. TLT) then

      o=o+1
!     condition on the nature of atom
!     write (6,*) j

      if ((ISOLATED .and. CONTC(j,i).eq.1) .or. (.not.ISOLATED .and.CONTC(j,i).gt.0 .and. CONTC(j,i).ne.2)) then

        RPAT(:) = 0
        do l=1, CONTC(j,i)

            LOA=LOT(j)
            LOB=LOT(VOISJ(l,j,i))
            if (AAAA) then
             if (LOA .ne. LOB) then
               RUNSEARCH=.false.
             else
               RUNSEARCH=.true.
             endif
            else if (ACAC) then
              if (LOA .ne. LOA) then
                RUNSEARCH=.true.
              else
                RUNSEARCH=.false.
              endif
            else
              RUNSEARCH=.true.
            endif

!         Second neighbor do-loop/ RUNSEARCH test

          if (RUNSEARCH) then

            do k=1, CONTC(j,i)
              RPAT(VOISJ(k,j,i)) = 0
            enddo
            call CREAT_LIST(j, 1)
            RPAT(j) = 1
            ANNEAUX => FIRST
            call DO_LIST(VOISJ(l,j,i),  CONTC(VOISJ(l,j,i),i))
            TAILLE=0
            RES_LIST(:)=0
            INDR(:,:)=0
            if (CONTC(VOISJ(l,j,i),i) .le. 2) then
              call INSIDE_CHAIN(i, VOISJ(l,j,i))
            endif
            call CLEAN_LIST(ANNEAUX%INDICE)

          endif
        enddo
      endif
    endif
  enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (CONSOUT) then                                                                                       !
    TEXT=''                                                                                               !
    TEXT='mkdir -p cstat/liste'                                                                           !
    call SYSTEM(TEXT)                                                                                     !
  endif                                                                                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  write (15, '(/,"Step N°: ",I4)') i
  !if (CONSOUT) write (15, '(/,"Step N°: ",I4)') i
  do l=2, TAILLC
    write (15, 002) l, dble(NRING(l,i))
    if (NRING(l,i).ne.0) then
      do m=1, NRING(l,i)
        do n=1, TAILLC
          RINGORD(l,m,n,i) = RINGSAVED(l,m,n)
        enddo
      enddo
      if (CONSOUT) then
        !do m=1, NRING(l,i)
        !  write (6, '("Chain N° ",i2," : ")', advance='no') n
        !  do n=1, m-1
        !    write (6, '(A2,i3," - ")', advance='no') LABEL(LOT(RINGSAVED(l,m,n))), RINGSAVED(l,m,n)
        !  enddo
        !  write (6, '(A2,i3)') LABEL(LOT(RINGSAVED(l,m,l))), RINGSAVED(l,m,l)
        !enddo
      endif
    endif
  enddo

enddo

close(15)

!write (6, *)
!do l=2, TAILLC
!  do i=1, NS
!    RED(i)=dble(NRING(l,i))
!  enddo
!  call MOYENNE(RED, NS, MOY)
!  call ECT_TYPE(MOY, RED, NS, ECT)
!  write (6, 003) l,  MOY, ECT, ECT
!enddo

call RECHAINS

#ifdef MPI
  if(t_p .eq. 0) then
    deallocate(MOYRED)
  endif
#else
  deallocate(MOYRED)
#endif

if (allocated(RPAT)) deallocate(RPAT)
if (allocated(RINGSAVED)) deallocate(RINGSAVED)
if (allocated(RINGORD)) deallocate(RINGORD)
if (allocated(RES_LIST)) deallocate(RES_LIST)
if (allocated(INDR)) deallocate(INDR)
if (allocated(NRING)) deallocate(NRING)
if (allocated(CONTC)) deallocate(CONTC)

#ifdef MPI
  deallocate(MPI_NRING)
#endif

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB-NTSUB) = COUNTER - TIME_PANEL(NSUB-NTSUB)
#ifdef MPI
  NOA=0
  call MPI_REDUCE(TIME_PANEL(NSUB-NTSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) then
    TIME_PANEL(NSUB-NTSUB)=NOA
    do i=0, NTSUB-1
      TIME_PANEL(NSUB-NTSUB)=TIME_PANEL(NSUB-NTSUB)-TIME_PANEL(NSUB-i)
    enddo
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif
#else
  do i=0, NTSUB-1
    TIME_PANEL(NSUB-NTSUB)=TIME_PANEL(NSUB-NTSUB)-TIME_PANEL(NSUB-i)
  enddo
#endif

001 FORMAT ("MD step N° ",i6)
002 FORMAT (i2,1(5x,f15.10))
003 FORMAT (i2,3(5x,f15.10))

END SUBROUTINE CHAINS

INTEGER FUNCTION CHECK_CHAIN(STEP_CHK)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: STEP_CHK
INTEGER :: NBRE, CHAINE

  CHECK_CHAIN = 0

  CHAINE = ANNEAUX%INDICE+1

  if (CHAINE .ge. TAILLE .and. CHAINE .le. TAILLC) then
    if (TAILLE .gt. 0) call DEL_CHAIN(TAILLE, STEP_CHK)
    TAILLE=CHAINE
    call SAVE_CHAIN(TAILLE, STEP_CHK)
    if (TBR .or. ALC) CHECK_CHAIN = 1
  endif

END FUNCTION

RECURSIVE SUBROUTINE INSIDE_CHAIN(S_IL, AI_IL)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: S_IL, AI_IL
INTEGER :: NEWAT, RES
INTERFACE
  INTEGER FUNCTION CHECK_CHAIN(STEP_CHK)
    INTEGER, INTENT(IN) :: STEP_CHK
  END FUNCTION
END INTERFACE

if (ANNEAUX%INDICE .lt. TAILLC) then

  do while (ANNEAUX%NEIGHBOR .ge. 1)

    NEWAT = VOISJ(ANNEAUX%NEIGHBOR,AI_IL,S_IL)
    if (RPAT(NEWAT) .eq. 0) then

      if (CONTC(NEWAT,S_IL) .ge. 1) then
        if (AAAA) then
          if (LOT(ANNEAUX%ELEMENT) .eq. LOT(NEWAT)) then
            ADDSPEC=.true.
          else
            ADDSPEC=.false.
          endif
        else if (ACAC) then
          if ((mod(ANNEAUX%INDICE+1,2) .eq. 0) .and. (LOT(NEWAT) .eq. LOB)) then
            ADDSPEC=.true.
          elseif ((mod(ANNEAUX%INDICE+1,2) .ne. 0) .and. (LOT(NEWAT) .eq. LOA)) then
            ADDSPEC=.true.
          else
            ADDSPEC=.false.
          endif
        else
          ADDSPEC=.true.
        endif

        if (ADDSPEC .and. ((ISOLATED .and. CONTC(NEWAT,S_IL).le.2) .or. .not.ISOLATED)) then
          call DO_LIST(NEWAT, CONTC(NEWAT,S_IL))
!       After adding the element we check the new list
          RES = CHECK_CHAIN(S_IL)
          if (TBR .or. ALC) goto 001
          if (RES.eq.0 .and. CONTC(ANNEAUX%ELEMENT,S_IL).eq.2) then
            call INSIDE_CHAIN(S_IL, ANNEAUX%ELEMENT)
            if (TBR .or. ALC) goto 001
          endif
          ANNEAUX => ANNEAUX%PAST
          deallocate(ANNEAUX%NEXT)
        endif
      endif

    endif
    ANNEAUX%NEIGHBOR = ANNEAUX%NEIGHBOR - 1

  enddo

endif

001 continue

END SUBROUTINE INSIDE_CHAIN

SUBROUTINE SAVE_CHAIN (TLES, S_SAVE)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TLES, S_SAVE
INTEGER :: idx
INTEGER, DIMENSION(:), ALLOCATABLE :: CERCLE

!IDD=TLES+IOD*TAILLE_REF

allocate(CERCLE(TLES), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CERCLE"
  STOP
endif

TMP_SAVE => FIRST

do idx=1, TLES
  CERCLE(idx)=TMP_SAVE%ELEMENT
  TMP_SAVE=>TMP_SAVE%NEXT
enddo

RES_LIST(TLES)=RES_LIST(TLES)+1
NRING(TLES,S_SAVE)=NRING(TLES,S_SAVE)+1
INDR(TLES,NRING(TLES,S_SAVE))=INDR(TLES,NRING(TLES,S_SAVE))+1
do idx=1, TLES
  RINGSAVED(TLES,NRING(TLES,S_SAVE),idx)=CERCLE(idx)
  if (idx.gt.1 .and. idx.lt.TLES) CONTC(CERCLE(idx),S_SAVE) = 0
enddo

deallocate(CERCLE)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SAVE_RING allocation of ",a15)

END SUBROUTINE

SUBROUTINE DEL_CHAIN(TLED, S_DEL)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TLED, S_DEL
INTEGER :: xdel

if (RES_LIST(TLED) .ge. 1) then
  do xdel=0, RES_LIST(TLED)-1
    do p=1, TAILLC
      RINGSAVED(TLED,NRING(TLED,S_DEL)-xdel,p)=0
    enddo
    do p=1, NUMA
      INDR(TLED,p)=0
    enddo
  enddo
  NRING(TLED,S_DEL)=NRING(TLED,S_DEL)-RES_LIST(TLED)
  RES_LIST(TLED)=0
endif

END SUBROUTINE

SUBROUTINE ALLOCHAINS

USE PARAMETERS

IMPLICIT NONE

!
! Memory allocation for chains statistics
!
if (allocated(RPAT)) deallocate(RPAT)
allocate(RPAT(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "RPAT"
  STOP
endif
if (allocated(RES_LIST)) deallocate(RES_LIST)
allocate(RES_LIST(TAILLC), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "RES_LIST"
  STOP
endif
if (allocated(NRING)) deallocate(NRING)
allocate(NRING(TAILLC,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NRING"
  STOP
endif
if (allocated(INDR)) deallocate(INDR)
allocate(INDR(TAILLC,NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDR"
  STOP
endif
if (allocated(RINGSAVED)) deallocate(RINGSAVED)
allocate(RINGSAVED(TAILLC,NUMA,TAILLC), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "RINGSAVED"
  STOP
endif
if (allocated(RINGORD)) deallocate(RINGORD)
allocate(RINGORD(TAILLC,NUMA,TAILLC,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "RINGORD"
  STOP
endif
allocate(CONTC(NA,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "CONTC"
  STOP
endif

! End of allocation / Initialisation

do i=1, TAILLC
  do j=1, NS
    NRING(i,j)=0
  enddo
enddo

do i=1, TAILLC
  do j=1, NUMA
    do k=1, TAILLC
      do l=1, NS
        RINGORD(i,j,k,l)=0
      enddo
    enddo
  enddo
enddo

do i=1, NS
  do j=1, NA
    CONTC(j,i) = CONTJ(j,i)
  enddo
enddo

if (t_p .eq. 0) write (6, '(/,13x," => Allocation of memory complete <= ")')

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ALLOCHAINS allocation of ",a15)

END SUBROUTINE ALLOCHAINS

