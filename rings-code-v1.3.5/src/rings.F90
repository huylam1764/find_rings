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

SUBROUTINE SETUP_CPAT_VPAT (STR, NATO)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: STR, NATO
INTEGER :: RAB, RAC, RAD

do RAB=1, NATO
  CPAT(RAB) = 0
  if (CONTJ(RAB,STR) .gt. 1) then
    RAC = 0
    do RAD=1, CONTJ(RAB,STR)
      if (CONTJ(VOISJ(RAD,RAB,STR),STR) .gt. 1) then
        RAC=RAC+1
        VPAT(RAB,RAC) = VOISJ(RAD,RAB,STR)
      endif
    enddo
    if (RAC .ge. 2) then
      CPAT(RAB) = RAC
    endif
  endif
enddo

END SUBROUTINE

SUBROUTINE END_THIS_RING_STAT (RSTAT)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: RSTAT

if (CONSOUT .and. allocated(POA)) deallocate(POA)

if (allocated(APNA)) deallocate(APNA)
if (allocated(RINGSAVED)) deallocate(RINGSAVED)
if (allocated(RES_LIST)) deallocate(RES_LIST)
if (allocated(INDR)) deallocate(INDR)
if (allocated(CPAT)) deallocate(CPAT)
if (allocated(VPAT)) deallocate(VPAT)
if (allocated(RPAT)) deallocate(RPAT)

if (.not. ALC) then

  call RECRINGS(RSTAT)

  if (CALC_RPROP) then

! Compute ring's forming atoms properties
    call DATARINGS(RSTAT, 'red')
    if (RSTAT .gt. 0 .and. RSTAT .lt. 5) call DATARINGS(RSTAT, 'irr')
    if (RING_P3) then
      if (allocated(ATPNA)) deallocate(ATPNA)
    endif
  endif

endif

#ifdef MPI
  if(t_p .eq. 0) then
    if (allocated(MOYRED)) deallocate(MOYRED)
    if (allocated(MOYPUR)) deallocate(MOYPUR)
  endif
#else
  if (allocated(MOYRED)) deallocate(MOYRED)
  if (allocated(MOYPUR)) deallocate(MOYPUR)
#endif

if (allocated(RINGORD)) deallocate(RINGORD)
if (allocated(NIRR)) deallocate(NIRR)
if (allocated(LIRR)) deallocate(LIRR)
if (allocated(NIRRAT)) deallocate(NIRRAT)
if (allocated(INDRAT)) deallocate(INDRAT)
if (allocated(INDRING)) deallocate(INDRING)
if (allocated(NRING)) deallocate(NRING)

#ifdef MPI
  if (allocated(MPI_NRING)) deallocate(MPI_NRING)
  if (allocated(MPI_NIRR)) deallocate(MPI_NIRR)
  if (allocated(MPI_INDRAT)) deallocate(MPI_INDRAT)
  if (allocated(MPI_NIRRAT)) deallocate(MPI_NIRRAT)
#endif

  if (RSTAT .lt. 5) then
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
  endif

END SUBROUTINE

SUBROUTINE RINGS

USE PARAMETERS

IMPLICIT NONE

  NSUB = NSUB+1
  NTSUB=0
  NAME_SUB(NSUB) = "King's S.P. rings"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

! Dynamic allocation of pointers and tables used in the "RINGS" subroutine

call ALLOCRINGS

#ifdef MPI
call CHARINT(Nom1, t_p)
NOM_TMP='tmp/evol-r1-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  NOM_BARYC='tmp/baryc-r1-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'          !
  IRR_BARYC='tmp/baryc-r1-'//Nom1(2:LEN_TRIM(Nom1))//'-irr.dat'      !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#else
NOM_TMP='tmp/evol-r1.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  NOM_BARYC='tmp/baryc-r1.dat'                                       !
  IRR_BARYC='tmp/baryc-r1-irr.dat'                                   !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#endif

open (unit=15, file=NOM_TMP, action='write', status='unknown')
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  open (unit=16, file=NOM_BARYC, action='write', status='unknown')   !
  open (unit=17, file=IRR_BARYC, action='write', status='unknown')   !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


do i=1, NS

  RINGSAVED(:,:,:)=0

  call SETUP_CPAT_VPAT (i, NA)

  o=0
  do j=1, NA

    if (TLT .eq. NSP+1 .or. LOT(j) .eq. TLT) then

      o=o+1
      RPAT(:) = 0
      APNA(:) = 0
      MINAT=TAILLD
      MAXAT=1
      SAUT=.true.

      do l=1, CPAT(j)-1

        do m=l+1, CPAT(j)

          if (ABAB) then
            LOA=LOT(j)
            LOB=LOT(VPAT(j,l))
            LOC=LOT(VPAT(j,m))
            if ((LOB .ne. LOA) .and. (LOC .ne. LOA) .and. (LOB .eq. LOC)) then
              RUNSEARCH=.true.
            else
              RUNSEARCH=.false.
            endif
          else
            RUNSEARCH=.true.
          endif

          if (RUNSEARCH) then

            FOUND=.false.
            do k=1, CPAT(j)
              RPAT(VPAT(j,k)) = 1
            enddo
            RPAT(VPAT(j,l))=0


            call CREAT_LIST(VPAT(j,l), 1)
            ANNEAUX => FIRST
            call DO_LIST(j, 1)

            TAILLE=TAILLD
            TAILLH=TAILLD-1
            RES_LIST(:)=0
            INDR(:,:)=0

            call DO_LIST(VPAT(j,m), CPAT(VPAT(j,m)))
            call INSIDE_LIST(i, VPAT(j,m))
            if (TBR .or. ALC) goto 001
            call CLEAN_LIST(ANNEAUX%INDICE)

            if (APNA(TAILLE) .eq. 0 .and. TAILLE .lt. TAILLD) then
              APNA(TAILLE)=1
              MINAT=min(MINAT,TAILLE)
              MAXAT=max(MAXAT,TAILLE)
              if (FACTATPNA .or. RING_P3) ATPNA(TAILLE,o,i)=1
              SAUT=.false.
            elseif (APNA(TAILLE) .eq. 0) then
              do k=1, NRING(TAILLE,i)
                if (INDR(TAILLE,k) .ne. 0) then
                  APNA(TAILLE)=1
                  MINAT=min(MINAT,TAILLE)
                  MAXAT=max(MAXAT,TAILLE)
                  if (FACTATPNA .or. RING_P3) ATPNA(TAILLE,o,i)=1
                  SAUT=.false.
                  exit
                endif
              enddo
            endif

            do k=1, NRING(TAILLE,i)
              if (FACTATRING) ATRING(TAILLE,o,i)=ATRING(TAILLE,o,i)+INDR(TAILLE,k)
              INDRING(TAILLE,k,i)=INDRING(TAILLE,k,i)+INDR(TAILLE,k)
            enddo

            do k=1, NRING(TAILLH,i)
              if (FACTATRING) ATRING(TAILLH,o,i)=ATRING(TAILLH,o,i)+dble(INDR(TAILLH,k))
              INDRING(TAILLH,k,i)=INDRING(TAILLH,k,i)+INDR(TAILLH,k)
            enddo

            if (TAILLE.eq.TAILLD .and. .not.FOUND) then
              if (CONTJ(VPAT(j,l),i) .ge. 2 .and. CONTJ(VPAT(j,m),i) .ge. 2) AMPAT(o,i)=AMPAT(o,i)+1
            endif

          endif

        enddo

      enddo

      if (.not. SAUT) then
        do k=3, TAILLD
          do m=3, TAILLD
            if (APNA(k).eq.1 .and. APNA(m).eq.1) then
              PNA(k,m,i)=PNA(k,m,i)+1
            endif
          enddo
        enddo
        MAXPNA(MAXAT,i)=MAXPNA(MAXAT,i)+1
        MINPNA(MINAT,i)=MINPNA(MINAT,i)+1
        if (FACTATRMAX) ATRMAX(o,i)=MAXAT
        if (FACTATRMIN) ATRMIN(o,i)=MINAT
      endif

    endif

  enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (BARYCROUT .or. CONSOUT) then                                                                        !
    call CHARINT(Nom3, 1)                                                                                 !
    if (CONSOUT) then                                                                                     !
      TEXT=''                                                                                             !
      TEXT='mkdir -p rstat/liste-1/builds/red'                                                            !
      call SYSTEM(TEXT)                                                                                   !
      TEXT=''                                                                                             !
      TEXT='mkdir -p rstat/liste-1/builds/irr'                                                            !
      call SYSTEM(TEXT)                                                                                   !
    endif                                                                                                 !
  endif                                                                                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  write (15, '(/,"Step N°: ",I4)') i
  do l=3, TAILLD

    if (NRING(l,i) .ne. 0) then

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if (CONSOUT) then                                                                                   !
        call CHARINT(Nom2,l)                                                                              !
      endif                                                                                               !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      do k=1, NRING(l,i)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if (BARYCROUT .or. CONSOUT) call BCONSOUT('red',l,k,i)                                            !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        INDRAT(l,i)=INDRAT(l,i)+INDRING(l,k,i)
        FIRR=.false.

        if (mod(INDRING(l,k,i), l) .eq. 0) then
          FIRR=.true.
        elseif (NSP.eq.2 .and. LTLT.ne.0) then
          if (mod(l,2) .eq. 0) then
            if(INDRING(l,k,i) .eq. l/2) then
              FIRR=.true.
            endif
          else
            if(INDRING(l,k,i) .gt. l/2) then
              FIRR=.true.
            endif
          endif
        endif

        if (FIRR) then

          NIRR(l,i)=NIRR(l,i)+1
          NIRRAT(l,i)=NIRRAT(l,i)+INDRING(l,k,i)
          LIRR(l,NIRR(l,i),i)=k
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          if (BARYCROUT .or. CONSOUT) call BCONSOUT('irr',l,k,i)                                          !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          if (RING_P3) then
            do m=1, l
              ATPNA(l,RINGORD(l,k,m,i),i)=2
            enddo
          endif

        endif

      enddo

    endif

    write (15, 002) l, dble(NRING(l,i)), dble(NIRR(l,i)), dble(PNA(l,l,i)), dble(MAXPNA(l,i)), dble(MINPNA(l,i))

  enddo

enddo

close(15)
if (BARYCROUT) then
  close(16)
  close(17)
endif

001 continue

call END_THIS_RING_STAT (1)

002 FORMAT (i2,5(5x,f15.10))

END SUBROUTINE RINGS

INTEGER FUNCTION CHECK_LISTE(STEP_CHK)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: STEP_CHK
INTEGER :: ix, iy, CHAINE
LOGICAL :: IS_RING

  LINK_A => FIRST
  LINK_B => FIRST%NEXT
  FIRST%PAST => ANNEAUX
  ANNEAUX%NEXT => FIRST

  if (ANNEAUX%ELEMENT.eq.FIRST%ELEMENT .and. ANNEAUX%INDICE.ge.3) then

    IS_RING=.true.
    HOMO=.false.
    do ix=1, ANNEAUX%INDICE
      if (NSP.gt.1 .and. LOT(LINK_A%ELEMENT).eq.LOT(LINK_B%ELEMENT)) then
        HOMO=.true.
        exit
      endif
      LINK_A => LINK_B
      LINK_B => LINK_A%NEXT
    enddo
    if (PBC) then
      do ix=1,3
        VAR(ix)=0.0d0
      enddo
      LINK_A => FIRST
      LINK_B => LINK_A%NEXT
      do ix=1, ANNEAUX%INDICE
        call CALCRIJ(LINK_A%ELEMENT,LINK_B%ELEMENT,STEP_CHK,STEP_CHK)
        do iy=1,3
          VAR(iy)=VAR(iy)+Rij(iy)
        enddo
        LINK_A => LINK_B
        LINK_B => LINK_A%NEXT
      enddo
      if (abs(VAR(1)) .ge. 0.01 .or. abs(VAR(2)) .ge. 0.01 .or. abs(VAR(3)) .ge. 0.01) then
        IS_RING=.false.
      endif
    endif

    if (IS_RING) then

      CHAINE = ANNEAUX%INDICE

      if (CHAINE .eq. TAILLE) then

        FOUND=.true.
        if (.not.HOMO) then

          call SAVE_RING(TAILLE, STEP_CHK)

        elseif (HOMO .and. CHAINE .lt. TAILLD) then

          if (CHAINE .eq. TAILLH) then
            call SAVE_RING(TAILLH, STEP_CHK)
          elseif (CHAINE .lt. TAILLH) then
            call DEL_RING(TAILLH, STEP_CHK)
            TAILLH = CHAINE
            call SAVE_RING(TAILLH, STEP_CHK)
          endif

        endif

      elseif (CHAINE .lt. TAILLE) then

        FOUND=.true.
        if (HOMO .and. CHAINE .lt. TAILLD) then

          if (CHAINE .eq. TAILLH) then
            call SAVE_RING(TAILLH, STEP_CHK)
          elseif (CHAINE .lt. TAILLH) then
            call DEL_RING(TAILLH, STEP_CHK)
            TAILLH = CHAINE
            call SAVE_RING(TAILLH, STEP_CHK)
          endif

        elseif (.not.HOMO) then

          if (CHAINE .lt. TAILLH) call DEL_RING(TAILLH, STEP_CHK)
          call DEL_RING(TAILLE, STEP_CHK)
          TAILLE = CHAINE
          call SAVE_RING(TAILLE, STEP_CHK)

        endif

      endif

      CHECK_LISTE = 1

    else

      CHECK_LISTE = 2

    endif

  else

    CHECK_LISTE = 0

  endif

END FUNCTION

RECURSIVE SUBROUTINE INSIDE_LIST(S_IL, AI_IL)

USE PARAMETERS

IMPLICIT NONE

INTEGER :: IND, RES
INTEGER, INTENT(IN) :: S_IL, AI_IL
INTERFACE
  INTEGER FUNCTION CHECK_LISTE(STEP_CHK)
    INTEGER, INTENT(IN) :: STEP_CHK
  END FUNCTION
END INTERFACE

if (ANNEAUX%INDICE .lt. TAILLE) then

  do while (ANNEAUX%NEIGHBOR .ge. 1)

    IND = VPAT(AI_IL, ANNEAUX%NEIGHBOR)
    if (RPAT(IND).eq.0 .or. (RPAT(IND).eq.2 .and. ANNEAUX%INDICE .gt.2)) then

      if (ABAB) then
        if ((mod(ANNEAUX%INDICE+1,2) .eq. 0) .and. (LOT(IND) .eq. LOB)) then
          ADDSPEC=.true.
        elseif ((mod(ANNEAUX%INDICE+1,2) .ne. 0) .and. (LOT(IND) .eq. LOA)) then
          ADDSPEC=.true.
        else
          ADDSPEC=.false.
        endif
      else
        ADDSPEC=.true.
      endif

      if (ADDSPEC) then

        call DO_LIST(IND, CPAT(IND))
        RES = CHECK_LISTE(S_IL)
        if (TBR .or. ALC) goto 001
        if (RES .eq. 0) then
          call INSIDE_LIST(S_IL, IND)
          if (TBR .or. ALC) goto 001
        endif
        ANNEAUX => ANNEAUX%PAST
        deallocate(ANNEAUX%NEXT)
        RPAT(IND) = 0

      endif

    endif

    ANNEAUX%NEIGHBOR = ANNEAUX%NEIGHBOR - 1

  enddo

endif

001 continue

END SUBROUTINE INSIDE_LIST

SUBROUTINE SAVE_RING(TLES, S_SAVE)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TLES, S_SAVE
INTEGER :: idx, idy, NEWRING
INTEGER, DIMENSION(:), ALLOCATABLE :: CERCLE, CERCLE2

allocate(CERCLE(TLES), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 002) t_p, "CERCLE"
  ALC=.true.
  goto 001
endif
allocate(CERCLE2(TLES), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 002) t_p, "CERCLE2"
  ALC=.true.
  goto 001
endif

! A ring has been found, we need to check if it has already been found or not

TMP_SAVE => FIRST

do idx=1, TLES

! Creation of two tab first for the numerical sorting of the list
! The other wihtout sorting for output
  CERCLE(idx)=TMP_SAVE%ELEMENT
  CERCLE2(idx)=TMP_SAVE%ELEMENT
  TMP_SAVE=>TMP_SAVE%NEXT

enddo

! Sorting
call TRI(CERCLE, TLES)
!call SORT3(CERCLE, TLES)

NEWRING=0

if (NRING(TLES,S_SAVE) .ne. 0) then

  do idx=1, NRING(TLES,S_SAVE)
! do-loop on existing rings to check if the new on has already been found

    NEWRING=0
    do idy=1, TLES

      if (CERCLE(idy) .eq. RINGSAVED(TLES,idx,idy)) then

        NEWRING=0

      else

        NEWRING=1
        exit

      endif

    enddo

    if (NEWRING .eq. 0) then

      ! Already been found n-times, increment of the counter
      INDR(TLES,idx)=INDR(TLES,idx)+1
      exit

    endif

  enddo

else

  NEWRING=1

endif

if (NEWRING .eq. 1) then

! A new ring has been found
! We save the data

  RES_LIST(TLES)=RES_LIST(TLES)+1
  NRING(TLES,S_SAVE)=NRING(TLES,S_SAVE)+1
  if (NRING(TLES,S_SAVE) .gt. NUMA) then
    TBR=.true.
    goto 001
  endif
  INDR(TLES,NRING(TLES,S_SAVE))=INDR(TLES,NRING(TLES,S_SAVE))+1
  do idx=1, TLES

    RINGSAVED(TLES,NRING(TLES,S_SAVE),idx)=CERCLE(idx)
    RINGORD(TLES,NRING(TLES,S_SAVE),idx,S_SAVE)=CERCLE2(idx)

  enddo

endif

001 continue

if (allocated(CERCLE)) deallocate(CERCLE)
if (allocated(CERCLE2)) deallocate(CERCLE2)

002 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SAVE_RING allocation of ",a15)

END SUBROUTINE

SUBROUTINE DEL_RING(TLED, S_DEL)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TLED, S_DEL
INTEGER :: xdel

! The max size of the ring possible for the triplet N1-At-N2 has down
! We have to delete the bigger rings already found for this triplet

if (RES_LIST(TLED) .ge. 1) then

  do xdel=0, RES_LIST(TLED)-1

    do p=1, TAILLD

      RINGSAVED(TLED,NRING(TLED,S_DEL)-xdel,p)=0
      RINGORD(TLED,NRING(TLED,S_DEL)-xdel,p,S_DEL)=0

    enddo

    do p=1, NUMA

      INDR(TLED,p)=0

    enddo

  enddo

  NRING(TLED,S_DEL)=NRING(TLED,S_DEL)-RES_LIST(TLED)
  RES_LIST(TLED)=0

endif

END SUBROUTINE
