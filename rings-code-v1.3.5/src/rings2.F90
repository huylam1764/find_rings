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

SUBROUTINE RINGS2

USE PARAMETERS

IMPLICIT NONE

  NSUB = NSUB+1
  NTSUB=0
  NAME_SUB(NSUB) = "Guttman's S.P. rings"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

! Dynamic allocation of pointers and tables used in the "RINGS" subroutine
call ALLOCRINGS

#ifdef MPI
call CHARINT(Nom1, t_p)
NOM_TMP='tmp/evol-r2-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
!   Si 3 (ou plus) éspèces chimiques) recherche des                  !
!   barycentres des anneaux trouvés par la recherche                 !
  NOM_BARYC='tmp/baryc-r2-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'          !
  IRR_BARYC='tmp/baryc-r2-'//Nom1(2:LEN_TRIM(Nom1))//'-irr.dat'      !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#else
NOM_TMP='tmp/evol-r2.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
!   Si 3 (ou plus) éspèces chimiques) recherche des                  !
!   barycentres des anneaux trouvés par la recherche                 !
  NOM_BARYC='tmp/baryc-r2.dat'                                       !
  IRR_BARYC='tmp/baryc-r2-irr.dat'                                   !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#endif

open (unit=15, file=NOM_TMP, action='write', status='unknown')
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
!   Si 3 (ou plus) éspèces chimiques) recherche des                  !
!   barycentres des anneaux trouvés par la recherche                 !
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

      do l=1, CPAT(j)

        if (ABAB) then
          LOB=LOT(j)
          LOA=LOT(VPAT(j,l))
        endif
        FOUND=.false.

        do k=1, CPAT(j)
          RPAT(VPAT(j,k)) = 0
        enddo
        RPAT(j) = 2

        call CREAT_LIST(j, 1)
        ANNEAUX => FIRST
        call DO_LIST(VPAT(j,l), CPAT(VPAT(j,l)))
        TAILLE=TAILLD
        TAILLH=TAILLD-1
        RES_LIST(:)=0
        INDR(:,:)=0

        call INSIDE_LIST (i, VPAT(j,l))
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
          if (FACTATRING) ATRING(TAILLH,o,i)=ATRING(TAILLH,o,i)+INDR(TAILLH,k)
          INDRING(TAILLH,k,i)=INDRING(TAILLH,k,i)+INDR(TAILLH,k)
        enddo
        if (TAILLE.eq.TAILLD .and. .not.FOUND) then
          if (CONTJ(VPAT(j,l),i) .ge. 2 .and. CPAT(j).ge.2) AMPAT(o,i)=AMPAT(o,i)+1
        endif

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
    call CHARINT(Nom3, 2)                                                                                 !
    if (CONSOUT) then                                                                                     !
      TEXT=''                                                                                             !
      TEXT='mkdir -p rstat/liste-2/builds/red'                                                            !
      call SYSTEM(TEXT)                                                                                   !
      TEXT=''                                                                                             !
      TEXT='mkdir -p rstat/liste-2/builds/irr'                                                            !
      call SYSTEM(TEXT)                                                                                   !
    endif                                                                                                 !
  endif                                                                                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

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

call END_THIS_RING_STAT(2)

002 FORMAT (i2,5(5x,f15.10))

END SUBROUTINE RINGS2
