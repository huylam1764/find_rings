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

SUBROUTINE PRIM_DIJKSTRA

!
! Primitive and strong ring statistics
!

USE PARAMETERS
USE EXTRA

INTEGER :: TPS

NSUB = NSUB+1
NTSUB = 0
if (CALC_STRINGS) then
  NAME_SUB(NSUB) = "Primitive and Strong Rings"
else
  NAME_SUB(NSUB) = "Primitive Rings"
endif
call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(NSUB) = COUNTER

if (PBC) then
  call DVTBOX
  NUMA=NNA/NBX
  TPS=2
else
  if (.not.allocated(CONTJ)) call DISTMTX(NA, LOT, 0)
  NBX=1
  NNA=NA
  NNP=0
  NUMA=10*NA
  TPS=1
endif

! Do you want to debug the strong rings research: .true./.false.
! This option enables to draw the full result
! of the search for a pair (atom, size of ring)
! all sizes will be too much for outputting
! You have to choose the atom and the size
! see file 'src/extra.f90' for setup
#ifndef MPI
if (NS .eq. 1) then
  if (DEBUGST) then
    allocate(VALID(NNA), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p,  "VALID"
      ALC=.true.
      goto 009
    endif
    NOE=0
  endif
else
 DEBUGST=.false.
endif
#else
DEBUGST=.false.
#endif

! Dynamic allocation of pointers and tables used in the "RINGS" subroutine

call ALLOCPRIMS

#ifdef MPI
call CHARINT(Nom1, t_p)
NOM_TMP='tmp/evol-r5-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  NOM_BARYC='tmp/baryc-r5-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'          !
  do j_p=0,n_p-1                                                     !
    nbre_tranche_p10(j_p)=NUMA*3*TAILLD*(cf_p(j_p)-cd_p(j_p)+1)      !
    displs_p10(j_p)=NUMA*3*TAILLD*(cd_p(j_p)-1)                      !
  enddo                                                              !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#else
NOM_TMP='tmp/evol-r5.dat'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  NOM_BARYC='tmp/baryc-r5.dat'                                       !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#endif

open (unit=15, file=NOM_TMP, action='write', status='unknown')
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (BARYCROUT) then                                                  !
  open (unit=16, file=NOM_BARYC, action='write', status='unknown')   !
endif                                                                !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

do i=1, NS

  RINGSAVED(:,:,:)=0

  call SETUP_CPAT_VPAT (i, NNA)

  if (CALC_STRINGS) then

    SRINGSAVED(:,:,:)=0

  endif

  o=0

  do j=NNP+1, NNP+NA ! atoms-loop

    if (.not.DEBUGST .or. j.eq.DEBUGAT+NNP) then   ! if DEBUGAT

      if (TLT .eq. NSP+1 .or. LOT(j-NNP) .eq. TLT) then

        APNA(:)=0
        MINAT=TAILLD
        MAXAT=1
        SAUT=.true.
        if (CALC_STRINGS) then
          SPNA(:)=0
          MINST=TAILLD
          MAXST=1
          SSAUT=.true.
        endif

        o=o+1
        call DIJKSTRA(j,i)
        if (TBR .or. ALC) goto 009

        do k=1, TAILLE_REF ! ring-sizes-loop

          if (.not.DEBUGST .or. k.eq.DEBUGDIM) then ! if DEBUGDIM

            INDR(:,:)=0
            if (CALC_STRINGS) then
              INDSR(:,:)=0
            endif

            PATH=0
            do l=1, NNA
              if (MATDIST(l) .eq. k) then
                call SPATH_REC(l,k,k)
              endif
            enddo

            if (mod(PATH,2) .eq. 0) then
              p=PATH/2
              p=p*(PATH-1)
            else
              p=(PATH-1)/2
              p=p*PATH
            endif
            if (allocated(QUERNG)) deallocate(QUERNG)
            allocate(QUERNG(p,2), STAT=ERR)
            if (ERR .ne. 0) then
              write (6, 001) t_p,  "QUERNG"
              ALC=.true.
              goto 009
            endif

            l=0
            do m=1, PATH-1
              do n=m+1, PATH
                l=l+1
                QUERNG(l,1)=m
                QUERNG(l,2)=n
!               Paths which share atoms ... so with overlap ... are deleted
                PATHOUT=.false.
                do v=1, k-1
                  do p=1, k-1
                    if (PRINGORD(m,v) .eq. PRINGORD(n,p)) then
                      PATHOUT=.true.
                      exit
                    endif
                  enddo
                  if (PATHOUT) exit
                enddo
                if (PATHOUT) then
                  QUERNG(l,1)=0
                  QUERNG(l,2)=0
                  l=l-1
                endif
              enddo
            enddo

            PATH=l
            PRIMSTAT(1)=0
            PRIMSTAT(2)=0
            if(CALC_STRINGS) then
              STRRNG(k)=0
              STRRNG(k+1)=0
            endif

            call PRRING(k,i)
            if (TBR .or. ALC) goto 009

            n=2*k
            if (APNA(n).eq.0 .and. PRIMSTAT(1).ne.0) then
              APNA(n)=APNA(n)+1
              MINAT=min(MINAT,n)
              MAXAT=max(MAXAT,n)
              if (FACTATPNA .or. RING_P3) then
                ATPNA(n,o,i)=1
              endif
              SAUT=.false.
            endif
            if (n .lt. TAILLD) then
              if (APNA(n+1).eq.0 .and. PRIMSTAT(2).ne.0) then
                APNA(n+1)=APNA(n+1)+1
                MINAT=min(MINAT,n+1)
                MAXAT=max(MAXAT,n+1)
                if (FACTATPNA .or. RING_P3) then
                  ATPNA(n+1,o,i)=1
                endif
                SAUT=.false.
              endif
            endif

            PRING(n,o)=PRIMSTAT(1)
            NIRR(n,i)=NIRR(n,i)+PRIMSTAT(1)
            do m=1, NRING(n,i)
              INDRING(n,m,i)=INDRING(n,m,i)+INDR(1,m)
            enddo
            if (n .lt. TAILLD) then
              PRING(n+1,o)=PRIMSTAT(2)
              NIRR(n+1,i)=NIRR(n+1,i)+PRIMSTAT(2)
              do m=1, NRING(n+1,i)
                INDRING(n+1,m,i)=INDRING(n+1,m,i)+INDR(2,m)
              enddo
            endif

            if (CALC_STRINGS) then

              if (SPNA(n).eq.0 .and. STRRNG(1).ne.0) then
                SPNA(n)=SPNA(n)+1
                MINST=min(MINST,n)
                MAXST=max(MAXST,n)
                if (FACTATPNA .or. RING_P3) STPNA(n,o,i)=1
                SSAUT=.false.
              endif
              if (n .lt. TAILLD) then
                if (SPNA(n+1).eq.0 .and. STRRNG(2).ne.0) then
                  SPNA(n+1)=SPNA(n+1)+1
                  MINST=min(MINST,n+1)
                  MAXST=max(MAXST,n+1)
                  if (FACTATPNA .or. RING_P3) STPNA(n+1,o,i)=1
                  SSAUT=.false.
                endif
              endif

              SRING(n,o)=STRRNG(1)
              SNIRR(n,i)=SNIRR(n,i)+STRRNG(1)
              do m=1, SNRING(n,i)
                INDSRING(n,m,i)=INDSRING(n,m,i)+INDSR(1,m)
              enddo
              if (n .lt. TAILLD) then
                SRING(n+1,o)=STRRNG(2)
                SNIRR(n+1,i)=SNIRR(n+1,i)+STRRNG(2)
                do m=1, SNRING(n+1,i)
                  INDSRING(n+1,m,i)=INDSRING(n+1,m,i)+INDSR(2,m)
                enddo
              endif

            endif ! End Calc_string if

            if (allocated(QUERNG)) deallocate(QUERNG)

          endif ! End if DEBUGDIM

        enddo ! end ring-sizes-loop

        if (FACTATRING) then
!           write (6, '("N° ",I3," : ")', advance='no') j-NNP
          do k=3, TAILLD
            ATRING(k,o,i)=ATRING(k,o,i)+PRING(k,o)
!            write (6, '(2x,I10)', advance='no') PRING(k,o)
          enddo
!          write (6, *)
          if(CALC_STRINGS) then
!            write (6, '("N° ",I3," : ")', advance='no') j-NNP
            do k=3, TAILLD
              ATRING2(k,o,i)=ATRING2(k,o,i)+SRING(k,o)
!              write (6, '(2x,I10)', advance='no') SRING(k,o)
            enddo
!            write (6, *)
          endif
        endif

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
          if (CALC_STRINGS) then
          if (.not. SSAUT) then
            do k=3, TAILLD
              do m=3, TAILLD
                if (SPNA(k).eq.1 .and. SPNA(m).eq.1) then
                  SNA(k,m,i)=SNA(k,m,i)+1
                endif
              enddo
            enddo
            MAXSNA(MAXST,i)=MAXSNA(MAXST,i)+1
            MINSNA(MINST,i)=MINSNA(MINST,i)+1
            if (FACTATRMAX) ATRMSX(o,i)=MAXST
            if (FACTATRMIN) ATRMSN(o,i)=MINST
          endif
        endif

      endif

    endif ! end if DEBUGAT

  enddo ! end atoms-loop

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (BARYCROUT .or. CONSOUT) then                                                                        !
    call CHARINT(Nom3, 5)                                                                                 !
    if (CONSOUT) then                                                                                     !
      TEXT=''                                                                                             !
      TEXT='mkdir -p rstat/liste-5/builds/red'                                                            !
      call SYSTEM(TEXT)                                                                                   !
    endif                                                                                                 !
  endif                                                                                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  do k=3, TAILLD

    if (NRING(k,i) .ne. 0) then

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if (CONSOUT) then                                                                                   !
        call CHARINT(Nom2,k)                                                                              !
      endif                                                                                               !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      do j=1, NRING(k,i)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if (BARYCROUT .or. CONSOUT) then                                                                  !
! To give back its original shape to the MD box                                                           !
          do m=1, 3                                                                                       !
            modv(m)=modv(m)/NBX                                                                           !
            do n=1, 3                                                                                     !
              lvect(m,n)=lvect(m,n)/NBX                                                                   !
            enddo                                                                                         !
          enddo                                                                                           !
          call BCONSOUT('red',k,j,i)                                                                      !
! To give 're-back' is new shape to the MD box                                                               !
          do m=1, 3                                                                                       !
            modv(m)=modv(m)*NBX                                                                           !
            do n=1, 3                                                                                     !
              lvect(m,n)=lvect(m,n)*NBX                                                                   !
            enddo                                                                                         !
          enddo                                                                                           !
        endif                                                                                             !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef MPI
        if(n_p .eq. 1) then
#endif
!  The algorithm implies that you may have a problem for
!  the biggest size of ring therefore lets put this size out of the proof checking.
!  Furthemore we check resutls only if all atoms are used to initiate the search.
          if (mod(INDRING(k,j,i), k).ne.0 .and. k.lt.TAILLD .and. LTLT.eq.0) then
            write (6, 003) i, k, j, INDRING(k,j,i)
            write (6, 007)
            do l=1, k
              write (6, '(i4,2x)', advance='no') RINGORD(k,j,l,i)
            enddo
            write (6, *)
            write (6, 004)
            if (ABAB) then
              write (6, 008)
            else
              write (6, 005)
            endif
            write (6, *)
          endif
#ifdef MPI
        endif
#endif
      enddo

    endif

    write (15, 002) k, dble(NRING(k,i)), dble(NIRR(k,i)), dble(PNA(k,k,i)), dble(MAXPNA(k,i)), dble(MINPNA(k,i))

  enddo

#ifdef MPI
  if (n_p .eq. 1) then
#endif
    if (CALC_STRINGS) then

      do k=3, TAILLD

        if (SNRING(k,i) .ne. 0) then

          do j=1, SNRING(k,i)

!  The algorithm implies that you may have a problem for
!  the biggest size of ring therefore lets put this size out of the proof checking.
!  Furthemore we check resutls only if all atoms are used to initiate the search.
            if (mod(INDSRING(k,j,i), k).ne.0 .and. k.lt.TAILLD .and. LTLT.eq.0) then
              write (6, 006) i, k, j, INDSRING(k,j,i)
              write (6, 007)
              do l=1, k
                write (6, '(i4,2x)', advance='no') SRINGORD(k,j,l,i)
              enddo
              write (6, *)
              write (6, 004)
              if (ABAB) then
                write (6, 008)
              else
                write (6, 005)
              endif
              write (6, *)
            endif

          enddo

        endif

      enddo

    endif
#ifdef MPI
  endif
#endif

enddo

#ifndef MPI
if (NS .eq. 1) then
  if (DEBUGST) deallocate(VALID)
endif
#endif

close(15)
if (BARYCROUT) close(16)

009 continue

! To give back is original shape to the MD box
do i=1, 3
modv(i)=modv(i)/NBX
do j=1, 3
lvect(i,j)=lvect(i,j)/NBX
enddo
enddo

call END_THIS_RING_STAT (5)

if (allocated(TOTEST)) deallocate(TOTEST)
if (allocated(TOTEST2)) deallocate(TOTEST2)
if (allocated(QUEUE)) deallocate(QUEUE)
if (allocated(CHK)) deallocate(CHK)
if (allocated(PRING)) deallocate(PRING)
if (allocated(NPRING)) deallocate(NPRING)
if (allocated(PRINGORD)) deallocate(PRINGORD)
if (allocated(PRINGSAV)) deallocate(PRINGSAV)
if (allocated(MATDIST)) deallocate(MATDIST)

if (CALC_STRINGS) then

 if (allocated(CHK2)) deallocate(CHK2)
 if (allocated(SRINGSAVED)) deallocate(SRINGSAVED)
 if (allocated(STRRNG)) deallocate(STRRNG)
 if (allocated(SRING)) deallocate(SRING)
 if (allocated(INDSR)) deallocate(INDSR)
 if (allocated(INDSRING)) deallocate(INDSRING)

endif

if (CALC_STRINGS) then

  if (FACTATRING) then
    if (allocated(ATRING)) deallocate(ATRING)
    allocate(ATRING(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRING"
      STOP
    endif
    do i=1, TAILLD
      do j=1, NTLT
        do k=1, NS
          ATRING(i,j,k)=ATRING2(i,j,k)
        enddo
      enddo
    enddo
    deallocate(ATRING2)
  endif

  if (FACTATPNA .or. RING_P3) then
    if (allocated(ATPNA)) deallocate(ATPNA)
    allocate(ATPNA(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATPNA"
      STOP
    endif
    do i=1, TAILLD
      do j=1, NTLT
        do k=1, NS
          ATPNA(i,j,k)=STPNA(i,j,k)
        enddo
      enddo
    enddo
    deallocate(STPNA)
  endif

  if (FACTATRMAX) then
    if (allocated(ATRMAX)) deallocate(ATRMAX)
    allocate(ATRMAX(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRMAX"
      STOP
    endif
    do j=1, NTLT
      do k=1, NS
        ATRMAX(j,k)=ATRMSX(j,k)
      enddo
    enddo
    deallocate(ATRMSX)
  endif

  if (FACTATRMIN) then
    if (allocated(ATRMIN)) deallocate(ATRMIN)
    allocate(ATRMIN(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRMIN"
      STOP
    endif
    do j=1, NTLT
      do k=1, NS
        ATRMIN(j,k)=ATRMSN(j,k)
      enddo
    enddo
    deallocate(ATRMSN)
  endif

  if (allocated(MAXPNA)) deallocate(MAXPNA)
  allocate(MAXPNA(TAILLD,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MAXPNA"
    STOP
  endif
  if (allocated(MINPNA)) deallocate(MINPNA)
  allocate(MINPNA(TAILLD,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "MINPNA"
    STOP
  endif
  do i=3, TAILLD
    do j=1, NS
      MAXPNA(i,j)=MAXSNA(i,j)
      MINPNA(i,j)=MINSNA(i,j)
    enddo
  enddo
  deallocate(MAXSNA)
  deallocate(MINSNA)

  if (allocated(PNA)) deallocate(PNA)
  allocate(PNA(TAILLD,TAILLD,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "PNA"
    STOP
  endif
  do i=1, TAILLD
    do j=1, TAILLD
      do k=1, NS
        PNA(i,j,k)=SNA(i,j,k)
      enddo
    enddo
  enddo
  deallocate(SNA)

  do i=3, TAILLD
  do j=1, NS
    NRING(i,j)=SNRING(i,j)
    NIRR(i,j)=SNIRR(i,j)
  enddo
  enddo

  if (allocated(SNRING)) deallocate(SNRING)
  if (allocated(SNIRR)) deallocate(SNIRR)

  if (allocated(RINGORD)) deallocate(RINGORD)
  allocate(RINGORD(TAILLD,NUMA/NBX,TAILLD,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p,  "RINGORD 2"
    STOP
  endif

  do i=1, NS
  do j=3, TAILLD
  do k=1, NRING(j,i)
  do l=1, TAILLD
    RINGORD(j,k,l,i)=SRINGORD(j,k,l,i)
  enddo
  enddo
  enddo
  enddo
  if (allocated(SRINGORD)) deallocate(SRINGORD)

  call END_THIS_RING_STAT (6)

endif

if (allocated(CONTJ)) deallocate(CONTJ)
if (allocated(VOISJ)) deallocate(VOISJ)

call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
TIME_PANEL(NSUB-(NTSUB+TPS))=COUNTER - TIME_PANEL(NSUB-(NTSUB+TPS))

#ifdef MPI
  NOA=0
  call MPI_REDUCE(TIME_PANEL(NSUB-(NTSUB+TPS)),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) then
    TIME_PANEL(NSUB-(NTSUB+TPS))=NOA
    do i=0, NTSUB+TPS-1
      TIME_PANEL(NSUB-(NTSUB+TPS))=TIME_PANEL(NSUB-(NTSUB+TPS))-TIME_PANEL(NSUB-i)
    enddo
    NS=cf_p(t_p)-cd_p(t_p)+1
  endif
#else
  do i=0, NTSUB+TPS-1
    TIME_PANEL(NSUB-(NTSUB+TPS))=TIME_PANEL(NSUB-(NTSUB+TPS))-TIME_PANEL(NSUB-i)
  enddo
#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," PRIM_DIJKSTRA allocation of ",a15)
002 FORMAT (i2,5(5x,f15.10))
003 FORMAT (" Problem in the primitive rings search step= ",i4," t= ",i3," index= ",i4," found= ",i3)
004 FORMAT (" And the search has been started on both the highest and the lowest coordinated species ...")
005 FORMAT (" ... and there is homopolar bond(s) in the rings")
008 FORMAT (" ... and there is no homopolar bond(s) in the rings")
006 FORMAT (" Problem in the strong rings search step= ",i4," t= ",i3," index= ",i4," found= ",i3)
007 FORMAT ("List of atoms: ")

END

SUBROUTINE DIJKSTRA(NODE, STEPD)

USE PARAMETERS

INTEGER, INTENT(IN) :: NODE, STEPD
INTEGER :: QBEGIN, QEND, QID, AT1, AT2, DAT1

do QID=1,NNA
  QUEUE(QID)=0
  MATDIST(QID)=NNA+2
enddo

MATDIST(NODE)=0

QUEUE(1)=NODE
QBEGIN=0
QEND=1

! Trouver les plus cours chemin reliant un atome aux autres
! Find the shortest paths between atoms

do while (QBEGIN < QEND)

  QBEGIN=QBEGIN+1
  AT1=QUEUE(QBEGIN)
  DAT1=MATDIST(AT1)+1

  do QID=1, CPAT(AT1)

    AT2=VPAT(AT1,QID)
    if (MATDIST(AT2) .gt. DAT1) then

      MATDIST(AT2) = DAT1
      if (DAT1 < NNA) then

        QEND=QEND+1
        QUEUE(QEND)= AT2

      endif

    endif

  enddo

enddo

END SUBROUTINE

RECURSIVE SUBROUTINE SPATH_REC(NODE, LENGTH, LNGTH)

USE PARAMETERS

INTEGER, INTENT(IN) :: NODE, LENGTH, LNGTH
INTEGER :: DISTNN, IDV, VDI, IDT

NPRING(LENGTH) = NODE

do IDV=1, CPAT(NODE)

! Boucle sur tous les voisins du noeud "NODE"
! Loop on all the neighbors of node "NODE"

  VDI=VPAT(NODE,IDV)                  ! Selection du voisin - neighbor selection
  DISTNN=MATDIST(VDI)                 ! Distance to starting atom start = VDI in the node distance table
  if (DISTNN .eq. 0) then

    PATH=PATH+1
    do IDT=1, LNGTH
      PRINGORD(PATH,IDT)=NPRING(IDT)
    enddo

  elseif (DISTNN .eq. LENGTH-1) then

    call SPATH_REC(VDI, DISTNN, LNGTH)

  endif

enddo

END SUBROUTINE

SUBROUTINE PRRING(LGTH, STEPR)

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: STEPR, LGTH
INTEGER :: RM, RN, PR, PTH1, PTH2, IRS, IRX
INTEGER :: ATB, ATA, ATC, ATD, ATE, MAXD, MIND

LOGICAL:: GOAL, TOSAVE

GOAL=.false.

if(DEBUGST) then
  if(j-NNP.eq.DEBUGAT .and. LGTH.eq.DEBUGDIM) call DEBUGINIT(DEBUGAT, DEBUGDIM)
endif

do PR=1, PATH

! Premier chemin i->j - First path i->j
  PTH1= QUERNG(PR,1)
! Second chemin i->k - second path i->k
  PTH2= QUERNG(PR,2)

  PROBE=0
  ATA= PRINGORD(PTH1,LGTH)
  ATB= PRINGORD(PTH2,LGTH)
  do RM=1, CPAT(ATA)
    ATE=VPAT(ATA,RM)
    if (ATE .eq. ATB) PROBE=1
  enddo

  if (ATA .eq. ATB .or. PROBE .eq. 1) then

    do RM=1, LGTH-1
    do RN=RM, LGTH-1+PROBE

      ATC= PRINGORD(PTH1,RM)
      ATD= PRINGORD(PTH2,RN)
      MAXD=MATDIST(ATC)+MATDIST(ATD)
      MIND=2*LGTH+PROBE-MAXD
      do IRX=1, NNA
        CHK(IRX)=.false.
      enddo

      call PAIR_SEARCH(ATC, ATD, 1, MAXD, MIND, GOAL, STEPR)
      if (GOAL) then
        GOAL= .false.
        goto 001
      endif

    enddo
    enddo

    do RN=1, LGTH-1
    do RM=RN, LGTH-1+PROBE

      ATC= PRINGORD(PTH1,RM)
      ATD= PRINGORD(PTH2,RN)
      MAXD=MATDIST(ATC)+MATDIST(ATD)
      MIND=2*LGTH+PROBE-MAXD
      do IRX=1, NNA
        CHK(IRX)=.false.
      enddo

      call PAIR_SEARCH(ATC, ATD, 1, MAXD, MIND, GOAL, STEPR)
      if (GOAL) then
        GOAL= .false.
        goto 001
      endif

    enddo
    enddo

    if (PROBE .eq. 0 .or. (PROBE .eq. 1 .and. LGTH.lt.TAILLE_REF)) then

      do IRX=1, TAILLD
        TOTEST(IRX)=0
        TOTEST2(IRX)=0
      enddo
      do IRX=1, LGTH
        TOTEST(IRX)=PRINGORD(PTH1,IRX)
      enddo
      if (PROBE .eq. 1) TOTEST(LGTH+1)=PRINGORD(PTH2,LGTH)
      IRS=LGTH+PROBE
      do IRX=LGTH-1, 1, -1
        IRS=IRS+1
        TOTEST(IRS)=PRINGORD(PTH2,IRX)
      enddo
      TOTEST(IRS+1)=j

!      To find atom id in the primitive unit cell
      call INDORD(LGTH,PROBE)
      TOSAVE=.true.
      if (ABAB) then
        if (PROBE .eq. 0) then
          call TESTABAB(TOSAVE,LGTH)
        else
          TOSAVE=.false.
        endif
      endif
      if (TOSAVE) then
        call SAVE_RING2(LGTH, 1, PROBE, STEPR)
        if (ALC .or. TBR) goto 001
        PRIMSTAT(1+PROBE) = PRIMSTAT(1+PROBE)+1
        if (CALC_STRINGS) then
          call STRRINGS(LGTH, PROBE, STEPR)
          if (ALC .or. TBR) goto 001
        endif
      endif

    endif

  endif

001 continue

enddo

END

RECURSIVE SUBROUTINE PAIR_SEARCH(AT1, AT2, LG, MAXM, MINM, GOAL, PSTEP)

USE PARAMETERS

INTEGER, INTENT(IN) :: AT1, AT2, PSTEP, LG, MAXM, MINM
INTEGER :: PSC, AT3

LOGICAL, INTENT(INOUT) :: GOAL

CHK(AT1)=.true.

if (AT1 .eq. AT2) then

  GOAL=.true.

else

   do PSC=1, CPAT(AT1)

    AT3=VPAT(AT1,PSC)

    if (.not.CHK(AT3)) then

      if (AT3.eq.AT2) then

        GOAL=.true.
        goto 001

      elseif (LG.lt.MAXM-1 .and. LG.lt.MINM-1) then

        call PAIR_SEARCH(AT3, AT2, LG+1, MAXM, MINM, GOAL, PSTEP)

        if (GOAL) then
           goto 001
        endif

      endif

    endif

  enddo

endif

001 continue

CHK(AT1)=.false.

END SUBROUTINE

SUBROUTINE STRRINGS(RLGTH, RPROBE, RSTEPR)

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: RLGTH, RPROBE, RSTEPR
INTEGER :: RM, RN, STLGT

LOGICAL :: DVSTR
LOGICAL :: SGOAL=.false.
LOGICAL :: FGOAL=.false.

STLGT=2*RLGTH+RPROBE

if (DEBUGST) then
  if(j-NNP.eq.DEBUGAT .and. RLGTH.eq.DEBUGDIM) then
    NOE=NOE+1
    call CREAT_LIST(TOTEST(STLGT),1)
    ANNEAUX => FIRST
    do RM=STLGT-1, 1, -1
      call DO_LIST(TOTEST(RM),1)
    enddo
    call DEBUGDX(DEBUGAT, DEBUGDIM, NOE)
    call CLEAN_LIST(ANNEAUX%INDICE)
  endif
endif

do RM=1, NNA
  CHK2(RM)=.false.
enddo

do RM=1, STLGT-1

  do RN=RM+1, STLGT

    DVSTR=.false.
    call SEARCH_RINGS(DVSTR, TOTEST, RM, RN, STLGT, STLGT, SGOAL, FGOAL, RSTEPR)
    if (ALC .or. TBR) goto 002
    if (FGOAL) goto 001
    if (SGOAL) goto 002

  enddo

enddo

001 continue

call SAVE_RING2(RLGTH, 2, RPROBE, RSTEPR)
STRRNG(1+PROBE)=STRRNG(1+PROBE) +1

002 continue

END SUBROUTINE

RECURSIVE SUBROUTINE SEARCH_RINGS(DLOW, TOTER, IDX, IDY, DLGTR, LGTR, SRGOAL, FRGOAL, SRSTEP)

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: DLGTR, LGTR, IDX, IDY, SRSTEP
INTEGER :: DXY, DYX, DTEST, DMIN
INTEGER :: RG, RF, RH, RJ, RL, RO, RP, RQ, RR
INTEGER :: LGNEW
INTEGER :: NBPATH, IDZ
INTEGER, DIMENSION(DLGTR), INTENT(IN) :: TOTER
INTEGER, DIMENSION(:), ALLOCATABLE :: TOTER2, STRST

INTEGER, DIMENSION(:,:), ALLOCATABLE :: TOTPATH

LOGICAL, INTENT(INOUT) :: DLOW, SRGOAL, FRGOAL
LOGICAL, DIMENSION(:), ALLOCATABLE :: CUTRING

!   At the begin TOTER is the ring to test, within the process
!   it changes to become the biggest ring piece of the one tested

do RG=1, DLGTR
  CHK2(TOTER(RG))=.true.
enddo

DXY=abs(IDY-IDX)
DYX=DLGTR-DXY
DMIN=min(DXY,DYX)
DTEST=LGTR-1-DMIN

!   First we find find a ring starting from an atom i and enclosing
!   all tested atoms, then this ring will be tested and so on
!   if the size of the enclosing ring became smaller than
!   DLGTR then the initial ring is not strong

if (DTEST.ge.2) then

  do RJ=2, DTEST

    if (allocated(TOTPATH)) deallocate(TOTPATH)
    allocate(TOTPATH(RJ*RJ,RJ), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p,  "TOTPATH"
      ALC=.true.
      goto 002
    endif
   if (allocated(CUTRING)) deallocate(CUTRING)
    allocate(CUTRING(RJ*RJ), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p,  "CUTRING"
      ALC=.true.
      goto 002
    endif
    if (allocated(STRST)) deallocate(STRST)
    allocate(STRST(RJ*RJ), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p,  "STRST"
      ALC=.true.
      goto 002
    endif

    do RG=1, RJ*RJ
      CUTRING(RG)=.false.
      STRST=0
      do RF=1, RJ
        TOTPATH(RG,RF)=0
      enddo
    enddo
    NBPATH=0

    do RG=1, NNA
      CHK(RG)=.false.
    enddo

    call CREAT_LIST(TOTER(IDX), 1)
    ANNEAUX => FIRST

! On recherche tous les chemins de taille RJ entre les atomes TOTER(IDX) et TOTER(IDY)
! On stock ces NBPATH chemins dans le tableau TOTPATH

! We are loking for all path of size RJ between atoms TOTER(IDX) and TOTER(IDY)
! Then these NBPATH are saved in the tab TOTPATH

    call PSEARCH(DLOW,TOTPATH,CUTRING,STRST,NBPATH,TOTER,TOTER(IDX),TOTER(IDX),TOTER(IDY),IDX,IDY,RJ,DLGTR,LGTR,SRSTEP)
    deallocate(FIRST)

    if (NBPATH .ne. 0) then

      do RH=1, NBPATH

        IDZ=0
        if (CUTRING(RH)) then
          do RG=1, DLGTR
            if (TOTER(RG) .eq. STRST(RH)) then
              IDZ=RG
              exit
            endif
          enddo
        endif

        if(IDZ.eq.0)then

          if (.not.CUTRING(RH)) then
            call CREAT_LIST(TOTER(IDX), 1)
            ANNEAUX => FIRST
            do RG=1, RJ
              call DO_LIST(TOTPATH(RH,RG), 1)
            enddo
            if (DXY .le. DYX) then
              do RG=IDY+1, DLGTR
                call DO_LIST(TOTER(RG), 1)
              enddo
              do RG=1, IDX
                call DO_LIST(TOTER(RG), 1)
              enddo
            else
              do RG=IDY-1, IDX, -1
                call DO_LIST(TOTER(RG), 1)
              enddo
            endif
          else
            call CREAT_LIST(TOTER(1), 1)
            ANNEAUX => FIRST
            do RG=2, DLGTR
              call DO_LIST(TOTER(RG), 1)
            enddo
            CHK2(TOTPATH(RH,1))=.true.
          endif

        else

          call CREAT_LIST(TOTPATH(RH,1), 1)
          ANNEAUX => FIRST
          call SHORTCUTRING(IDX, IDY, IDZ, TOTER, DLGTR)

        endif

! To visualize the strong ring search in opendx format
        if (DEBUGST) then
          if(j-NNP.eq.DEBUGAT .and. LGTR/2.eq.DEBUGDIM) then
            NOE=NOE+1
            call DEBUGDX(DEBUGAT, DEBUGDIM, NOE)
          endif
        endif

!    A new path as been found, so a new rings as been built according
!    to the newlist of atoms.
!    The size of this new ring has to be tested

        if (ANNEAUX%INDICE+1 .lt. LGTR) then

          SRGOAL=.true.
          call CLEAN_LIST(ANNEAUX%INDICE)
          if (allocated(TOTPATH)) deallocate(TOTPATH)
          if (allocated(CUTRING))deallocate(CUTRING)
          if (allocated(STRST)) deallocate(STRST)
          goto 002

        else

! If all the atoms are CHK2 and ring is bigger than the initial ring
! the initial ring is strong .. we have to check this
          RF=0
          do RG=1, NNA
            if (CHK2(RG)) RF=RF+1
          enddo
          if (RF .eq. NNA) then

            FRGOAL=.true.
            call CLEAN_LIST(ANNEAUX%INDICE)
            if (allocated(TOTPATH)) deallocate(TOTPATH)
            if (allocated(CUTRING))deallocate(CUTRING)
            if (allocated(STRST)) deallocate(STRST)
            goto 002

          else

!       Else the new ring has to be test
            LGNEW=ANNEAUX%INDICE+1
            if (allocated(TOTER2)) deallocate(TOTER2)
            allocate(TOTER2(LGNEW), STAT=ERR)
            if (ERR .ne. 0) then
              write (6, 001) t_p,  "TOTER2 2"
              ALC=.true.
              goto 002
            endif
            SRGOAL=.false.
            LINK_A => FIRST
            TOTER2(1)=LINK_A%ELEMENT
            do RG=2, LGNEW
              LINK_A => LINK_A%NEXT
              TOTER2(RG)=LINK_A%ELEMENT
            enddo

            call CLEAN_LIST(ANNEAUX%INDICE)
            DLOW=.false.

            if (IDZ.eq.0) then
              if (DMIN .eq. 1) then
                RO=2
                RP=RJ
                DLOW=.true.
              else
                RO=1
                RP=LGNEW-1
              endif
            else
              RO=1
              RP=LGNEW-1
            endif

            do RG=RO, RP

              if (IDZ.eq.0) then
                if (DMIN .eq. 1) then
                  DLOW=.true.
                  RQ=RJ+2
                  RR=LGNEW
                else
                  RQ=RG+1
                  RR=LGNEW
                endif
              else
                 RQ=RG+1
                 RR=LGNEW
              endif

              do RF=RQ, RR

                call SEARCH_RINGS(DLOW, TOTER2, RG, RF, LGNEW, LGTR, SRGOAL, FRGOAL, SRSTEP)
                if (TBR .or. ALC) goto 002
                if (SRGOAL .or. FRGOAL) then

                  if (allocated(TOTER2)) deallocate(TOTER2)
                  if (allocated(TOTPATH)) deallocate(TOTPATH)
                  if (allocated(CUTRING)) deallocate(CUTRING)
                  if (allocated(STRST)) deallocate(STRST)
                  goto 002

                endif
                do RL=1, DLGTR
                  CHK2(TOTER(RL))=.true.
                enddo
                if (IDZ.eq.0 .and. CUTRING(RH)) CHK2(TOTPATH(RH,1))=.true.

              enddo
            enddo

            if (allocated(TOTER2)) deallocate(TOTER2)

          endif

        endif

        if (IDZ.eq.0 .and. CUTRING(RH)) CHK2(TOTPATH(RH,1))=.false.

      enddo

    else

      SRGOAL=.false.

    endif

    if (allocated(TOTPATH)) deallocate(TOTPATH)
    if (allocated(CUTRING)) deallocate(CUTRING)
    if (allocated(STRST)) deallocate(STRST)

  enddo

endif

002 continue

do RG=1, DLGTR
  CHK2(TOTER(RG))=.false.
enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SEARCH_RINGS allocation of ",a15)

END SUBROUTINE

RECURSIVE SUBROUTINE PSEARCH(DLPATH,TPATH,CUTPATH,STPATH,NPATH,ACRING,AT0,AT1,AT2,IDT1,IDT2,PMAX,DMED,DARING,CSTEP)

USE PARAMETERS

INTEGER, INTENT(IN) :: AT0, AT1, AT2, IDT1, IDT2
INTEGER, INTENT(IN) :: PMAX, DMED, DARING, CSTEP
INTEGER :: AT3, AT4, AT5, AT6, AT7
INTEGER :: DUV, DUW, DVW

INTEGER, INTENT(INOUT) :: NPATH

INTEGER, DIMENSION(DMED) :: ACRING
INTEGER, DIMENSION(PMAX*PMAX), INTENT(INOUT) :: STPATH
INTEGER, DIMENSION(PMAX*PMAX,PMAX), INTENT(INOUT) :: TPATH

LOGICAL, DIMENSION(PMAX*PMAX), INTENT(INOUT) :: CUTPATH

LOGICAL :: VAL1, VAL2
LOGICAL :: TOUCH
LOGICAL, INTENT(INOUT) :: DLPATH

CHK(AT1)=.true.

if (AT1 .eq. AT2 .and. ANNEAUX%INDICE .eq. PMAX) then

  NPATH=NPATH+1
  TMP => ANNEAUX
  TPATH(NPATH,PMAX)=TMP%ELEMENT
  do AT3=PMAX-1, 1, -1
    TMP=>TMP%PAST
    TPATH(NPATH,AT3)=TMP%ELEMENT
  enddo

else

  do AT4=1, CPAT(AT1)

    AT3=VPAT(AT1,AT4)

    if (.not.CHK(AT3)) then

      call DO_LIST(AT3, 1)
      if (AT3 .eq. AT2 .and. ANNEAUX%INDICE .eq. PMAX) then

        NPATH=NPATH+1
        TMP => ANNEAUX
        TPATH(NPATH,PMAX)=TMP%ELEMENT
        do AT5=PMAX-1, 1, -1
          TMP => TMP%PAST
          TPATH(NPATH,AT5)=TMP%ELEMENT
        enddo

      elseif (ANNEAUX%INDICE.lt.PMAX .and. .not.CHK2(AT3)) then

        TOUCH=.false.
        AT7=0
        VAL1=.false.
        VAL2=.false.
        do AT5=1, CPAT(AT3)
          AT6=VPAT(AT3,AT5)
          if (AT6 .eq. AT0) VAL1=.true.
          if (AT6 .eq. AT2) VAL2=.true.
          if (CHK2(AT6)) then
            AT7=AT7+1
            if (AT6.ne.AT0 .and. AT6.ne.AT2) STPATH(NPATH+1)=AT6
          endif
        enddo
        AT6=0
        do AT5=1, DMED
          if (ACRING(AT5) .eq. STPATH(NPATH+1)) then
            AT6=AT5
            exit
          endif
        enddo
        if (AT7 .eq. 0) then
          TOUCH=.false.
        elseif (AT7.eq.1 .and. VAL1 .and. .not.VAL2) then
          TOUCH=.false.
        elseif (AT7.eq.1 .and. VAL2 .and. .not.VAL1) then
          TOUCH=.false.
        elseif (AT7.eq.1 .and. .not.VAL1 .and. .not.VAL2) then
          TOUCH=.true.
        elseif (AT7.eq.2 .and. VAL1 .and. VAL2 .and. PMAX.eq.2) then
          TOUCH=.false.
        elseif (AT7.gt.2 .and. VAL1 .and. VAL2 .and. PMAX.eq.2) then
          if (DLPATH) then
            TOUCH=.true.
          else
            if (AT6 .ne. 0) then
              if (AT6 .lt. IDT1) then
                DUV=IDT1-AT6
                DVW=IDT2-IDT1
                DUW=DMED-(IDT2-AT6)
              elseif(AT6 .lt. IDT2) then
                DUV=AT6-IDT1
                DVW=DMED-(AT2-AT1)
                DUW=IDT2-AT6
              elseif(AT6 .gt. IDT2) then
                DUV=DMED-(AT6-IDT1)
                DVW=IDT2-IDT1
                DUW=AT6-IDT2
              endif
              if (DUV.lt.DARING-1 .and. DUW.lt.DARING-1) then
                CUTPATH(NPATH+1)=.true.
                TOUCH=.false.
              elseif (DVW.lt.DARING-1 .and. DUW.lt.DARING-1) then
                CUTPATH(NPATH+1)=.true.
                TOUCH=.false.
              elseif (DUV.lt.DARING-1 .and. DVW.lt.DARING-1) then
                CUTPATH(NPATH+1)=.true.
                TOUCH=.false.
              else
                TOUCH=.true.
              endif
            else
               CUTPATH(NPATH+1)=.true.
               TOUCH=.false.
            endif
          endif
        else
          TOUCH=.true.
        endif
        if (.not.TOUCH) call PSEARCH(DLPATH,TPATH,CUTPATH,STPATH,NPATH,ACRING,AT0,AT3,AT2,IDT1,IDT2,PMAX,DMED,DARING,CSTEP)

      endif

      ANNEAUX => ANNEAUX%PAST
      deallocate(ANNEAUX%NEXT)

    endif

  enddo

endif

CHK(AT1)=.false.

END SUBROUTINE

SUBROUTINE SHORTCUTRING(IDA, IDB, IDC, TABAB, DLT)

USE PARAMETERS

INTEGER :: IDD
INTEGER :: LXY, LXZ, LYZ
INTEGER, INTENT(IN) :: IDA, IDB, IDC, DLT

INTEGER, DIMENSION(DLT), INTENT(IN) :: TABAB

if (IDA .gt. IDC) then
! IDB > IDA > IDC
  LXZ=IDA-IDC
  LXY=IDB-IDA
  LYZ=DLT-(IDB-IDC)
  if (LXY .gt. LYZ) then
    if (LXY .gt. LXZ) then
      do IDD=IDA, IDB
        call DO_LIST(TABAB(IDD), 1)
      enddo
    else
      do IDD=IDC, IDA
        call DO_LIST(TABAB(IDD), 1)
      enddo
    endif
  else
    if (LXZ .gt. LYZ) then
      do IDD=IDC, IDA
        call DO_LIST(TABAB(IDD), 1)
      enddo
    else
       do IDD=IDB, DLT
        call DO_LIST(TABAB(IDD), 1)
      enddo
      do IDD=1, IDC
        call DO_LIST(TABAB(IDD), 1)
      enddo
    endif
  endif
else
! IDB > IDA .and. IDC .gt. IDA
  if (IDC .gt. IDB) then
! IDB > IDA .and. IDC .gt. IDA .and. IDC .gt. IDB
! =>  IDC > IDB > IDA
    LXY=IDB-IDA
    LYZ=IDC-IDB
    LXZ=DLT-(IDC-IDA)
    if (LXY .gt. LYZ) then
      if (LXY .gt. LXZ) then
        do IDD=IDA, IDB
          call DO_LIST(TABAB(IDD), 1)
        enddo
      else
        do IDD=IDC, DLT
          call DO_LIST(TABAB(IDD), 1)
        enddo
        do IDD=1, IDA
          call DO_LIST(TABAB(IDD), 1)
        enddo
      endif
    else
      if (LYZ .ge. LXZ) then
        do IDD=IDB, IDC
          call DO_LIST(TABAB(IDD), 1)
        enddo
      else
        do IDD=IDA, IDB
          call DO_LIST(TABAB(IDD), 1)
        enddo
      endif
    endif
  else
! IDB > IDA .and. IDC .gt. IDA .and. IDB .gt. IDC
! =>  IDB > IDC > IDA
    LXY=DLT-(IDB-IDA)
    LYZ=IDB-IDC
    LXZ=IDC-IDA
    if (LXY .gt. LYZ) then
      if (LXY .gt. LXZ) then
        do IDD=IDB, DLT
          call DO_LIST(TABAB(IDD), 1)
        enddo
        do IDD=1, IDA
          call DO_LIST(TABAB(IDD), 1)
        enddo
      else
        do IDD=IDA, IDC
          call DO_LIST(TABAB(IDD), 1)
        enddo
      endif
    else
      if (LYZ .gt. LXZ) then
        do IDD=IDC, IDB
          call DO_LIST(TABAB(IDD), 1)
        enddo
      else
        do IDD=IDA, IDC
          call DO_LIST(TABAB(IDD), 1)
        enddo
      endif
    endif
  endif
endif

END SUBROUTINE

SUBROUTINE SAVE_RING2(TLES, TRNG, IOD, S_SAVE)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TLES, S_SAVE, TRNG, IOD
INTEGER :: idx, idy, NEWRING, IDD

INTEGER, DIMENSION(:), ALLOCATABLE :: CERCLE

IDD=TLES*2+IOD

if (allocated(CERCLE)) deallocate(CERCLE)
allocate(CERCLE(IDD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "CERCLE"
  ALC=.true.
  goto 002
endif

! A ring has been found, we need to check if it has already been found or not

do idx=1, IDD

! Creation of the tab for the numerical sorting of the list
  CERCLE(idx)=TOTEST2(idx)

enddo

! Sorting
call TRI(CERCLE, IDD)
!call SORT3(CERCLE, IDD)

NEWRING=0

if (TRNG .eq. 1) then

  TABNUR => NRING
  TABSAVR => RINGSAVED
  TABORDR => RINGORD
  TABID => INDR

else

  TABNUR => SNRING
  TABSAVR => SRINGSAVED
  TABORDR => SRINGORD
  TABID => INDSR

endif


if (TABNUR(IDD,S_SAVE) .ne. 0) then

  do idx=1, TABNUR(IDD,S_SAVE)
! do-loop on existing rings to check if the new on has already been found

    NEWRING=0
    do idy=1, IDD
      if (CERCLE(idy) .eq. TABSAVR(IDD,idx,idy)) then
        NEWRING=0
      else
        NEWRING=1
        exit
      endif
    enddo

    if (NEWRING .eq. 0) then
      ! Already been found n-times, increment of the counter
      TABID(1+IOD,idx)=TABID(1+IOD,idx)+1
      exit
    endif

  enddo

else

  NEWRING=1

endif

if (NEWRING .eq. 1) then

! A new ring has been found
! We save the data
  TABNUR(IDD,S_SAVE)=TABNUR(IDD,S_SAVE)+1
  if (TABNUR(IDD,S_SAVE) .gt. NUMA) then
    TBR=.true.
    goto 002
  endif
  TABID(1+IOD,TABNUR(IDD,S_SAVE))=TABID(1+IOD,TABNUR(IDD,S_SAVE))+1
  do idx=1, IDD

    TABSAVR(IDD,TABNUR(IDD,S_SAVE),idx)=CERCLE(idx)
    TABORDR(IDD,TABNUR(IDD,S_SAVE),idx,S_SAVE)=TOTEST2(idx)

  enddo

endif

if (allocated(CERCLE)) deallocate(CERCLE)

002 continue

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SAVE_RING2 allocation of ",a15)

END SUBROUTINE

SUBROUTINE TESTABAB(VALTEST, LGTEST)

USE PARAMETERS

LOGICAL, INTENT(INOUT) :: VALTEST

INTEGER, INTENT(IN) :: LGTEST

INTEGER :: LTA, LTB, LTC, LTD

LTA=LOT(TOTEST2(1))
LTB=LOT(TOTEST2(2))

VALTEST=.true.
if (LTA .ne. LTB) then
  do LTD=3, 2*LGTEST
    LTC=LOT(TOTEST2(LTD))
    if (mod(LTD,2).eq.0 .and. LTC.ne.LTB) then
      VALTEST=.false.
      exit
    elseif (mod(LTD,2).ne.0 .and. LTC.ne.LTA) then
      VALTEST=.false.
      exit
    endif
  enddo
else
  VALTEST=.false.
endif

END SUBROUTINE

!********************************************************************
!
! Trouver l'index d'une particule dans une superboite
! Find the index of an atom in the supercell
!

SUBROUTINE INDORD(IDX,PR)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: IDX, PR
INTEGER :: IDY, IDZ

do IDY=1, 2*IDX+PR

IDZ=mod(TOTEST(IDY),NA)

if (IDZ .eq. 0) IDZ=NA

TOTEST2(IDY)=IDZ

enddo

END SUBROUTINE
