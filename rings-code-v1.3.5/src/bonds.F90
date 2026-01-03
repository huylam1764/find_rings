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

SUBROUTINE BONDING

USE PARAMETERS

CHARACTER (LEN=18) :: GFILE

INTEGER, DIMENSION(:), ALLOCATABLE :: SA_TMP

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Bond Properties"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

call ALLOCBONDS

! Décompte des nombres de coordination
! Evaluation of the coordination numbers

! Option OUTGEO (LOGICAL) can be activated in the parameters.F90 file
! If true local structural environment is outputted in a file named
! 'lsgeom.dat'

if (OUTGEO) then
#ifdef MPI
  call CHARINT(NOM, t_p)
  GFILE='lsgeom.dat-'//NOM(2:LEN_TRIM(NOM))
#else
  GFILE='lsgeom.dat'
#endif
  open (unit=100, file=GFILE, action='write', status='unknown')
endif

do k=1, NS

  do i=1, NA-1

    do j=i+1, NA

      if (LOT(j) .ne. LOT(i) .or. .not.ABAB) then

        call CALCRIJ(i,j,k,k)
        if (Dij .le. Gr_CUT(LOT(i),LOT(j))) then

          if (Dij .le. Gr_cutoff) then

            LA_COUNT(i,LOT(j),k)=LA_COUNT(i,LOT(j),k)+1
            if (LA_COUNT(i,LOT(j),k) .gt. MAXN) then
              if (t_p .eq. 0) write (6, 003) TL(LOT(i)), TL(LOT(j)), MAXN
#ifdef MPI
              call MPI_FINALIZE(info_p)
#endif
              STOP
            endif
            VOISK(i,LOT(j),LA_COUNT(i,LOT(j),k))=j
            LA_COUNT(j,LOT(i),k)=LA_COUNT(j,LOT(i),k)+1
            if (LA_COUNT(j,LOT(i),k) .gt. MAXN) then
              if (t_p .eq. 0) write (6, 003) TL(LOT(j)), TL(LOT(i)), MAXN
#ifdef MPI
              call MPI_FINALIZE(info_p)
#endif
              STOP
            endif
            VOISK(j,LOT(i),LA_COUNT(j,LOT(i),k))=i

          endif

        endif

      endif

    enddo

  enddo

  if (OUTGEO) call SAVE_NGB

  call ESCS(k)

  do i=1, NA

    do j=1, NSP

      MA_COUNT(LOT(i),j)=MA_COUNT(LOT(i),j)+LA_COUNT(i,j,k)
      if (DXOUT) then
        MAT_COUNT(LOT(i),j,k)=MAT_COUNT(LOT(i),j,k)+LA_COUNT(i,j,k)
      endif
      SA_COUNT(LOT(i))=SA_COUNT(LOT(i))+LA_COUNT(i,j,k)

    enddo

  enddo

enddo

if (OUTGEO) close(100)
deallocate(VOISK)

#ifdef MPI

if (t_p .eq. 0) then
  allocate(SA_TMP(NSP), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "SA_TMP"
   STOP
  endif
  do i=1, NSP
    SA_TMP(i) = SA_COUNT(i)
  enddo
endif

call MPIRBONDS
if (t_p .ne. 0) then
  goto 002
endif

#endif

allocate(NUM_GSA(NSP,NA*10), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NUM_GSA"
  STOP
endif
allocate(LISTE_GEOMSA(NSP,NA*10), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "LISTE_GEOMSA"
  STOP
endif
allocate(TOT_GSA(NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "TOT_GSA"
  STOP
endif
allocate(TGSA(NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "TGSA"
  STOP
endif
if (NS .gt. 1) then
  allocate(TOT_GEOMSA(NSP,NA*10,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "TOT_GEOMSA"
    STOP
  endif
  allocate(ECT_GEOMSA(NSP,NA*10), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "ECT_GEOMSA"
    STOP
  endif
endif

do i=1, NSP
  do j=1, NA*10
    NUM_GSA(i,j)=0
    LISTE_GEOMSA(i,j)=""
    if (NS .gt. 1) then
      do k=1, NS
        TOT_GEOMSA(i,j,k)=0
      enddo
    endif
  enddo
  TOT_GSA(i)=0
  TGSA(i)=0
enddo

do k=1, NS

  do i=1, NA

    TGESA=''
    do j=1, NSP

      call CHARINT(NOM_TMP, LA_COUNT(i,j,k))
      TGESA=TGESA(1:LEN_TRIM(TGESA))//'  '//NOM_TMP(2:LEN_TRIM(NOM_TMP))

    enddo

!      call COMPARE_A(TGESA, LGEOA, TOT_GEOMSA(LOT(i),k),  NGSA, LOT(i),k)
    call COMPARE_B(TGESA, LISTE_GEOMSA, TOT_GSA(LOT(i)), NUM_GSA, LOT(i))

  enddo

  if (NS .gt. 1) then
    do i=1, NSP
      do j=1, TOT_GSA(LOT(i))
        if (k .eq. 1) then
          TOT_GEOMSA(i,j,k)=NUM_GSA(i,j)
        else
          m=0
          do l=1, k-1
            m=m+TOT_GEOMSA(i,j,l)
          enddo
          TOT_GEOMSA(i,j,k)=NUM_GSA(i,j)-m
        endif
      enddo
    enddo
  endif

enddo

if (NS .gt. 1) then
  allocate(MTABL(NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "MTABS"
    STOP
  endif

  do i=1, NSP
    do j=1, TOT_GSA(LOT(i))
      do k=1, NS
        MTABL(k)=dble(TOT_GEOMSA(i,j,k))
      enddo
      call MOYENNE (MTABL, NS, v)
      if (v .ne. 0) then
        call ECT_TYPE(v, MTABL, NS, ECT_GEOMSA(i,j))
      else
        ECT_GEOMSA(i,j)=0.0d0
      endif
    enddo
  enddo
  deallocate(MTABL)
endif

#ifdef MPI
if (nelem_p .gt. 1) call EESCS
#else
if (NS .gt. 1) call EESCS
#endif

do i=1, NSP

  do j=1, TOT_GSA(i)

    TGSA(i)=TGSA(i)+NUM_GSA(i,j)

  enddo

enddo

#ifdef MPI
  NS=nelem_p
#endif
call WRITE_BONDS
#ifdef MPI
  NS=cf_p(t_p)-cd_p(t_p)+1
  do i=1, NSP
    SA_COUNT(i) = SA_TMP(i)
  enddo
  deallocate(SA_TMP)
#endif

002 continue

if (CALC_RINGS) then

  allocate(CMOY(NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "CMOY"
    STOP
  endif

  do i=1, NSP
    CMOY(i)=dble(SA_COUNT(i))/NS/NBSPBS(i)
  enddo

  if (.not.(FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN)) then
    deallocate(CMOY)
  endif
  if(.not.CALC_RPROP .and. .not.(FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN)) then
    deallocate(LA_COUNT)
  endif

#ifdef MPI
  if (CALC_RPROP .and. t_p .eq. 0) then
    deallocate(LA_COUNT)
    allocate(LA_COUNT(NA,NSP,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "LA_COUNT RE-MPI"
      STOP
    endif
    do i=1, NA
    do j=1, NSP
    do k=1, NS
      LA_COUNT(i,j,k)=MPI_LA_COUNT(i,j,k)
    enddo
    enddo
    enddo
    deallocate(MPI_LA_COUNT)
  endif
#endif

else

  deallocate(LA_COUNT)

endif

deallocate(SA_COUNT)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB)=NOA
  NS=cf_p(t_p)-cd_p(t_p)+1
endif

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," BONDING allocation of ",a15)
003 FORMAT (/," Error: too much ",A2," neighbors for the ",A2," atoms.",/, &
              " Maximun number of neighbors per atom is set to MAXN = ",I2,/, &
              " If this is not big enough please edit the file 'src/parameters.F90'",/, &
              " Otherwise please check the input file and change the cutoff radius.",/, &
              /,"Exiting",/)

CONTAINS

SUBROUTINE SAVE_NGB

write (100, '("Configuration N°",i6)') k
write (100, *)
do j=1, NA
  write (100, '(A2,i6)') TL(LOT(j)), j
  m=0
  do i=1, NSP
    m=m+LA_COUNT(j,i,k)
  enddo
  write (100, '(4x,"Nc[tot]= ",i2)') m
  do i=1, NSP
    write (100, '(5x,"Nc[",A2,"]= ",i2)') TL(i), LA_COUNT(j,i,k)
    do m=1, LA_COUNT(j,i,k)
      call CALCRIJ(j, VOISK(j,i,m), k, k)
      write (100, '(10x,A2,1x,i6,1x,"at",1x,f7.5,1x,"Å")') TL(i), VOISK(j,i,m), Dij
    enddo
  enddo
enddo

END SUBROUTINE

END SUBROUTINE BONDING

SUBROUTINE COMPARE_A(TEMP, LISTEA, LONGUEUR, NUM, SPEC, PAS)

USE PARAMETERS

IMPLICIT NONE

INTEGER :: au,av
INTEGER, INTENT(IN) :: SPEC, PAS
INTEGER, INTENT(INOUT) :: LONGUEUR
INTEGER, DIMENSION(NSP,NS,NA), INTENT(INOUT) :: NUM

CHARACTER (LEN=100), INTENT(IN) :: TEMP
CHARACTER (LEN=100), DIMENSION(NSP,NS,NA), INTENT(INOUT) :: LISTEA

av=0

do au=1, LONGUEUR

  if (TEMP .eq. LISTEA(SPEC,PAS,au)) then

    av=1
    NUM(SPEC,PAS,au)=NUM(SPEC,PAS,au)+1

  endif

enddo

if (av .eq. 0) then

  LONGUEUR=LONGUEUR+1
  LISTEA(SPEC,PAS,LONGUEUR)=TEMP
  NUM(SPEC,PAS,LONGUEUR)=1

endif

END SUBROUTINE

SUBROUTINE COMPARE_B(TEMP, LISTEB, LONGUEUR, NUM, SPEC)

USE PARAMETERS

IMPLICIT NONE

INTEGER :: bu,bv
INTEGER, INTENT(IN) :: SPEC 
INTEGER, INTENT(INOUT) :: LONGUEUR
INTEGER, DIMENSION(NSP,NA*10), INTENT(INOUT) :: NUM

CHARACTER (LEN=100), INTENT(IN) :: TEMP
CHARACTER (LEN=100), DIMENSION(NSP,NA*10), INTENT(INOUT) :: LISTEB

bv=0

do bu=1, LONGUEUR

  if (TEMP .eq. LISTEB(SPEC,bu)) then

    bv=1
    NUM(SPEC,bu)=NUM(SPEC,bu)+1

  endif

enddo

if (bv .eq. 0) then

  LONGUEUR=LONGUEUR+1
  LISTEB(SPEC,LONGUEUR)=TEMP
  NUM(SPEC,LONGUEUR)=1

endif

END SUBROUTINE

