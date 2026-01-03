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

SUBROUTINE OPENDX

!
! Output position of atoms and cell in OpenDX format
! Possibilty to add voids or tetrahedras
!

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Writting OpenDX input"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

#ifdef MPI

! If MPI // we need to (re)build the full atomic position table
! before writting openx input file
allocate(MPI_FULLPOS(NA,3,nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "MPI_FULLPOS"
  STOP
endif
MPI_FULLPOS(:,:,:)=0
NTP=nbre_tranche_p8(t_p)
call MPI_GATHERV(FULLPOS,NTP,MPI_REAL8,MPI_FULLPOS,nbre_tranche_p8,displs_p8,MPI_REAL8,0,mpi_comm_world,info_p)
deallocate(FULLPOS)

if(t_p .eq. 0) then

  NS=nelem_p
  allocate(FULLPOS(NA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "FULLPOS"
    STOP
  endif
  do i=1, NA
    do j=1, 3
      do k=1, NS
        FULLPOS(i,j,k)=MPI_FULLPOS(i,j,k)
      enddo
    enddo
  enddo
  deallocate(MPI_FULLPOS)

else

  deallocate(MPI_FULLPOS)
  goto 003

endif

#endif

if (PBC .and. GLASS) call PUTINBOX(NA, NS)

call SYSTEM('mkdir -p dx')

if (DXTETRA) then
  call DXHEDRA
endif

FILE0=''
FILE0='dx/'//SYSTLABEL(1:LEN_TRIM(SYSTLABEL))//'.dx'
open (unit=11, file=FILE0, form='formatted', action="write", status='unknown')

IDR=TAILLD
if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

!---------------------------------- Box -------------------------------------- !
!---------------------- and details on chemical species ---------------------- !
call WBOX
if (IDOUT) then
  minspec=MASS(1)
  maxspec=MASS(1)
  do i=1, NSP
    minspec=min(minspec, MASS(i))
    maxspec=max(maxspec, MASS(i))
  enddo
elseif (RADOUT) then
  minspec=RVDW(1)
  maxspec=RVDW(1)
  do i=1, NSP
    minspec=min(minspec, RVDW(i))
    maxspec=max(maxspec, RVDW(i))
  enddo
elseif (RNGOUT) then
  minspec=RATRING(IDR,1,1)
  maxspec=RATRING(IDR,1,1)
  do i=2, NA
    minspec=min(minspec, RATRING(IDR,i,1))
    maxspec=max(maxspec, RATRING(IDR,i,1))
  enddo
elseif (DRNGOUT) then
  minspec=DRATRING(IDR,1,1)
  maxspec=DRATRING(IDR,1,1)
  do i=2, NA
    minspec=min(minspec, DRATRING(IDR,i,1))
    maxspec=max(maxspec, DRATRING(IDR,i,1))
  enddo
endif

call CHARINT(Nstep, o)
call WMM
call WNS(NSTP)
call WSP

do o=1, NSTP

  if (o .eq. 1) then
    u=1
  elseif (o.eq.NSTP) then
    u=NS
  else
    u=o*DELTA_S
  endif

  call CHARINT(Nstep, u)

!---------------------------- Coordonnées des atomes --------------------------- !
!------------------------------ Atomic coordinates ----------------------------- !

  do i=1, NSP

!---------------------------- Coordonnées des Clones --------------------------- !
!------------------------------ Clone coordinates ------------------------------ !

    allocate(IndexR(NA*MAXN,2), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "IndexR"
      STOP
    endif

    do j=1, 2
    do k=1, NA*MAXN
      IndexR(k,j)=0
    enddo
    enddo

    call IJCLONES(i)
    call WATOMS(i)
    call WCLONES(i)
    call WBONDS(i)
    call WCBONDS(i)

    deallocate(IndexR)
    deallocate(DIST_IJ)
    deallocate(DIST_JI)
    deallocate(Cloned)
    deallocate(Clonedwith)
    deallocate(Clone)

  enddo

  allocate(IndexR(NA*MAXN,2), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "IndexR"
    STOP
  endif

  do j=1, 2
  do k=1, NA*MAXN
    IndexR(k,j)=0
  enddo
  enddo

  call IJCLONES(NSP+1)
  call WATOMS(NSP+1)
  call WCLONES(NSP+1)
  call WBONDS(NSP+1)
  call WCBONDS(NSP+1)

  deallocate(IndexR)
  deallocate(DIST_IJ)
  deallocate(DIST_JI)
  deallocate(Cloned)
  deallocate(Clonedwith)
  deallocate(Clone)

enddo

!------------------------------------ GROUPES -----------------------------------!

call WGROUPS

close(11)

003 continue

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

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," OPENDX allocation of ",a15)

END SUBROUTINE




!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WATOMS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WATOMS(AId)

USE PARAMETERS
IMPLICIT NONE

INTEGER :: WATS
INTEGER, INTENT(IN) :: AId
CHARACTER (LEN=2) :: CAT
CHARACTER (LEN=15) :: NomA, NomB, IdAt

if (AId .le. NSP) then
  WATS=NBSPBS(AId)
  CAT=TL(AId)
elseif (AId .eq. NSP+1) then
  WATS=NA
  CAT="TT"
endif
  
call CHARINT(NomA, WATS)

!--------------- Ecriture coordonnées des atomes --------------------------- !

TEXT=''
TEXT=OBJ//"""ca"//CAT(1:LEN_TRIM(CAT))//NStep(2:LEN_TRIM(NStep))//CLASS3//NomA(1:LEN_TRIM(NomA))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NA
! Les coordonnées des atomes considérés
  if (LOT(l) .eq. AId .or. AId .eq. NSP+1) then
    write (11, 001)  FULLPOS(l,1,u), FULLPOS(l,2,u), FULLPOS(l,3,u)
  endif
enddo
write (11, 002)
write (11,*)
TEXT=''
TEXT=OBJ//"""da"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS0//NomA(2:LEN_TRIM(NomA))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NA
  if (LOT(l) .eq. AId .or. AId .eq. NSP+1) then
! Détermine la taille des sphères pour les atomes
    if (IDOUT) then
      write (11, *) MASS(LOT(l))
    elseif (RADOUT) then
      write (11, *) RVDW(LOT(l))
    elseif (RNGOUT) then
      write (11, *) RATRING(IDR,l,u)
    elseif (DRNGOUT) then
      write (11, *) DRATRING(IDR,l,u)
    endif
  endif
enddo
write (11, 002)
write (11, *)
TEXT=''
if ((RNGOUT.or.DRNGOUT) .and. DOAMPAT) then
  TEXT=OBJ//"""Na"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS9//NomA(2:LEN_TRIM(NomA))//DATAF
else
  TEXT=OBJ//"""Na"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS7//NomA(2:LEN_TRIM(NomA))//DATAF
endif
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NA
  if (LOT(l) .eq. AId .or. AId .eq. NSP+1) then
    call CHARINT(NomB, l)
    IdAt=TL(LOT(l))(1:LEN_TRIM(TL(LOT(l))))//NomB(2:LEN_TRIM(NomB))
    if ((RNGOUT .or. DRNGOUT) .and. DOAMPAT) then
      call CHARINT(Nom, AMPAT(l,u))
      write (11, *) """"//IdAt(1:LEN_TRIM(IdAt))//"-"//Nom(2:LEN_TRIM(Nom))//""""
    else
      write (11, *) """"//IdAt(1:LEN_TRIM(IdAt))//""""
    endif
  endif
enddo
write (11, 002)
write (11, *)

write (11, *)"Object ""Atoms_field"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""" class field"
write (11, *)"component ""positions"" ""ca"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)"component ""data"" ""da"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)"component ""label"" ""Na"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WCLONES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WCLONES(AId)

USE PARAMETERS
IMPLICIT NONE

INTEGER :: WATS, WVAL, NCSAVED
INTEGER, INTENT(IN) :: AId
CHARACTER (LEN=3) :: CAT
CHARACTER (LEN=15) :: NomA, NomB, IdAt

WATS=0
do l=1, NC
  if (LOT(Cloned(l)) .eq. AId .or. AId .eq. NSP+1) WATS=WATS+1
enddo
if (AId .le. NSP) then
  CAT=TL(AId)(1:LEN_TRIM(TL(AId)))//"c"
elseif (AId .eq. NSP+1) then
  CAT="TTc"
endif

if (WATS .eq. 0) then
  WVAL=0.0
  WATS=1
  NCSAVED=NC
  NC=1
else
  WVAL=1.0
endif

call CHARINT(NomA, WATS)

!--------------- Ecriture coordonnées des clones --------------------------- !

TEXT=''
TEXT=OBJ//"""cl"//CAT(1:LEN_TRIM(CAT))//NStep(2:LEN_TRIM(NStep))//CLASS3//NomA(1:LEN_TRIM(NomA))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NC
  if (WVAL .eq. 0.0d0) then
    write (11, 001) 0.0d0, 0.0d0, 0.0d0
  else
!   Les coordonnées des atomes considérés
    if (LOT(Cloned(l)) .eq. AId .or. AId .eq. NSP+1) then
      write (11, 001)  Clone(l,1)*WVAL, Clone(l,2)*WVAL, Clone(l,3)*WVAL
    endif
  endif
enddo
write (11, 002)
write (11,*)
TEXT=''
TEXT=OBJ//"""dl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS0//NomA(2:LEN_TRIM(NomA))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NC
  if (WVAL .eq. 0.0d0) then
    write (11, *) 0.0d0
  else
    if (LOT(Cloned(l)) .eq. AId .or. AId .eq. NSP+1) then
      if (IDOUT) then
        write (11, *) MASS(LOT(Cloned(l)))
      elseif (RADOUT) then
        write (11, *) RVDW(LOT(Cloned(l)))
      elseif (RNGOUT) then
        write (11, *) RATRING(IDR,Cloned(l),u)
      elseif (DRNGOUT) then
        write (11, *) DRATRING(IDR,Cloned(l),u)
      endif
    endif
  endif
enddo
write (11, 002)
write (11, *)
TEXT=''
if ((RNGOUT.or.DRNGOUT) .and. DOAMPAT) then
  TEXT=OBJ//"""Nl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS9//NomA(2:LEN_TRIM(NomA))//DATAF
else
  TEXT=OBJ//"""Nl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//CLASS7//NomA(2:LEN_TRIM(NomA))//DATAF
endif
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do l=1, NC
  if (WVAL .eq. 0) then
     write (11, '(A11)') """No clones"""
  else
    if (LOT(Cloned(l)) .eq. AId .or. AId .eq. NSP+1) then
      call CHARINT(NomB, Cloned(l))
      IdAt=TL(LOT(Cloned(l)))//NomB(2:LEN_TRIM(NomB))//"*"
      if ((RNGOUT .or. DRNGOUT) .and. DOAMPAT) then
        call CHARINT(Nom, AMPAT(Cloned(l),u))
        write (11, *) """"//IdAt(1:LEN_TRIM(IdAt))//"-"//Nom(2:LEN_TRIM(Nom))//""""
      else
        write (11, *) """"//IdAt(1:LEN_TRIM(IdAt))//""""
      endif
    endif
  endif
enddo

write (11, 002)
write (11, *)

if (WVAL .eq. 0.d0) NC=NCSAVED

write (11, *)"Object ""Clones_field"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""" class field"
write (11, *)"component ""positions"" ""cl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)"component ""data"" ""dl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)"component ""label"" ""Nl"//CAT(1:LEN_TRIM(CAT))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WBONDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WBONDS(BID)

USE PARAMETERS
IMPLICIT NONE

INTEGER, INTENT(IN) :: BID
INTEGER :: NCS
CHARACTER (LEN=4) :: CBO
CHARACTER (LEN=15) :: NomL4, NomL2, NomL6

if (BID .le. NSP) then
  CBO=TL(BID)(1:(LEN_TRIM(TL(BID))))//TL(BID)(1:(LEN_TRIM(TL(BID))))
else
  CBO="TTTT"
endif
NCS=0
!do p=1, NBONDS
!  if (DIST_IJ(p) .le. Gr_CUT(LOT(IndexR(p,1)),LOT(IndexR(p,2)))) then
!    if (DIST_IJ(p) .le. Gr_cutoff) then
!      NCS=NCS+1
!    endif
!  endif
!enddo
NCS=NBONDS
if (NCS .eq. 0) then
  call CHARINT(NomL2, 1)
  call CHARINT(NomL4, 2)
  call CHARINT(NomL6, 6)
else
!  NCS=2*NBONDS
  call CHARINT(NomL2, NCS)
  call CHARINT(NomL4, 2*NCS)
  call CHARINT(NomL6, 6*NCS)
endif

TEXT=''
TEXT=OBJ//"""cl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS3//NomL4(2:LEN_TRIM(NomL4))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))

if (NCS .eq. 0) then
  write (11, 001) 0.0d0, 0.0d0, 0.0d0
  write (11, 001) 0.0d0, 0.0d0, 0.0d0
else
  m=1
  do p=1, NBONDS
    if (DIST_IJ(p) .eq. DIST_JI(p)) then
      write (11, 001) FULLPOS(IndexR(p,1),1,u), FULLPOS(IndexR(p,1),2,u), FULLPOS(IndexR(p,1),3,u)
      p1= (FULLPOS(IndexR(p,1),1,u)+FULLPOS(IndexR(p,2),1,u))/2
      p2= (FULLPOS(IndexR(p,1),2,u)+FULLPOS(IndexR(p,2),2,u))/2
      p3= (FULLPOS(IndexR(p,1),3,u)+FULLPOS(IndexR(p,2),3,u))/2
      write (11, 001) p1, p2, p3
    else
      write (11, 001) FULLPOS(IndexR(p,1),1,u), FULLPOS(IndexR(p,1),2,u), FULLPOS(IndexR(p,1),3,u)
      p1= (FULLPOS(IndexR(p,1),1,u)+FULLPOS(Cloned(m),1,u))/2
      p2= (FULLPOS(IndexR(p,1),2,u)+FULLPOS(Cloned(m),2,u))/2
      p3= (FULLPOS(IndexR(p,1),3,u)+FULLPOS(Cloned(m),3,u))/2
      write (11, 001) p1, p2, p3
      m=m+2
    endif
  enddo
endif
write (11, 002)
write (11, *)
write (11, *)
write (11, 006)
write (11, *)
TEXT=''
TEXT=OBJ//"""cnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS2//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
if (NCS .eq. 0) then
  write (11, *) 0, 1
else
  p=0
  do while (p .lt. 2*NCS)
    write (11, *) p, p+1
    p=p+2
  enddo
endif
write (11, 003)
write (11, 004) 
write (11, *)
TEXT=''
TEXT=OBJ//"""dl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS0//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
if (NCS .eq. 0) then
  write (11, '(f7.3)') 0.0
else
  do p=1, NCS
    if (IDOUT) then
      write (11, *) MASS(LOT(IndexR(p,1)))
    elseif (RADOUT) then
      write (11, *) RVDW(LOT(IndexR(p,1)))
    elseif (RNGOUT) then
      write (11, *) RATRING(IDR,IndexR(p,1),u)
    elseif (DRNGOUT) then
      write (11, *) DRATRING(IDR,IndexR(p,1),u)
    endif
  enddo
endif
write (11, 005)
write (11, 004)
write (11, *)
!TEXT=OBJ//"""nl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASSC//NomL2(2:LEN_TRIM(NomL2))//DATAF
!write (11, '(a90)') TEXT(1:LEN_TRIM(TEXT))
!write (11, *) i
write (11, 005)
write (11, *)
write (11, *) OBJ//"""liaisons_field"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""" class field"
write (11, *) "component ""positions"" ""cl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
!write (11, *) "component ""mark"" ""ml"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *) "component ""connections"" ""cnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *) "component ""data"" ""dl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
!write (11, *) "component ""label"" ""nl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")
006 FORMAt ("attribute ""element type"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WCBONDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WCBONDS(BID)

USE PARAMETERS
IMPLICIT NONE

INTEGER, INTENT(IN) :: BID
INTEGER :: VCBL

CHARACTER (LEN=5) :: CBO
CHARACTER (LEN=15) :: NomL4, NomL2, NomL6

if (BID .le. NSP) then
  CBO=TL(BID)(1:(LEN_TRIM(TL(BID))))//TL(BID)(1:(LEN_TRIM(TL(BID))))//"c"
else
  CBO="TTTTc"
endif

VCBL=0
do l=1, NBONDS
  if (DIST_IJ(l) .ne. DIST_JI(l)) then
    VCBL=VCBL+1
  endif
enddo

if (VCBL .eq. 0) then
  call CHARINT(NomL2, 1)
  call CHARINT(NomL4, 2)
  call CHARINT(NomL6, 6)
else
  VCBL=2*VCBL
  call CHARINT(NomL2, VCBL)
  call CHARINT(NomL4, 2*VCBL)
  call CHARINT(NomL6, 6*VCBL)
endif

TEXT=''
TEXT=OBJ//"""ccl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS3//NomL4(2:LEN_TRIM(NomL4))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))

if (VCBL .eq. 0) then
  write (11, 001) 0.0d0, 0.0d0, 0.0d0
  write (11, 001) 0.0d0, 0.0d0, 0.0d0
else
  m=1
  do p=1, NBONDS
    if (DIST_IJ(p) .ne. DIST_JI(p)) then
      
      write (11, 001) Clone(m,1), Clone(m,2), Clone(m,3)
      p1= (FULLPOS(IndexR(p,2),1,u)+Clone(m,1))/2
      p2= (FULLPOS(IndexR(p,2),2,u)+Clone(m,2))/2
      p3= (FULLPOS(IndexR(p,2),3,u)+Clone(m,3))/2
      write (11, 001) p1, p2, p3
      p1= (Clone(m+1,1)+FULLPOS(IndexR(p,1),1,u))/2
      p2= (Clone(m+1,2)+FULLPOS(IndexR(p,1),2,u))/2
      p3= (Clone(m+1,3)+FULLPOS(IndexR(p,1),3,u))/2
      write (11, 001) p1, p2, p3
      write (11, 001) FULLPOS(IndexR(p,1),1,u), FULLPOS(IndexR(p,1),2,u), FULLPOS(IndexR(p,1),3,u)
      m=m+2
    endif
  enddo
endif
write (11, 002)
write (11,*)
write (11, 006)
write (11, *)
TEXT=''
TEXT=OBJ//"""ccnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS2//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
if (VCBL .eq. 0) then
  write (11, *) 0, 1
else
  p=0
  do while (p .lt. 2*VCBL)
    write (11, *) p, p+1
    p=p+2
  enddo
endif
write (11, 003)
write (11, 004) 
write (11, *)
TEXT=''
TEXT=OBJ//"""cdl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASS0//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
if (VCBL .eq. 0) then
  write (11, '(f7.3)') 0.0
else
  do p=1, NBONDS
    if (DIST_IJ(p) .ne. DIST_JI(p)) then
      if (IDOUT) then
        write (11, *) MASS(LOT(IndexR(p,1)))
        write (11, *) MASS(LOT(IndexR(p,1)))
      elseif (RADOUT) then
        write (11, *) RVDW(LOT(IndexR(p,1)))
        write (11, *) RVDW(LOT(IndexR(p,1)))
      elseif (RNGOUT) then
        write (11, *) RATRING(IDR,IndexR(p,1),u)
        write (11, *) RATRING(IDR,IndexR(p,1),u)
      elseif (DRNGOUT) then
        write (11, *) DRATRING(IDR,IndexR(p,1),u)
        write (11, *) DRATRING(IDR,IndexR(p,1),u)
      endif
    endif
  enddo
endif
write (11, 005)
write (11, 004)
write (11, *)
!TEXT=OBJ//"""cnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//CLASSC//NomL2(2:LEN_TRIM(NomL2))//DATAF
!write (11, '(a90)') TEXT(1:LEN_TRIM(TEXT))
!write (11, *) 
!write (11, 005)
write (11, *) OBJ//"""lclones_field"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""" class field"
write (11, *) "component ""positions"" ""ccl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
!write (11, *) "component ""mark"" ""cml"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *) "component ""connections"" ""ccnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *) "component ""data"" ""cdl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
!write (11, *) "component ""label"" ""cnl"//CBO(1:LEN_TRIM(CBO))//Nstep(2:LEN_TRIM(Nstep))//""""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")
006 FORMAt ("attribute ""element type"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE   WBOX   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WBOX

USE PARAMETERS
IMPLICIT NONE

!write (11, 001)
write (11, 002)
write (11, 003) lvect(1,1), lvect(1,2), lvect(1,3)
write (11, 003) lvect(2,1), lvect(2,2), lvect(2,3)
write (11, 003) lvect(3,1), lvect(3,2), lvect(3,3)
write (11, *)
!write (11, 006)
!write (11, *)
write (11, 007)
write (11, 005) lvect(1,1), lvect(1,2), lvect(1,3), lvect(2,1), lvect(2,2), lvect(2,3), lvect(3,1), lvect(3,2), lvect(3,3)
write (11, *)
!write (11, 008)
!write (11, *)
write (11, 009)
!write (11, 010)
write (11, 011)
write (11, 012)
write (11, *)


!001 FORMAT ("Object ""xyz_box"" class gridpositions counts 2 2 2")
002 FORMAT ("Object ""box_liaisons"" class array type float rank 1 shape 3 items 3 data follows")
!002 FORMAT (" origin 0.0000000000      0.0000000000      0.0000000000")
003 FORMAT (f15.10,2x,f15.10,2x,f15.10)
!004 FORMAT (" delta ",f15.10,2x,f15.10,2x,f15.10)
!005 FORMAT (" delta ",f15.10,2x,f15.10,2x,f15.10)
005 FORMAT (f15.10,8(2x,f15.10))
!006 FORMAT ("Object ""box_liaisons"" class gridconnections 2 2 2")
!007 FORMAT ("Object ""data_liaisons_box"" class constantarray type float rank 0 items 1 data follows")
007 FORMAT ("Object ""data_liaisons_box"" class array type float rank 1 shape 9 items 1 data follows")

!008 FORMAT ("attribute ""dep"" string ""connections""")
009 FORMAT ("Object ""liaison_box_field"" class field")
!010 FORMAT ("component ""positions""  ""xyz_box""")
011 FORMAT ("component ""data"" ""box_liaisons""")
012 FORMAT ("component ""connections"" ""data_liaisons_box""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE  WGROUPS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WGROUPS

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

write (11, 001)
l=0
write (11, 002) l
l=l+1
write (11, 003) l
l=l+1
write (11, 004) l
l=l+1
write (11, 005) l

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif

  call CHARINT(Nstep, p)
  do i=1, NSP
    l=l+1
    write (11, *) "member ",l," value ""Atoms_field"//TL(i)(1:(LEN_TRIM(TL(i))))//Nstep(2:LEN_TRIM(Nstep))//""""
    l=l+1
    write (11, *) "member ",l," value ""Clones_field"//TL(i)(1:(LEN_TRIM(TL(i))))//"c"//Nstep(2:LEN_TRIM(Nstep))//""""
    l=l+1
    DLABEL=TL(i)(1:(LEN_TRIM(TL(i))))//TL(i)(1:(LEN_TRIM(TL(i))))
    write (11, *) "member ",l," value ""liaisons_field"//DLABEL(1:LEN_TRIM(DLABEL))//Nstep(2:LEN_TRIM(Nstep))//""""
    l=l+1
    write (11, *) "member ",l," value ""lclones_field"//DLABEL(1:LEN_TRIM(DLABEL))//"c"//Nstep(2:LEN_TRIM(Nstep))//""""
  enddo
  l=l+1
  write (11, *) "member ",l," value ""Atoms_fieldTT"//Nstep(2:LEN_TRIM(Nstep))//""""
  l=l+1
  write (11, *) "member ",l," value ""Clones_fieldTTc"//Nstep(2:LEN_TRIM(Nstep))//""""
  l=l+1
  write (11, *) "member ",l," value ""liaisons_fieldTTTT"//Nstep(2:LEN_TRIM(Nstep))//""""
  l=l+1
  write (11, *) "member ",l," value ""lclones_fieldTTTTc"//Nstep(2:LEN_TRIM(Nstep))//""""

enddo


001 FORMAT ("Object ""tout"" class group")
002 FORMAT (" member ",I12,"  value ""liaison_box_field""")
003 FORMAT (" member ",I12,"  value ""minmax_field""")
004 FORMAT (" member ",I12,"  value ""NumSteps""")
005 FORMAT (" member ",I12,"  value ""species_field""")

END SUBROUTINE


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE IJCLONES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE IJCLONES(VCL)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: VCL

LOGICAL :: FCLONES

  m=0

  do j=1, NA
    do k=1, NA
      FCLONES=.false.
      if (LOT(j) .eq. VCL .and. k.ne.j) then
        FCLONES=.true.
      elseif (VCL .eq. NSP+1 .and. k.ne.j) then
        FCLONES=.true.
      endif
      if (FCLONES) then
        call CALCRIJ(j,k,u,u)
        if (Dij .le. Gr_CUT(LOT(j),LOT(k))) then
          if (Gr_CUT(LOT(j),LOT(k)) .le. Gr_cutoff) then
            m=m+1
            IndexR(m,1) = j
            IndexR(m,2) = k
          else if (Dij .le. Gr_cutoff) then
            m=m+1
            IndexR(m,1) = j
            IndexR(m,2) = k
          endif
        endif
      endif
    enddo
  enddo

  NBONDS=m

!  call CLASS(NA*MAXN, IndexR)

  allocate (DIST_IJ(NBONDS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "DIST_IJ"
    STOP
  endif
  allocate (DIST_JI(NBONDS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "DIST_JI"
    STOP
  endif

! Nombre de clone par atome = Cloned
  allocate (Cloned(2*NBONDS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Cloned"
    STOP
  endif
  allocate (Clonedwith(2*NBONDS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Clonedwith"
    STOP
  endif
! Coordonnées des clones
  allocate (Clone(2*NBONDS,3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Clone"
    STOP
  endif

  do j=1, 2*NBONDS
    Cloned(j)=0
    ClonedWith(j)=0
  enddo

  k=0
  m=0

  do j=1, NBONDS

    p1= (FULLPOS(IndexR(j,1),1,u)-FULLPOS(IndexR(j,2),1,u))**2
    p2= (FULLPOS(IndexR(j,1),2,u)-FULLPOS(IndexR(j,2),2,u))**2
    p3= (FULLPOS(IndexR(j,1),3,u)-FULLPOS(IndexR(j,2),3,u))**2
    DIST_IJ(j)=sqrt(p1+p2+p3)
    call CALCRIJ(IndexR(j,1), IndexR(j,2), u, u)
    DIST_JI(j)=Dij
    if (DIST_IJ(j) .ne. DIST_JI(j)) then
      k=k+1
      Cloned(k)=IndexR(j,1)
      ClonedWith(k)=IndexR(j,2)
      do l=1, 3
        Clone(k,l)= FULLPOS(ClonedWith(k),l,u) + Rij(l)
      enddo
      k=k+1
      Cloned(k)=IndexR(j,2)
      ClonedWith(k)=IndexR(j,1)
      do l=1, 3
        Clone(k,l)= FULLPOS(ClonedWith(k),l,u) - Rij(l)
      enddo
    endif

  enddo

  NC=k

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," IJCLONES allocation of ",a15) 

END SUBROUTINE




!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE CLASS  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE CLASS(NUM, IndexR)

IMPLICIT NONE

INTEGER :: i,k,l
INTEGER :: tmp1, tmp2

INTEGER, INTENT(IN) :: NUM
INTEGER, DIMENSION (NUM,2), INTENT(INOUT) :: IndexR

l=1
i=2
do while (i .lt. NUM)

  k=i

  do while (k .le. NUM)

    if (((IndexR(k,1) .eq. IndexR(i-1,2)) .or. (IndexR(k,2) .eq. IndexR(i-1,2))) .and. (k .ne. l)) then

      tmp1 = IndexR(i,1)
      tmp2 = IndexR(i,2)

      if (IndexR(k,1) .eq. IndexR(i-1,2)) then

        IndexR(i,1)= IndexR(k,1)
        IndexR(i,2)= IndexR(k,2)
        IndexR(k,1)= tmp1
        IndexR(k,2)= tmp2

      elseif (IndexR(k,2) .eq. IndexR(i-1,2)) then

        IndexR(i,1)= IndexR(k,2)
        IndexR(i,2)= IndexR(k,1)
        IndexR(k,1)= tmp2
        IndexR(k,2)= tmp1

      endif

    endif

    if (((IndexR(k,1) .eq. IndexR(i-1,1)) .or. (IndexR(k,2) .eq. IndexR(i-1,1))) .and. (k .ne. l)) then

      tmp1 = IndexR(i,1)
      tmp2 = IndexR(i,2)

      if (IndexR(k,1) .eq. IndexR(i-1,1)) then

        IndexR(i,1)= IndexR(k,1)
        IndexR(i,2)= IndexR(k,2)
        IndexR(k,1)= tmp1
        IndexR(k,2)= tmp2

      elseif (IndexR(k,2) .eq. IndexR(i-1,1)) then

        IndexR(i,1)= IndexR(k,2)
        IndexR(i,2)= IndexR(k,1)
        IndexR(k,1)= tmp2
        IndexR(k,2)= tmp1

      endif

    endif

    k=k+1

  enddo

  l=k-1

  i=i+1

enddo

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE   WMM  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE WMM

USE PARAMETERS
IMPLICIT NONE

write (11, 001)
write (11, 002) minspec, maxspec
write (11, *)
write (11, 003)
write (11, 004)
write (11, *)


001 FORMAT ("Object ""minmax"" class array type float rank 1 shape 2 items 1 data follows")
002 FORMAT (f15.10,5x,f15.10) 
003 FORMAT ("Object ""minmax_field"" class field")
004 FORMAT ("component ""data"" ""minmax""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE   WNS  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE WNS(NVALUE)

USE PARAMETERS
IMPLICIT NONE

INTEGER, INTENT (IN) :: NVALUE

write (11, 001)
write (11, 002) NVALUE
write (11, *)
write (11, 003)
write (11, 004)
write (11, *)


001 FORMAT ("Object ""nstep"" class array type int rank 0 items 1 data follows")
002 FORMAT (i5)
003 FORMAT ("Object ""NumSteps"" class field")
004 FORMAT ("component ""data"" ""nstep""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE   WSP  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE WSP

USE PARAMETERS

IMPLICIT NONE

write (11, 002)
write (11, *) NSP
write (11, *)
write (11, 009) NSP
do m=1, NSP
  write (11, *) m
enddo
write (11, *)
write (11, 004) NSP
do m=1, NSP
 write (11, '(A4)') """"//TL(m)//""""
enddo
write (11,*)
write (11, 005)
write (11, 006)
write (11, 007)
write (11, 008)
write (11,*)

002 FORMAT ("Object ""species_data"" class array type int rank 0 items 1 data follows")
004 FORMAT ("Object ""species_label"" class array type string rank 1 shape 4 items ",I2," data follows")
005 FORMAT ("Object ""species_field"" class field") 
006 FORMAT (" component ""data"" ""species_data""")
007 FORMAT (" component ""label"" ""species_label""")
008 FORMAT (" component ""mark"" ""species_mark""")
009 FORMAT ("Object ""species_mark"" class array type int rank 0 items ",I2," data follows")

END SUBROUTINE

