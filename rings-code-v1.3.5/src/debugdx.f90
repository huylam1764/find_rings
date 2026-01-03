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


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!! Subroutine used to plot the strong ring search for debugging !!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE DEBUGINIT(ATID, SIZEID)

USE PARAMETERS

IMPLICIT NONE

INTEGER :: RDB
INTEGER, INTENT(IN) :: ATID, SIZEID

call SYSTEM ('mkdir -p dx/debug')

call CHARINT(Nom, ATID)
call CHARINT(Nom2,SIZEID)

RDB=mod(ATID,NA)
if (RDB .eq. 0) RDB=NA

TEXT=''
TEXT='dx/debug/'//TL(LOT(RDB))(1:LEN_TRIM(TL(LOT(RDB))))//'-'//Nom(2:LEN_TRIM(Nom))
TEXT=TEXT(1:LEN_TRIM(TEXT))//'-s-'//Nom2(2:LEN_TRIM(Nom2))//'.dx'
open (unit=11, file=TEXT, action="write", status='unknown')

call WBOX

! Using the numbers 1, 2, 3 and 4 as color map
minspec=1
maxspec=4
call WMM

! Take care to change the NS value after the run
call WNS(NS)

close(11)

open (unit=20, file='dx/debug/groups', action="write", status='unknown')

write (20, 001)
NOS=0
write (20, 002) NOS
NOS=NOS+1
write (20, 003) NOS
NOS=NOS+1
write (20, 004) NOS

close(20)

001 FORMAT ("Object ""tout"" class group")
002 FORMAT (" member ",I12,"  value ""liaison_box_field""")
003 FORMAT (" member ",I12,"  value ""minmax_field""")
004 FORMAT (" member ",I12,"  value ""NumSteps""")

END SUBROUTINE

SUBROUTINE DEBUGDX(ATID, SIZEID, NUMID)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: ATID, SIZEID, NUMID
INTEGER :: DG, DF, DH, RDA

INTEGER, DIMENSION(:), ALLOCATABLE :: LTAT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: SPRCNT

LOGICAL :: ATIN

call CHARINT(Nom, ATID)
call CHARINT(Nom2, SIZEID)

allocate(LTAT(4), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LTAT"
  STOP
endif
allocate(SPRCNT(4,4), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SPRCNT"
  STOP
endif

LTAT(:)=0
SPRCNT(:,:)=0

do DG=1, NNA
  ATIN=.false.
  TMP => FIRST
  if (TMP%ELEMENT .eq. DG) then
      ATIN=.true.
  else
    do DF=1, ANNEAUX%INDICE
      TMP => TMP%NEXT
      if (TMP%ELEMENT .eq. DG) then
        ATIN=.true.
        exit
      endif
    enddo
  endif
  if (ATIN) then
    if (DG.eq.FIRST%ELEMENT) then
! Atom at the origin of the search for this step
      VALID(DG)=1
    else
! Atom in the ring presently tested
      VALID(DG)=2
    endif
  else
    if (CHK2(DG)) then
! Atom to be tested
      VALID(DG)=3
    else
! Atom excluded from the analysis at this step
      VALID(DG)=4
    endif
  endif
enddo

do DG=1, NNA
  LTAT(VALID(DG))=LTAT(VALID(DG))+1
  do DF=1, CONTJ(DG,1)
    SPRCNT(VALID(DG),VALID(VOISJ(DF,DG,1)))=SPRCNT(VALID(DG),VALID(VOISJ(DF,DG,1)))+1
  enddo
enddo
do DG=1, 4
do DF=1, 4
  SPRCNT(DG,DF)=SPRCNT(DG,DF)!/2
enddo
enddo

RDA=mod(ATID,NA)
if (RDA .eq. 0) RDA=NA
TEXT=''
TEXT='dx/debug/'//TL(LOT(RDA))(1:LEN_TRIM(TL(LOT(RDA))))//'-'//Nom(2:LEN_TRIM(Nom))
TEXT=TEXT(1:LEN_TRIM(TEXT))//'-s-'//Nom2(2:LEN_TRIM(Nom2))//'.dx'
open (unit=24, file=TEXT, action="write", status='old', position='append')

do DF=1, 4
   call WATRS(DF, NUMID, LTAT(DF))
enddo

NDX=1
call CHARINT(Nom2, NUMID)

do DF=1, 4

  allocate(IndexR(SPRCNT(DF,DF),2), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "IndexR ii"
    STOP
  endif
  do DH=1, SPRCNT(DF,DF)
    IndexR(DH,1)=0
    IndexR(DH,2)=0
  enddo
  Id1=DF
  Id2=DF
  call CHARINT(Nom, DF)
  GLABEL=''
  GLABEL=Nom(2:LEN_TRIM(Nom))//'-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom2(2:LEN_TRIM(Nom2))
  call IJCLDEB
  call WRBNDS
  call WRCLBDS
  deallocate(IndexR)
  deallocate(DIST_IJ)
  deallocate(Cloned)
  deallocate(Clonedwith)
  deallocate(Clone)
  NDX=NDX+1

enddo

do DF=1, 3
  Id1=DF
  do DG=DF+1, 4
    Id2=DG
    allocate(IndexR(SPRCNT(DF,DG),2), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "IndexR ij"
      STOP
    endif
    do DH=1, SPRCNT(DF,DG)
      IndexR(DH,1)=0
      IndexR(DH,2)=0
    enddo
    call CHARINT(Nom, DF)
    call CHARINT(Nom3, DG)
    GLABEL=''
    GLABEL=Nom(2:LEN_TRIM(Nom))//'-'//Nom3(2:LEN_TRIM(Nom3))//'-'//Nom2(2:LEN_TRIM(Nom2))
    call IJCLDEB
    call WRBNDS
    call WRCLBDS
    deallocate(IndexR)
    deallocate(DIST_IJ)
    deallocate(Cloned)
    deallocate(Clonedwith)
    deallocate(Clone)
    NDX=NDX+1
  enddo
enddo

close(24)

open (unit=20, file='dx/debug/groups', action="write", status='old', position='append')
do DF=1, 4
  NOS=NOS+1
  call CHARINT(Nom, DF)
  write (20, *) "member ",NOS," value ""Atoms_field"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//""""
enddo

do DF=1, 4
  call CHARINT(Nom, DF)
  GLABEL=''
  GLABEL=Nom(2:LEN_TRIM(Nom))//'-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom2(2:LEN_TRIM(Nom2))
  NOS=NOS+1
  write (20, *) "member ",NOS," value ""Clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
  NOS=NOS+1
  write (20, *) "member ",NOS," value ""liaison_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
  NOS=NOS+1
  write (20, *) "member ",NOS," value ""liaison_clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
enddo
do DF=1, 3
  do DG=DF+1, 4
    call CHARINT(Nom, DF)
    call CHARINT(Nom3, DG)
    GLABEL=''
    GLABEL=Nom(2:LEN_TRIM(Nom))//'-'//Nom3(2:LEN_TRIM(Nom3))//'-'//Nom2(2:LEN_TRIM(Nom2))
    NOS=NOS+1
    write (20, *) "member ",NOS," value ""Clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
    NOS=NOS+1
    write (20, *) "member ",NOS," value ""liaison_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
    NOS=NOS+1
    write (20, *) "member ",NOS," value ""liaison_clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""""
  enddo
enddo
close(20)

deallocate(SPRCNT)
deallocate(LTAT)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DEBUGDX ",a15)

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WATRS  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WATRS(ATRD, NUMRD, NBRID)

USE PARAMETERS
IMPLICIT NONE

INTEGER, INTENT(IN) :: ATRD, NUMRD, NBRID
INTEGER :: DWA, DWB

CHARACTER (LEN=15) :: Idcb

if (NBRID.eq. 0) then
  call CHARINT(Nom3,1)
else
  call CHARINT(Nom3,NBRID)
endif
call  CHARINT(Nom2, NUMRD)
call CHARINT(Nom, ATRD)

!--------------- Ecriture coordonnées des atomes --------------------------- !

TEXT=OBJ//"""ca"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//CLASS3//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NBRID .eq. 0) then
  write (24, 001) 0.0d0, 0.0d0, 0.0d0
else
  do DWA=1, NNA
! Les coordonnées des atomes considérés
    if (VALID(DWA).eq.ATRD) then
      if (PBC) then
        write (24, 001) NFULLPOS(DWA,1,1), NFULLPOS(DWA,2,1), NFULLPOS(DWA,3,1)
      else
         write (24, 001) FULLPOS(DWA,1,1), FULLPOS(DWA,2,1), FULLPOS(DWA,3,1)
      endif
    endif
  enddo
endif
write (24, 002)
write (24,*)

TEXT=OBJ//"""da"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//CLASS0//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NBRID .eq. 0) then
  write (24, '(i5)') 0
else
  do DWA=1, NNA
! Détermine la taille des sphères pour les atomes
    if (VALID(DWA).eq.ATRD) then
      write (24, '(i5)') ATRD
    endif
  enddo
endif
write (24, 002)
write (24, *)

TEXT=OBJ//"""Na"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//CLASS7//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NBRID .eq. 0) then
  write (24, '(A8)') """  """
else
  do DWA=1, NNA
    if (VALID(DWA).eq.ATRD) then
      call CHARINT(Nom, DWA)
      DWB=mod(DWA,NA)
      if (DWB.eq.0) DWB=NA
      Idcb=TL(LOT(DWB))(1:LEN_TRIM(TL(LOT(DWA))))//Nom(2:LEN_TRIM(Nom))
      write (24, '(A8)') """"//Idcb(1:LEN_TRIM(Idcb))//""""
    endif
  enddo
endif
write (24, 002)
write (24, *)

call CHARINT(Nom, ATRD)
write (24, *)"Object ""Atoms_field"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//""" class field"
write (24, *)"component ""positions"" ""ca"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//""""
write (24, *)"component ""data"" ""da"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//""""
write (24, *)"component ""label"" ""Na"//Nom(2:LEN_TRIM(Nom))//"-"//Nom2(2:LEN_TRIM(Nom2))//""""
write (24, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WRBNDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WRBNDS

USE PARAMETERS

IMPLICIT NONE

INTEGER :: MNO, NOP, OPQ, OPR

CHARACTER (LEN=15) :: NomL4, NomL2, NomL6

if (NBONDS .eq. 0) then

call CHARINT(NomL2, 1)
call CHARINT(NomL4, 2)
call CHARINT(NomL6, 6)

else

call CHARINT(NomL2, 2*NBONDS)
call CHARINT(NomL4, 4*NBONDS)
call CHARINT(NomL6, 12*NBONDS)

endif

TEXT=OBJ//"""cl"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS3//NomL4(2:LEN_TRIM(NomL4))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))

if (NBONDS .eq. 0) then

  write (24, 001) 0.0d0, 0.0d0, 0.0d0
  write (24, 001) 0.0d0, 0.0d0, 0.0d0

else
NOP=1
do MNO=1, NBONDS

  OPQ=mod(IndexR(MNO,1),NA)
  if (OPQ .eq. O) OPQ=NA
  OPR=mod(IndexR(MNO,2),NA)
  if (OPR .eq. O) OPR=NA
  if (DIST_IJ(MNO) .le. Gr_CUT(LOT(OPQ),LOT(OPR))) then
    if (PBC) then
      write (24, 001) NFULLPOS(IndexR(MNO,1),1,1), NFULLPOS(IndexR(MNO,1),2,1), NFULLPOS(IndexR(MNO,1),3,1)
      p1= (NFULLPOS(IndexR(MNO,1),1,1)+NFULLPOS(IndexR(MNO,2),1,1))/2
      p2= (NFULLPOS(IndexR(MNO,1),2,1)+NFULLPOS(IndexR(MNO,2),2,1))/2
      p3= (NFULLPOS(IndexR(MNO,1),3,1)+NFULLPOS(IndexR(MNO,2),3,1))/2
      write (24, 001) p1, p2, p3
      write (24, 001) p1, p2, p3
      write (24, 001) NFULLPOS(IndexR(MNO,2),1,1), NFULLPOS(IndexR(MNO,2),2,1), NFULLPOS(IndexR(MNO,2),3,1)
    else
      write (24, 001) FULLPOS(IndexR(MNO,1),1,1), FULLPOS(IndexR(MNO,1),2,1), FULLPOS(IndexR(MNO,1),3,1)
      p1= (FULLPOS(IndexR(MNO,1),1,1)+FULLPOS(IndexR(MNO,2),1,1))/2
      p2= (FULLPOS(IndexR(MNO,1),2,1)+FULLPOS(IndexR(MNO,2),2,1))/2
      p3= (FULLPOS(IndexR(MNO,1),3,1)+FULLPOS(IndexR(MNO,2),3,1))/2
      write (24, 001) p1, p2, p3
      write (24, 001) p1, p2, p3
      write (24, 001) FULLPOS(IndexR(MNO,2),1,1), FULLPOS(IndexR(MNO,2),2,1), FULLPOS(IndexR(MNO,2),3,1)
    endif
  else
    if (PBC) then
      write (24, 001) NFULLPOS(IndexR(MNO,1),1,1), NFULLPOS(IndexR(MNO,1),2,1), NFULLPOS(IndexR(MNO,1),3,1)
      p1= (NFULLPOS(IndexR(MNO,1),1,1)+Clone(NOP+1,1))/2
      p2= (NFULLPOS(IndexR(MNO,1),2,1)+Clone(NOP+1,2))/2
      p3= (NFULLPOS(IndexR(MNO,1),3,1)+Clone(NOP+1,3))/2
      write (24, 001) p1, p2, p3
      p1= (NFULLPOS(IndexR(MNO,2),1,1)+Clone(NOP,1))/2
      p2= (NFULLPOS(IndexR(MNO,2),2,1)+Clone(NOP,2))/2
      p3= (NFULLPOS(IndexR(MNO,2),3,1)+Clone(NOP,3))/2
      write (24, 001) p1, p2, p3
      write (24, 001) NFULLPOS(IndexR(MNO,2),1,1), NFULLPOS(IndexR(MNO,2),2,1), NFULLPOS(IndexR(MNO,2),3,1)
      NOP=NOP+2
    else
      write (24, 001) FULLPOS(IndexR(MNO,1),1,1), FULLPOS(IndexR(MNO,1),2,1), FULLPOS(IndexR(MNO,1),3,1)
      p1= (FULLPOS(IndexR(MNO,1),1,1)+Clone(NOP+1,1))/2
      p2= (FULLPOS(IndexR(MNO,1),2,1)+Clone(NOP+1,2))/2
      p3= (FULLPOS(IndexR(MNO,1),3,1)+Clone(NOP+1,3))/2
      write (24, 001) p1, p2, p3
      p1= (FULLPOS(IndexR(MNO,2),1,1)+Clone(NOP,1))/2
      p2= (FULLPOS(IndexR(MNO,2),2,1)+Clone(NOP,2))/2
      p3= (FULLPOS(IndexR(MNO,2),3,1)+Clone(NOP,3))/2
      write (24, 001) p1, p2, p3
      write (24, 001) FULLPOS(IndexR(MNO,2),1,1), FULLPOS(IndexR(MNO,2),2,1), FULLPOS(IndexR(MNO,2),3,1)
      NOP=NOP+2
    endif
  endif

enddo

endif
write (24, 002)
!write (24,*)
!TEXT=OBJ//"""ml"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS1//NomL6(2:LEN_TRIM(NomL6))//ITEM1
!write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
!if (NBONDS .eq. 0) then
!
!  write (24, 001, advance='no') 0.0d0, 0.0d0, 0.0d0
!  write (24, 001, advance='no') 0.0d0, 0.0d0, 0.0d0

!else

!NOP=1
!do MNO=1, NBONDS 

!  OPQ=mod(IndexR(MNO,1),NA)
!  if (OPQ .eq. O) OPQ=NA
!  OPR=mod(IndexR(MNO,2),NA)
!  if (OPR .eq. O) OPR=NA
!  if (DIST_IJ(MNO) .le. Gr_CUT(LOT(OPQ),LOT(OPR))) then
!    if (PBC) then
!      write (24, 001, advance='no') NFULLPOS(IndexR(MNO,1),1,1), NFULLPOS(IndexR(MNO,1),2,1), NFULLPOS(IndexR(MNO,1),3,1)
!      write (24, 001, advance='no') NFULLPOS(IndexR(MNO,2),1,1), NFULLPOS(IndexR(MNO,2),2,1), NFULLPOS(IndexR(MNO,2),3,1)
!      write (24, 001, advance='no') NFULLPOS(IndexR(MNO,2),1,1), NFULLPOS(IndexR(MNO,2),2,1), NFULLPOS(IndexR(MNO,2),3,1)
!      write (24, 001, advance='no') NFULLPOS(IndexR(MNO,1),1,1), NFULLPOS(IndexR(MNO,1),2,1), NFULLPOS(IndexR(MNO,1),3,1)
!    else
!      write (24, 001, advance='no') FULLPOS(IndexR(MNO,1),1,1), FULLPOS(IndexR(MNO,1),2,1), FULLPOS(IndexR(MNO,1),3,1)
!      write (24, 001, advance='no') FULLPOS(IndexR(MNO,2),1,1), FULLPOS(IndexR(MNO,2),2,1), FULLPOS(IndexR(MNO,2),3,1)
!      write (24, 001, advance='no') FULLPOS(IndexR(MNO,2),1,1), FULLPOS(IndexR(MNO,2),2,1), FULLPOS(IndexR(MNO,2),3,1)
!      write (24, 001, advance='no') FULLPOS(IndexR(MNO,1),1,1), FULLPOS(IndexR(MNO,1),2,1), FULLPOS(IndexR(MNO,1),3,1)
!    endif
!  else
 !   if (PBC) then
 !     write (24, 001, advance='no') NFULLPOS(IndexR(MNO,1),1,1), NFULLPOS(IndexR(MNO,1),2,1), NFULLPOS(IndexR(MNO,1),3,1)
!      write (24, 001, advance='no') Clone(NOP,1), Clone(NOP,2), Clone(NOP,3)
!      NOP=NOP+1
!      write (24, 001, advance='no') Clone(NOP,1), Clone(NOP,2), Clone(NOP,3)
 !     write (24, 001, advance='no') NFULLPOS(IndexR(MNO,2),1,1), NFULLPOS(IndexR(MNO,2),2,1), NFULLPOS(IndexR(MNO,2),3,1)
 !     NOP=NOP+1
 !   else
 !     write (24, 001, advance='no') FULLPOS(IndexR(MNO,1),1,1), FULLPOS(IndexR(MNO,1),2,1), FULLPOS(IndexR(MNO,1),3,1)
 !     write (24, 001, advance='no') Clone(NOP,1), Clone(NOP,2), Clone(NOP,3)
 !     NOP=NOP+1
 !     write (24, 001, advance='no') Clone(NOP,1), Clone(NOP,2), Clone(NOP,3)
 !     write (24, 001, advance='no') FULLPOS(IndexR(MNO,2),1,1), FULLPOS(IndexR(MNO,2),2,1), FULLPOS(IndexR(MNO,2),3,1)
 !     NOP=NOP+1
 !   endif
 ! endif

!enddo

!endif
!write (24, *)
!write (24, 006)
write (24, *)
TEXT=OBJ//"""cnl"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS2//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NBONDS .eq. 0) then

  write (24, *) 0, 1

else

MNO=0
do while (MNO .lt. 4*NBONDS)!-2*GtBsize+NC))

  write (24, *) MNO, MNO+1
  MNO=MNO+2

enddo

endif
write (24, 003)
write (24, 004) 
write (24, *)
TEXT=OBJ//"""dl"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS0//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NBONDS .eq. 0) then

  write (24, '(f7.3)') 0.0

else

  do MNO=1, NBONDS
    write (24, *) VALID(IndexR(MNO,1))
    write (24, *) VALID(IndexR(MNO,2))
  enddo

endif
write (24, 005)
write (24, 004)
write (24, *)
TEXT=OBJ//"""nl"//GLABEL(1:LEN_TRIM(GLABEL))//CLASSC//NomL2(2:LEN_TRIM(NomL2))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
write (24, *) NDX
write (24, 005)
write (24, *)
write (24, *) OBJ//"""liaison_field"//GLABEL(1:LEN_TRIM(GLABEL))//""" class field"
write (24, *) "component ""positions"" ""cl"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""connections"" ""cnl"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""data"" ""dl"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")
!006 FORMAt ("attribute ""element type"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE IJCLDEB !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE IJCLDEB

USE PARAMETERS

IMPLICIT NONE

INTEGER :: VA, VB, VC, VD, VE, VF, VG

  NBONDS=0
  VC=0

  do VA=1, NNA-1
    do VD=VA+1, NNA
      if ((VALID(VA).eq.Id1 .and. VALID(VD).eq.Id2) .or. (VALID(VA).eq.Id2 .and. VALID(VD).eq.Id1)) then
        do VB=1, CONTJ(VA,1)
           VE=VOISJ(VB,VA,1)
           if (VE .eq. VD) then
             VC=VC+1
             IndexR(VC,1) = VA
             IndexR(VC,2) = VD
             exit
           endif
         enddo
        endif
    enddo
  enddo

  NBONDS=VC

  call CLASS(FINISH, IndexR)

  allocate (DIST_IJ(NBONDS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "DIST_IJ"
    STOP
  endif
! Nombre de clone par atome = Cloned
! Number of clone by atom = Cloned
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
! Coordinates of the clones
! Coordonnées des clones
  allocate (Clone(2*NBONDS,3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "Clone"
    STOP
  endif

  do VA=1, 2*NBONDS
  Cloned(VA)=0
  ClonedWith(VA)=0
  enddo

  VE=0
  VD=0
  VC=0

  do VA=1, NBONDS

    if (PBC) then
      p1= (NFULLPOS(IndexR(VA,1),1,1)-NFULLPOS(IndexR(VA,2),1,1))**2
      p2= (NFULLPOS(IndexR(VA,1),2,1)-NFULLPOS(IndexR(VA,2),2,1))**2
      p3= (NFULLPOS(IndexR(VA,1),3,1)-NFULLPOS(IndexR(VA,2),3,1))**2
    else
      p1= (FULLPOS(IndexR(VA,1),1,1)-FULLPOS(IndexR(VA,2),1,1))**2
      p2= (FULLPOS(IndexR(VA,1),2,1)-FULLPOS(IndexR(VA,2),2,1))**2
      p3= (FULLPOS(IndexR(VA,1),3,1)-FULLPOS(IndexR(VA,2),3,1))**2
    endif

    DIST_IJ(VA)=sqrt(p1+p2+p3)
    VF=mod(IndexR(VA,1),NA)
    if (VF .eq. O) VF=NA
    VG=mod(IndexR(VA,2),NA)
    if (VG .eq. O) VG=NA
    if (DIST_IJ(VA) .gt. Gr_CUT(LOT(VF),LOT(VG))) then

      VE=VE+1
      VD=VD+1
      Cloned(VD)=IndexR(VA,1)
      ClonedWith(VD)=IndexR(VA,2)
!      write (6,*) IndexR(VA,1), IndexR(VA,2), VA
      if (PBC) then
        call CALCRIJ(IndexR(VA,1), IndexR(VA,2), -2, 1)
      else
        call CALCRIJ(IndexR(VA,1), IndexR(VA,2), 1, 1)
      endif
!      write (6,*) VA
      if (PBC) then
        do VB=1, 3
          Clone(VD,VB)= NFULLPOS(ClonedWith(VD),VB,1) + Rij(VB)
        enddo
      else
        do VB=1, 3
          Clone(VD,VB)= FULLPOS(ClonedWith(VD),VB,1) + Rij(VB)
        enddo
      endif

      VD=VD+1
      Cloned(VD)=IndexR(VA,2)
      ClonedWith(VD)=IndexR(VA,1)
!      write (6,*) IndexR(VA,1), IndexR(VA,2), VA
       if (PBC) then
         call CALCRIJ(IndexR(VA,1), IndexR(VA,2), -2, 1)
       else
         call CALCRIJ(IndexR(VA,1), IndexR(VA,2), 1, 1)
       endif
!      write (6,*) VA

      if (PBC) then
        do VB=1, 3
          Clone(VD,VB)= NFULLPOS(ClonedWith(VD),VB,1) - Rij(VB)
        enddo
      else
        do VB=1, 3
          Clone(VD,VB)= FULLPOS(ClonedWith(VD),VB,1) - Rij(VB)
        enddo
      endif

    endif

  enddo

  NC=VD
  GtBsize=VE

!  if (GtBsize .ne. 0) then

!------------------------------------ CLONES ----------------------------------- !
    call WCLDBES

!  else

!    ClStatIJ(VSTEP,Id1,Id2) = 3

!  endif


001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," IJCLDEB allocation of ",a15) 

END SUBROUTINE


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WCLDBES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WCLDBES

USE PARAMETERS

IMPLICIT NONE

INTEGER :: JKL, KLJ

CHARACTER (LEN=15) :: NomC, NomB
CHARACTER (LEN=8) :: IdCl

if (NC .eq. 0) then
  call CHARINT(NomC, 1)
else
  call CHARINT(NomC,NC)
endif

TEXT=OBJ//"""cc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS3//NomC(2:LEN_TRIM(NomC))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NC .eq. 0) then

  write (24, 001) 0.0d0, 0.0d0, 0.0d0

else

  do JKL=1, NC

! Les coordonnées des clones

    write (24, 001)  Clone(JKL,1), Clone(JKL,2), Clone(JKL,3)

  enddo

endif
write (24, 002)
write (24, *)
TEXT=OBJ//"""dc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS0//NomC(2:LEN_TRIM(NomC))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NC .eq. 0) then

  write (24, '(f5.3)') 0.0d0

else

  do JKL=1, NC

     write (24, *) VALID(Cloned(JKL))

  enddo

endif
write (24, 002)
write (24, *)

TEXT=OBJ//"""Nc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS8//NomC(2:LEN_TRIM(NomC))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NC .eq. 0) then
  write (24, '(A9)') """ """
else
  do JKL=1, NC
    call CHARINT(NomB, Cloned(JKL))
    KLJ=mod(Cloned(JKL),NA)
    if (KLJ .eq. 0) KLJ=NA
    IdCL=TL(LOT(KLJ))(1:(LEN_TRIM(TL(LOT(KLJ)))))//NomB(1:LEN_TRIM(NomB))
    write (24, '(A10)') """"//IdCl(1:LEN_TRIM(IdCl))//"*"""
  enddo
endif
write (24, 002)
write (24, *)
write (24, *) "Object ""Clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""" class field"
write (24, *) "component ""positions"" ""cc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""data"" ""dc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""label"" ""Nc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WRCLDDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WRCLBDS

USE PARAMETERS

IMPLICIT NONE

INTEGER :: FA, FB

CHARACTER (LEN=15) :: NomCl, NomCl2
!CHARACTER (LEN=16), INTENT(IN) :: 

if (NC .eq. 0) then 
  call CHARINT(NomCl, 1)
  call CHARINT(NomCl2, 2)
else
  call CHARINT(NomCl, 2*NC)
  call CHARINT(NomCl2, 4*NC)
endif

TEXT=OBJ//"""clc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS3//NomCl2(2:LEN_TRIM(NomCl2))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
if (NC .eq. 0) then

  write (24, 001) 0.0d0, 0.0d0, 0.0d0
  write (24, 001) 0.0d0, 0.0d0, 0.0d0

else

  do FA=1, NC

    if (PBC) then
      write (24, 001) Clone(FA,1), Clone(FA,2), Clone(FA,3)
      p1= (Clone(FA,1)+NFULLPOS(ClonedWith(FA),1,1))/2
      p2= (Clone(FA,2)+NFULLPOS(ClonedWith(FA),2,1))/2
      p3= (Clone(FA,3)+NFULLPOS(ClonedWith(FA),3,1))/2
      write (24, 001) p1, p2, p3
      write (24, 001) p1, p2, p3
      write (24, 001) NFULLPOS(ClonedWith(FA),1,1), FULLPOS(ClonedWith(FA),2,1), FULLPOS(ClonedWith(FA),3,1)
    else
      write (24, 001) Clone(FA,1), Clone(FA,2), Clone(FA,3)
      p1= (Clone(FA,1)+FULLPOS(ClonedWith(FA),1,1))/2
      p2= (Clone(FA,2)+FULLPOS(ClonedWith(FA),2,1))/2
      p3= (Clone(FA,3)+FULLPOS(ClonedWith(FA),3,1))/2
      write (24, 001) p1, p2, p3
      write (24, 001) p1, p2, p3
      write (24, 001) FULLPOS(ClonedWith(FA),1,1), FULLPOS(ClonedWith(FA),2,1), FULLPOS(ClonedWith(FA),3,1)
    endif

  enddo

endif
write (24, 002)
write (24, *)
TEXT=OBJ//"""cnlc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS2//NomCl(2:LEN_TRIM(NomCl))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
FB=0
if (NC .eq. 0) then 

  write (24, *) 0, 1

else

  do while (FB .lt. 4*NC)

    write (24, *) FB, FB+1
    FB=FB+2

  enddo

endif
write (24, 003)
write (24, 004)
write (24, *)
TEXT=OBJ//"""dlc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASS0//NomCl(2:LEN_TRIM(NomCl))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
FB=0
if (NC .eq. 0) then

  write (24, '(f5.3)') 0.0d0

else

  do FA=1, NC

! Détermine la taille des liaisons pour les atomes
    write (24, *) VALID(Cloned(FA))
    write (24, *) VALID(Clonedwith(FA))

  enddo

endif
write (24, 004)
write (24, 005)
write (24, *)
TEXT=OBJ//"""nlc"//GLABEL(1:LEN_TRIM(GLABEL))//CLASSC//NomCl(2:LEN_TRIM(NomCl))//DATAF
write (24, '(a90)') TEXT(1:LEN_TRIM(TEXT))
write (24, *) NDX
write (24, 005)
write (24, *)
write (24, *) OBJ//"""liaison_clones_field"//GLABEL(1:LEN_TRIM(GLABEL))//""" class field"
write (24, *) "component ""positions"" ""clc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""connections"" ""cnlc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *) "component ""data"" ""dlc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
!write (24, *) "component ""nom"" ""nlc"//GLABEL(1:LEN_TRIM(GLABEL))//""""
write (24, *)


001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")


END SUBROUTINE

