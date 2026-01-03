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

SUBROUTINE DXPATH

!
! Output the trajectory of the NVAL atoms having the highest MSD
!

USE PARAMETERS
USE EXTRA

#ifdef MPI

! If MPI // we need to re-read the full atomic coordinates
! Since the // for the MSD is on the number of atoms 
! It is not possible to re-build the full atomic coordinates
! from the tables split on the nodes

if (t_p .eq. 0) then

  if (allocated(TAB_OF_TYPE)) deallocate(TAB_OF_TYPE)
  if (allocated(FULLPOS)) deallocate(FULLPOS)
  if (allocated(FULLVEL)) deallocate(FULLVEL)
  NA=nelem_p
  allocate(TAB_OF_TYPE(NA))
  if (ERR .ne. 0) then
    write (6, 001) t_p, "TAB_OF_TYPE"
    STOP
  endif
  allocate(FULLPOS(NA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "FULLPOS"
    STOP
  endif
  if (DATA_FORM .eq. 'MSF' .or. DATA_FORM .eq. 'TRJ') then
    allocate(FULLVEL(NA,3,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "FULLVEL"
      STOP
    endif
  endif
  write (6, *) "DATA_FORM= ", DATA_FORM
  if (DATA_FORM .eq. "MSF") then
    NOM_FILE="data/full.ani"
    call TO_READ_MSF
  endif

  if (DATA_FORM .eq. 'ANI' .or. DATA_FORM .eq. 'MSF') then
    call READ_FULL_ANI
  elseif (DATA_FORM .eq. 'TRJ') then
    call READ_FULL_TRJ
  elseif (DATA_FORM .eq. 'VAS') then
    call READ_FULL_VAS
  elseif (DATA_FORM .eq. 'PDB') then
    call READ_FULL_PDB
  endif

else

  goto 003

endif

#endif

allocate(NAT(NSP,NVALT), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NAT"
  STOP
endif
allocate(NVAL(NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NVAL"
  STOP
endif

do i=1, NSP
  NVAL(i)=NVALT
enddo

allocate(CMOY(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "CMOY"
  STOP
endif
allocate(NVAC(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NVAC"
  STOP
endif

do i=1, NSP
  k=0
  do j=1, NA
    if (LOT(j) .eq. i) then
      k=k+1
      CMOY(k)=D2ij(NS,i,j)
      NVAC(k)=j
    endif
  enddo
  if (k .lt. NVAL(i)) NVAL(i)=k
  call TRI2DB(CMOY, NVAC, NVAL(i))
  do j=1, NVAL(i)
    NAT(i,j)=NVAC(j)
  enddo
enddo

deallocate(CMOY)
deallocate(NVAC)

call SYSTEM('mkdir -p dx')
PATHFILE="dx/"//SYSTLABEL(1:LEN_TRIM(SYSTLABEL))//"-path.dx"
open(unit=11, file=PATHFILE, form='formatted', action="write", status='unknown')

if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

call WBOX
call WSP
minspec=MASS(1)
maxspec=MASS(1)
do i=1, NSP
  minspec=min(minspec, MASS(i))
  maxspec=max(maxspec, MASS(i))
enddo
call WMM

do m=1, NSP
  call CHARINT(Nom2,m)
  call WPATOMS(1)
  call WPATOMS(NS)
  call WPATH
enddo

Nom2="tot"
call WPATOMS2(1)
call WPATOMS2(NS)
call WPATH2

call WPGROUPS

close(25)

deallocate(NAT)
deallocate(NVAL)

003 continue

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," DXPATH allocation of ",a15)

CONTAINS

SUBROUTINE WPATOMS(STATE)

INTEGER, INTENT(IN) :: STATE

call CHARINT(Nom, STATE)

!---------------Ecriture coordonnées des atomes --------------------------- !

n=0
!do m=1, NSP
  n=n+NVAL(m)
!enddo
call CHARINT(Nom3, n)
TEXT=''
TEXT=OBJ//"""ca"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS3//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
!do m=1, NSP
do i=1, NVAL(m)
write (11, '(f15.10,f15.10,f15.10)') FULLPOS(NAT(m,i),1,STATE), FULLPOS(NAT(m,i),2,STATE), FULLPOS(NAT(m,i),3,STATE)
enddo
!enddo
write (11, 002)
write (11,*)
TEXT=''
TEXT=OBJ//"""da"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS0//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
!do m=1, NSP
do i=1, NVAL(m)
  write (11,*) MASS(m)
enddo
!enddo
write (11, 002)
write (11, *)
TEXT=''
TEXT=OBJ//"""Na"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS7//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
!do m=1, NSP
do i=1, NVAL(m)
  call CHARINT(Nom3, NAT(m,i))
  if (STATE .eq. 1) then
    write (11, '(A10)') """"//TL(m)//Nom3(2:LEN_TRIM(Nom3))//""""
  else
    write (11, '(A11)') """"//TL(m)//Nom3(2:LEN_TRIM(Nom3))//"*"""
  endif
enddo
!enddo
write (11, 002)
write (11, *)

write (11, *) OBJ//"""Atoms_field"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""" class field"
write (11, *) " component ""positions"" ""ca"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *) " component ""data"" ""da"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *) " component ""label"" ""Na"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *)

!001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

SUBROUTINE WPATOMS2(STATE)

INTEGER, INTENT(IN) :: STATE

call CHARINT(Nom, STATE)

!---------------Ecriture coordonnées des atomes --------------------------- !

n=0
do m=1, NSP
  n=n+NVAL(m)
enddo
call CHARINT(Nom3, n)
TEXT=''
TEXT=OBJ//"""ct"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS3//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do m=1, NSP
do i=1, NVAL(m)
write (11, '(f15.10,f15.10,f15.10)') FULLPOS(NAT(m,i),1,STATE), FULLPOS(NAT(m,i),2,STATE), FULLPOS(NAT(m,i),3,STATE)
enddo
enddo
write (11, 002)
write (11,*)
TEXT=''
TEXT=OBJ//"""dt"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS0//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do m=1, NSP
do i=1, NVAL(m)
  write (11,*) MASS(m)
enddo
enddo
write (11, 002)
write (11, *)
TEXT=''
TEXT=OBJ//"""Nt"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//CLASS7//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do m=1, NSP
do i=1, NVAL(m)
  call CHARINT(Nom3, NAT(m,i))
  if (STATE .eq. 1) then
    write (11, *) """"//TL(m)//Nom3(2:LEN_TRIM(Nom3))//""""
  else
    write (11, *) """"//TL(m)//Nom3(2:LEN_TRIM(Nom3))//"*"""
  endif
enddo
enddo
write (11, 002)
write (11, *)

write (11, *) OBJ//"""Atot_field"//Nom(2:LEN_TRIM(Nom))//""" class field"
write (11, *) " component ""positions"" ""ct"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *) " component ""data"" ""dt"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *) " component ""label"" ""Nt"//Nom2(2:LEN_TRIM(Nom2))//Nom(2:LEN_TRIM(Nom))//""""
write (11, *)

!001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WPATH !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WPATH

n=0
!do m=1, NSP
n=n+(NSTP-1)*NVAL(m)*4
!enddo
call CHARINT(Nom, n)
call CHARINT(Nom3, n/2)
TEXT=''
TEXT=OBJ//"""cl"//Nom2(2:LEN_TRIM(Nom2))//CLASS3//Nom(2:LEN_TRIM(Nom))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
!do m=1, NSP
do l=1, NVAL(m)
  do i=1, NSTP-1
    if (i .eq. 1) then
      o=i
      j=i+DELTA_S
    elseif (i.eq.NSTP-1 .and. DELTA_S.ne.1) then
      o=i*DELTA_S
      j=NS
    else 
      o=i*DELTA_S
      j=(i+1)*DELTA_S
    endif
    write (11, 001) FULLPOS(NAT(m,l),1,o), FULLPOS(NAT(m,l),2,o), FULLPOS(NAT(m,l),3,o)
    p1= (FULLPOS(NAT(m,l),1,o)+FULLPOS(NAT(m,l),1,j))/2.0d0
    p2= (FULLPOS(NAT(m,l),2,o)+FULLPOS(NAT(m,l),2,j))/2.0d0
    p3= (FULLPOS(NAT(m,l),3,o)+FULLPOS(NAT(m,l),3,j))/2.0d0
    write (11, 001) p1, p2, p3
    write (11, 001) p1, p2, p3
    write (11, 001) FULLPOS(NAT(m,l),1,j), FULLPOS(NAT(m,l),2,j), FULLPOS(NAT(m,l),3,j)
  enddo
enddo
!enddo
write (11, 002)
write (11, *)
TEXT=''
TEXT=OBJ//"""cnl"//Nom2(2:LEN_TRIM(Nom2))//CLASS2//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
i=0
do while (i .lt. n)

  write (11, *) i, i+1
  i=i+2

enddo
write (11, 003)
write (11, 004) 
write (11, *)
TEXT=''
TEXT=OBJ//"""dl"//Nom2(2:LEN_TRIM(Nom2))//CLASS0//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
!do m=1, NSP
  do j=1, (NSTP-1)*NVAL(m)*2
    write (11, *) MASS(m)
  enddo
!enddo
write (11, 005)
write (11, 004)
write (11, *)

write (11, *) "Object ""path_field"//Nom2(2:LEN_TRIM(Nom2))//""" class field"
write (11, *) " component ""positions"" ""cl"//Nom2(2:LEN_TRIM(Nom2))//""""
write (11, *) " component ""connections"" ""cnl"//Nom2(2:LEN_TRIM(Nom2))//""""
write (11, *) " component ""data"" ""dl"//Nom2(2:LEN_TRIM(Nom2))//""""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE WPATH2 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WPATH2

n=0
do m=1, NSP
n=n+(NSTP-1)*NVAL(m)*4
enddo
call CHARINT(Nom, n)
call CHARINT(Nom3, n/2)
TEXT=''
TEXT=OBJ//"""clt"//CLASS3//Nom(2:LEN_TRIM(Nom))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do m=1, NSP
do l=1, NVAL(m)
  do i=1, NSTP-1
    if (i .eq. 1) then
      o=i
      j=i+DELTA_S
    elseif (i.eq.NSTP-1 .and. DELTA_S.ne.1) then
      o=i*DELTA_S
      j=NS
    else 
      o=i*DELTA_S
      j=(i+1)*DELTA_S
    endif
    write (11, 001) FULLPOS(NAT(m,l),1,o), FULLPOS(NAT(m,l),2,o), FULLPOS(NAT(m,l),3,o)
    p1= (FULLPOS(NAT(m,l),1,o)+FULLPOS(NAT(m,l),1,j))/2.0d0
    p2= (FULLPOS(NAT(m,l),2,o)+FULLPOS(NAT(m,l),2,j))/2.0d0
    p3= (FULLPOS(NAT(m,l),3,o)+FULLPOS(NAT(m,l),3,j))/2.0d0
    write (11, 001) p1, p2, p3
    write (11, 001) p1, p2, p3
    write (11, 001) FULLPOS(NAT(m,l),1,j), FULLPOS(NAT(m,l),2,j), FULLPOS(NAT(m,l),3,j)
  enddo
enddo
enddo
write (11, 002)
write (11, *)
TEXT=''
TEXT=OBJ//"""cnlt"//CLASS2//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
i=0
do while (i .lt. n)

  write (11, *) i, i+1
  i=i+2

enddo
write (11, 003)
write (11, 004) 
write (11, *)
TEXT=''
TEXT=OBJ//"""dlt"//CLASS0//Nom3(2:LEN_TRIM(Nom3))//DATAF
write (11, *) TEXT(1:LEN_TRIM(TEXT))
do m=1, NSP
  do j=1, (NSTP-1)*NVAL(m)*2
    write (11, *) MASS(m)
  enddo
enddo
write (11, 005)
write (11, 004)
write (11, *)

write (11, *) "Object ""ptot_field"" class field"
write (11, *) " component ""positions"" ""clt"""
write (11, *) " component ""connections"" ""cnlt"""
write (11, *) " component ""data"" ""dlt"""
write (11, *)

001 FORMAT (f15.10,3x,f15.10,3x,f15.10)
002 FORMAT ("attribute ""dep"" string ""positions""")
003 FORMAT ("attribute ""ref"" string ""positions""")
004 FORMAT ("attribute ""element type"" string ""lines""")
005 FORMAT ("attribute ""dep"" string ""connections""")

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE  WPGROUPS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE WPGROUPS

USE PARAMETERS

call CHARINT(Nom, 1)
call CHARINT(Nom2, NS)

write (11, 001)
write (11, 002)
write (11, 006)
write (11, 007)
k=3
do i=1, NSP
  call CHARINT(Nom3, i)
!  write (11, *) "Object """//Nom3(2:LEN_TRIM(Nom3))//""" class group"
  call CHARINT(Nom4, k)
  write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""Atoms_field"//Nom3(2:LEN_TRIM(Nom3))//Nom(2:LEN_TRIM(Nom))//"""" 
  call CHARINT(Nom4, k+1)
  write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""Atoms_field"//Nom3(2:LEN_TRIM(Nom3))//Nom2(2:LEN_TRIM(Nom2))//""""
  call CHARINT(Nom4, k+2)
  write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""path_field"//Nom3(2:LEN_TRIM(Nom3))//""""
  k=k+3
enddo

call CHARINT(Nom4, k)
write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""Atot_field"//Nom(2:LEN_TRIM(Nom))//"""" 
call CHARINT(Nom4, k+1)
write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""Atot_field"//Nom2(2:LEN_TRIM(Nom2))//""""
call CHARINT(Nom4, k+2)
write (11, *) "member "//Nom4(2:LEN_TRIM(Nom4))//" value ""ptot_field"""




001 FORMAT ("Object ""Tout"" class group")
002 FORMAT (" member 0 value ""liaison_box_field""")
006 FORMAT (" member 1 value ""species_field""")
007 FORMAT (" member 2 value ""minmax_field""")

END SUBROUTINE

END SUBROUTINE DXPATH

