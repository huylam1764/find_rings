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

SUBROUTINE DXHEDRA

!
! Output tetrahedra in OpenDx format
!

USE PARAMETERS
USE EXTRA

call SYSTEM('mkdir -p dx/tetra')
if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

call WTETRAHEDRA
 
FILE0=''
FILE0='dx/'//SYSTLABEL(1:LEN_TRIM(SYSTLABEL))//'-tetra.dx'
open (unit=15, file=FILE0, form='formatted', action="write", status='unknown')

minspec=1.0
maxspec=1.0
call WMM2

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif
  call CHARINT(Nstep, p)
  if (NTETRA(p) .eq. 0) then
    u=1
  else
    u=NTETRA(p)
  endif
  call CHARINT(Nom1, 2*u)
  call CHARINT(Nom2, 4*u)
  TEXT=OBJ//"""Ptetra"//Nstep(2:LEN_TRIM(Nstep))//CLASS3//Nom2(2:LEN_TRIM(Nom2))
  TEXT=TEXT(1:LEN_TRIM(TEXT))//" data file tetra/ptetra-dx"//Nstep(2:LEN_TRIM(Nstep))
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, 002)
  write (15,*)
  TEXT=OBJ//"""Vtetra"//Nstep(2:LEN_TRIM(Nstep))//CLASS0//Nom2(2:LEN_TRIM(Nom2))
  TEXT=TEXT(1:LEN_TRIM(TEXT))//" data file tetra/vtetra-dx"//Nstep(2:LEN_TRIM(Nstep))
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, 002)
  write (15,*)
  TEXT=OBJ//"""Ctetra"//Nstep(2:LEN_TRIM(Nstep))//CLASST//Nom2(2:LEN_TRIM(Nom2))
  TEXT=TEXT(1:LEN_TRIM(TEXT))//" data file tetra/ctetra-dx"//Nstep(2:LEN_TRIM(Nstep))
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
!   write (15, 004)
  write (15, 005)
  write (15,*)
  TEXT="Object ""Vtetrad"//Nstep(2:LEN_TRIM(Nstep))//""" class field"
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, *) "component ""positions"" ""Ptetra"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *) "component ""data"" ""Vtetra"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *) "component ""connections"" ""Ctetra"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *)

enddo

write (15, 001)
l=0
write (15, 006) 0

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif
  call CHARINT(Nstep, p)

  l=l+1
  write (15, *) "member ",l," value ""Vtetrad"//Nstep(2:LEN_TRIM(Nstep))//""""
enddo

close (15)

deallocate(NTETRA)

001 FORMAT ("Object ""tout"" class group")
002 FORMAT ("attribute ""dep"" string ""positions""")
005 FORMAT ("attribute ""element type"" string ""triangles""")
006 FORMAT (" member ",I12,"  value ""minmax_vfield""")

END SUBROUTINE

SUBROUTINE WTETRAHEDRA

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif

  call CHARINT(Nom3, p)
  open (unit=11, file="dx/tetra/ptetra-dx"//Nom3(2:LEN_TRIM(Nom3)), form='formatted', action="write", status='unknown')
  open (unit=12, file="dx/tetra/vtetra-dx"//Nom3(2:LEN_TRIM(Nom3)), form='formatted', action="write", status='unknown')
  open (unit=13, file="dx/tetra/ctetra-dx"//Nom3(2:LEN_TRIM(Nom3)), form='formatted', action="write", status='unknown')
!  call CHARINT(Nom1, 3*NTETRA(p))
!  call CHARINT(Nom2, 6*NTETRA(p))

!  call CHARINT(Nstep, p)
!  TEXT=OBJ//"""Ptetra"//Nstep(2:LEN_TRIM(Nstep))//CLASS3//Nom1(2:LEN_TRIM(Nom1))//DATAF
!  write (11, *) TEXT(1:LEN_TRIM(TEXT))
  if (NTETRA(p) .ne. 0) then
    do i=1, NTETRA(p)
      write (11, 006) FULLPOS(TETRA(1+(i-1)*4,p),1,p), FULLPOS(TETRA(1+(i-1)*4,p),2,p), FULLPOS(TETRA(1+(i-1)*4,p),3,p)
      write (11, 006) FULLPOS(TETRA(2+(i-1)*4,p),1,p), FULLPOS(TETRA(2+(i-1)*4,p),2,p), FULLPOS(TETRA(2+(i-1)*4,p),3,p)
      write (11, 006) FULLPOS(TETRA(3+(i-1)*4,p),1,p), FULLPOS(TETRA(3+(i-1)*4,p),2,p), FULLPOS(TETRA(3+(i-1)*4,p),3,p)
      write (11, 006) FULLPOS(TETRA(4+(i-1)*4,p),1,p), FULLPOS(TETRA(4+(i-1)*4,p),2,p), FULLPOS(TETRA(4+(i-1)*4,p),3,p)
    enddo
  else
     write (11, 006) 0.0, 0.0, 0.0
     write (11, 006) 0.0, 0.0, 0.0
     write (11, 006) 0.0, 0.0, 0.0
     write (11, 006) 0.0, 0.0, 0.0
  endif
!  TEXT=OBJ//"""VTetra"//Nstep(2:LEN_TRIM(Nstep))//CLASS0//Nom1(2:LEN_TRIM(Nom1))//DATAF
!  write (12, *) TEXT(1:LEN_TRIM(TEXT))
  if (NTETRA(p) .ne. 0) then
    do i=1, NTETRA(p)
      do j=1, 4
        write (12, '(f15.10)') 1.0
      enddo
    enddo
  else
    do j=1, 4
      write (12, '(f15.10)') 0.0
    enddo
  endif
!  write (11, 001)
!  write (11,*)
!  TEXT=OBJ//"""Ctetra"//Nstep(2:LEN_TRIM(Nstep))//CLASS2//Nom2(2:LEN_TRIM(Nom2))//DATAF
!  write (11,*) TEXT
  if (NTETRA(p) .ne. 0) then
    do i=1, NTETRA(p)
      do j=0, 2
        write (13, '(i5,1x)', advance='no') j+(i-1)*4
      enddo
      write (13, *)
      write (13, '(i5,1x)', advance='no') 0+(i-1)*4
      write (13, '(i5,1x)', advance='no') 1+(i-1)*4
      write (13, '(i5,1x)', advance='no') 3+(i-1)*4
      write (13, *)
      write (13, '(i5,1x)', advance='no') 0+(i-1)*4
      write (13, '(i5,1x)', advance='no') 2+(i-1)*4
      write (13, '(i5,1x)', advance='no') 3+(i-1)*4
      write (13, *)
      write (13, '(i5,1x)', advance='no') 1+(i-1)*4
      write (13, '(i5,1x)', advance='no') 2+(i-1)*4
      write (13, '(i5,1x)', advance='no') 3+(i-1)*4
      write (13, *)
    enddo
  else
    do j=0, 2
      write (13, '(i5,1x)', advance='no') j
    enddo
    write (13, *)
    write (13, '(i5,1x)', advance='no') 0
    write (13, '(i5,1x)', advance='no') 1
    write (13, '(i5,1x)', advance='no') 3
    write (13, *)
    write (13, '(i5,1x)', advance='no') 0
    write (13, '(i5,1x)', advance='no') 2
    write (13, '(i5,1x)', advance='no') 3
    write (13, *)
    write (13, '(i5,1x)', advance='no') 1
    write (13, '(i5,1x)', advance='no') 2
    write (13, '(i5,1x)', advance='no') 3
    write (13, *)
  endif
!  write (11, 005)
!  write (11,*)
!  TEXT="Object ""Vtetrad"//Nstep(2:LEN_TRIM(Nstep))//""" class field"
!  write (11, *) TEXT(1:LEN_TRIM(TEXT))
!  write (11, *) "component ""positions"" ""Ptetra"//Nstep(2:LEN_TRIM(Nstep))//""""
!  write (11, *) "component ""data"" ""Vtetra"//Nstep(2:LEN_TRIM(Nstep))//""""
!  write (11, *) "component ""connections"" ""Ctetra"//Nstep(2:LEN_TRIM(Nstep))//""""
!  write (11, *)

  close (11)
  close (12)
  close (13)

enddo

deallocate(TETRA)

006 FORMAT (f15.10,3x,f15.10,3x,f15.10)

END SUBROUTINE

SUBROUTINE FINDTETRA(DMP)

USE PARAMETERS

INTEGER, INTENT(IN) :: DMP

LOGICAL :: RUNTD=.true.

! called by 'escf.F90'
! j = in NA
! o = in NSP

do m=1, 4
  RUNTD=.true.
  p1= (FULLPOS(j,1,DMP)-FULLPOS(VOISK(j,o,m),1,DMP))**2
  p2= (FULLPOS(j,2,DMP)-FULLPOS(VOISK(j,o,m),2,DMP))**2
  p3= (FULLPOS(j,3,DMP)-FULLPOS(VOISK(j,o,m),3,DMP))**2
  Dil=sqrt(p1+p2+p3)
  call CALCRIJ(j, VOISK(j,o,m), DMP, DMP)
  if (Dij .ne. Dil) then
    RUNTD=.false.
    exit
  endif
enddo

if (RUNTD) then
  NTETRA(DMP)=NTETRA(DMP)+1
  u=0
  do m=1, 4
    TETRA(1+u+(NTETRA(DMP)-1)*4,DMP)=VOISK(j,o,m)
    u=u+1
  enddo
endif

END SUBROUTINE

SUBROUTINE DXVOIDS

!
! Output voids in OpenDX format
!

USE PARAMETERS
USE EXTRA

if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

call SYSTEM('mkdir -p dx/voids')

call PUTVINBOX
open (unit=12, file="dx/voids/vpos-dx", action="write", status='unknown')
do i=1, NDV**3
  write (12, '(3(f15.10,2x))') PIDVAC(i,1), PIDVAC(i,2), PIDVAC(i,3)
enddo
deallocate(PIDVAC)

FILE0=''
FILE0='dx/'//SYSTLABEL(1:LEN_TRIM(SYSTLABEL))//'-voids.dx'
open (unit=15, file=FILE0, form='formatted', action="write", status='unknown')

minspec=Dcut/2.0+RMOY+0.5-Dcut
maxspec=MAXVAC-RMOY
call WMM2

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif

  call CHARINT(Nstep, p)

  open (unit=13, file="dx/voids/vvac-dx"//Nstep(2:LEN_TRIM(Nstep)), action="write", status='unknown')
  do r=1, NDV**3
    write (13, '(f15.10)') VVAC(PIDVA(r),p)-RMOY
  enddo
  close(13)

  call CHARINT(Nom2, NDV)
  call CHARINT(Nom1, NDV**3)

  TEXT=OBJ//"""Pvac"//Nstep(2:LEN_TRIM(Nstep))//CLASS3//Nom1(2:LEN_TRIM(Nom1))
  TEXT=TEXT(1:LEN_TRIM(TEXT))//" data file voids/vpos-dx"
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, 002)
  write (15, *)
  TEXT=OBJ//"""Vac"//Nstep(2:LEN_TRIM(Nstep))//CLASS0//Nom1(2:LEN_TRIM(Nom1))
  TEXT=TEXT(1:LEN_TRIM(TEXT))//" data file voids/vvac-dx"//Nstep(2:LEN_TRIM(Nstep))
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, 002)
  write (15, *)
  DISTGR = Nom2(2:LEN_TRIM(Nom2))//" "//Nom2(2:LEN_TRIM(Nom2))//" "//Nom2(2:LEN_TRIM(Nom2))
  TEXT=OBJ//"""Cvac"//Nstep(2:LEN_TRIM(Nstep))//""" class gridconnections "//DISTGR(1:LEN_TRIM(DISTGR))
  write (15, *) TEXT
  write (15, *)
  TEXT="Object ""Vacuum"//Nstep(2:LEN_TRIM(Nstep))//""" class field"
  write (15, *) TEXT(1:LEN_TRIM(TEXT))
  write (15, *) "component ""positions"" ""Pvac"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *) "component ""data"" ""Vac"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *) "component ""connections"" ""Cvac"//Nstep(2:LEN_TRIM(Nstep))//""""
  write (15, *)

enddo

write (15, 001)
l=0
write (15, 005) l

do o=1, NSTP

  if (o .eq. 1) then
    p=1
  elseif (o.eq.NSTP) then
    p=NS
  else
    p=o*DELTA_S
  endif
  call CHARINT(Nstep, p)

  l=l+1
  write (15, *) "member ",l," value ""Vacuum"//Nstep(2:LEN_TRIM(Nstep))//""""

enddo

close (15)

deallocate(VVAC)
deallocate(PIDVA)

001 FORMAT ("Object ""tout"" class group")
002 FORMAT ("attribute ""dep"" string ""positions""")
005 FORMAT (" member ",I12,"  value ""minmax_vfield""")

END SUBROUTINE

SUBROUTINE PUTVINBOX

USE PARAMETERS

!
! Put back the voids grid in a cell centered in (0,0,0) 
! as the one of the atoms
!

INTEGER :: PIA, PIB, PIC, PID, PIE, PIF, PIG, PIH
!INTEGER :: NX, NY, NZ
!LOGICAL :: CHANGE
DOUBLE PRECISION, DIMENSION (3) :: CREF

allocate(PIDVAC(NDV**3,3), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "PIDVAC"
  STOP
endif
allocate(PIDVA(NDV**3), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "PIDVA"
  STOP
endif

CREF(1)=lvect(1,1)+lvect(2,1)+lvect(3,1)
CREF(2)=lvect(1,2)+lvect(2,2)+lvect(3,2)
CREF(3)=lvect(1,3)+lvect(2,3)+lvect(3,3)

PIC=0
do PIF=1, NDV
do PIG=1, NDV
do PIH=1, NDV
  PIC=PIC+1
  PIDVAC(PIC,1)= ((PIF-0.5)*lvect(1,1)+(PIG-0.5)*lvect(2,1)+(PIH-0.5)*lvect(3,1))/NDV
  PIDVAC(PIC,2)= ((PIF-0.5)*lvect(1,2)+(PIG-0.5)*lvect(2,2)+(PIH-0.5)*lvect(3,2))/NDV
  PIDVAC(PIC,3)= ((PIF-0.5)*lvect(1,3)+(PIG-0.5)*lvect(2,3)+(PIH-0.5)*lvect(3,3))/NDV
  PIDVA(PIC)=PIC
  if (PBC) then
    if (GLASS) then
      do PIA=1, 3
        PIDVAC(PIC,PIA)=PIDVAC(PIC,PIA)-ANint(PIDVAC(PIC,PIA)/(modv(PIA)))*(modv(PIA))
      enddo
    else
!      002 continue
!      CHANGE=.false.
!      NX=ANint(PIDVAC(PIC,1)/CREF(1))*CREF(1)
!      NY=ANint(PIDVAC(PIC,2)/CREF(2))*CREF(2)
!      NZ=ANint(PIDVAC(PIC,3)/CREF(3))*CREF(3)
!      if (NX.ne.0 .or. ) then
!        CHANGE=.true.
!        do PIE=1, 3
!          PIDVAC(PIC,PIE)=PIDVAC(PIC,PIE) - lvect(1,PIE)*(NX/abs(NX))
!        enddo
!      endif
!      if (CHANGE) goto 002
!      if (NY .ne. 0) then
!        CHANGE=.true.
!        do PIE=1, 3
!          PIDVAC(PIC,PIE)=PIDVAC(PIC,PIE) - lvect(2,PIE)*(NY/abs(NY))
!        enddo
!      endif
!      if (CHANGE) goto 002
!      if (NZ .ne. 0) then
!        CHANGE=.true.
!        do PIE=1, 3
!          PIDVAC(PIC,PIE)=PIDVAC(PIC,PIE) - lvect(3,PIE)*(NZ/abs(NZ))
!        enddo
!      endif
!      if (CHANGE) goto 002
    endif
  endif
enddo
enddo
enddo

if (PBC) then

  do PIA=2, NDV**3
    x=PIDVAC(PIA,1)
    y=PIDVAC(PIA,2)
    z=PIDVAC(PIA,3)
    PIC=PIDVA(PIA)
    do PIB=PIA-1, 1, -1
      if (PIDVAC(PIB,1) .le. x) exit
      PIDVAC(PIB+1,1)=PIDVAC(PIB,1)
      PIDVAC(PIB+1,2)=PIDVAC(PIB,2)
      PIDVAC(PIB+1,3)=PIDVAC(PIB,3)
      PIDVA(PIB+1)=PIDVA(PIB)
    enddo
    PIDVAC(PIB+1,1)=x
    PIDVAC(PIB+1,2)=y
    PIDVAC(PIB+1,3)=z
    PIDVA(PIB+1)=PIC
  enddo

  do PID=1, NDV
    PIE=(PID-1)*NDV**2
    do PIA=PIE+2, PIE+NDV**2
      y=PIDVAC(PIA,2)
      z=PIDVAC(PIA,3)
      PIC=PIDVA(PIA)
      do PIB=PIA-1, 1+PIE, -1
        if (PIDVAC(PIB,2) .le. y) exit
        PIDVAC(PIB+1,2)=PIDVAC(PIB,2)
        PIDVAC(PIB+1,3)=PIDVAC(PIB,3)
        PIDVA(PIB+1)=PIDVA(PIB)
      enddo
      PIDVAC(PIB+1,2)=y
      PIDVAC(PIB+1,3)=z
      PIDVA(PIB+1)=PIC
    enddo
  enddo

  do PID=1, NDV**2
    PIE=NDV*(PID-1)
    do PIA=2+PIE, NDV+PIE
      z=PIDVAC(PIA,3)
      PIC=PIDVA(PIA)
      do PIB=PIA-1, 1+PIE, -1
        if (PIDVAC(PIB,3) .le. z) exit
        PIDVAC(PIB+1,3)=PIDVAC(PIB,3)
        PIDVA(PIB+1)=PIDVA(PIB)
      enddo
      PIDVAC(PIB+1,3)=z
      PIDVA(PIB+1)=PIC
    enddo
  enddo
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," PUTVINBOX allocation of ",a15)

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! SUBROUTINE  WMM2  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE WMM2

USE PARAMETERS

IMPLICIT NONE

write (15, 001)
write (15, 002) minspec, maxspec
write (15, *)
write (15, 003)
write (15, 004)
write (15, *)


001 FORMAT ("Object ""vminmax"" class array type float rank 1 shape 2 items 1 data follows")
002 FORMAT (f15.10,5x,f15.10) 
003 FORMAT ("Object ""minmax_vfield"" class field")
004 FORMAT ("component ""data"" ""vminmax""")

END SUBROUTINE

SUBROUTINE DRAWDX(INTV, DLT, DM, DX, DY, DZ, NDATA)

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: INTV
DOUBLE PRECISION, INTENT(IN) :: DLT, DM

CHARACTER (LEN=15), INTENT(IN) :: DX, DY, DZ, NDATA
CHARACTER (LEN=5), DIMENSION(3) :: DATA_FILE=(/"x.dat","y.dat","z.dat"/)
CHARACTER (LEN=4), DIMENSION(3) :: NOMDX=(/"xdat","ydat","zdat"/)
CHARACTER (LEN=5), DIMENSION(3) :: Pos=(/"Pos_x","Pos_y","Pos_z"/)
CHARACTER (LEN=4), DIMENSION(3) :: Dat=(/"Dat1","Dat2","Dat3"/)
CHARACTER (LEN=48) :: CHAINE

if (DELTA_S .eq. 0) DELTA_S=1
NSTP=NS/DELTA_S

call SYSTEM('mkdir -p dx/evol/'//DZ(1:LEN_TRIM(DZ)))
TEXT=''
TEXT='dx/evol/'//DZ(1:LEN_TRIM(DZ))//'/'//DZ(1:LEN_TRIM(DZ))//'.dx'

open (unit=21, file='dx/evol/'//DZ(1:LEN_TRIM(DZ))//'/'//DATA_FILE(1), action="write", status='unknown')
open (unit=22, file='dx/evol/'//DZ(1:LEN_TRIM(DZ))//'/'//DATA_FILE(2), action="write", status='unknown')
open (unit=23, file='dx/evol/'//DZ(1:LEN_TRIM(DZ))//'/'//DATA_FILE(3), action="write", status='unknown')
open (unit=24, file='dx/evol/'//DZ(1:LEN_TRIM(DZ))//'/g.dat', action="write", status='unknown')

do r=1, INTV
  do o=1, NSTP
    if (o .eq. 1) then
      p=1
    elseif (o.eq.NSTP) then
      p=NS
    else
      p=o*DELTA_S
    endif
    write (21, '(f20.10)') (r-0.5)*DLT+DM
    write (22, '(f20.10)') p*NSBG*DELTA_T/1000
    write (23, '(f20.10)') DXTAB(p, r)
    write (24, '(f20.10,1x,f20.10,1x,f20.10)') DM+(r-0.5)*DLT, p*NSBG*DELTA_T/1000, DXTAB(p, r)
  enddo
enddo

close (21)
close (22)
close (23)
close (24)

open(unit=27, file=TEXT(1:LEN_TRIM(TEXT)), action="write", status='unknown')

write (27, '("Object ""Points"" class gridconnections counts ",I9,1x,I9,1x,I9)') INTV, NSTP
write (27, 012)
write (27, 013)
write (27, 014)
write (27, 015)
write (27, *)

CHAINE=""" class array type float rank 1 shape 3 items "

do o=1, 3

  write (27, 001) Pos(o), CHAINE, NSTP*INTV
  write (27, 009) Pos(o)
  write (27, 011)
  write (27, *)
  write (27, 002) Dat(o), NSTP*INTV, DATA_FILE(o)
  write (27, 010) Dat(o)
  write (27, 011)
  write (27, *)
  write (27, 003) NOMDX(o)
  write (27, 004) Pos(o)
  write (27, 005) Dat(o)
  write (27, 006)
  write (27, 010) NOMDX(o)
  write (27, *)
  write (27, *)

enddo

write (27, 007)
write (27, 008) DX(1:LEN_TRIM(DX)), NOMDX(1)
write (27, 008) DY(1:LEN_TRIM(DY)), NOMDX(2)
write (27, 008) NDATA(1:LEN_TRIM(NDATA)), NOMDX(3)
write (27, 016)
close (27)

001 FORMAT ("Object """,A5,A48,I9," data file g.dat")
002 FORMAT ("Object """,A4,""" class array type float rank 1 shape 1 items ",I9," data file ", A5)
003 FORMAT ("Object """,A4,""" class field")
004 FORMAT (" component ""positions"" value """,A5,"""")
005 FORMAT (" component ""data"" value """,A4,"""")
006 FORMAT (" component ""connections"" value ""Points""")
007 FORMAT ("Object ""Donnees"" class group")
008 FORMAT (" member """,A15,""" value """,A4,"""")
009 FORMAT ("attribute ""name"" string """,A5,"""")
010 FORMAT ("attribute ""name"" string """,A4,"""")
011 FORMAT ("attribute ""dep"" string ""positions""")
012 FORMAT ("attribute ""element type"" string ""quads""")
013 FORMAT ("attribute ""name"" string ""Points""")
014 FORMAT ("attribute ""dep"" string ""connections""")
015 FORMAT ("attribute ""ref"" string ""positions""")
016 FORMAT ("attribute ""name"" string ""Donnees""")

END SUBROUTINE
