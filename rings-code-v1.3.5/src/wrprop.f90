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

!
! Ring properties output routine
!

SUBROUTINE WRITE_RINGS_COMPO(TYPN, TYPEP)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TYPEP

CHARACTER (LEN=3), INTENT(IN) :: TYPN
CHARACTER (LEN=6) :: DIRP

call CHARINT(Nom, TYPEP)
DIRP='prop-'//Nom(2:LEN_TRIM(Nom))
NomSys=''
NomSys='mkdir -p rstat/'//DIRP
call SYSTEM(NomSyS)

allocate(NVAC(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "NVAC"
  STOP
endif
NVAC(:)=0

do j=3, TAILLD
  do i=0, TAILLD
    NVAC(j)=NVAC(j)+RINGNSP(j,i,1)
  enddo
  if (NVAC(j) .eq. 0) NVAC(j)=1
enddo

write (6, 625) TYPN
do k=1, NSP

  NomSys=''
  NomSys='rstat/'//DIRP//'/compo-'//TL(k)(1:LEN_TRIM(TL(k)))//'-'//TYPN//RIF(TYPEP)
  open (unit=16, file=NomSys, action="write", status='unknown')

  write (16, '("N(",A2,") / n")', advance="no") TL(k)
  do i=3, TAILLD
    write (16, '(8x,i3)', advance="no") i
  enddo
  write (16, *)
  do i=0, TAILLD
    write (16, '("N= ",i3,4x)', advance="no") i
    do j=3, TAILLD
      write (16, '(4x,f7.4)', advance="no") RINGNSP(j,i,k)/NVAC(j)
    enddo 
    write (16, *)
  enddo
  close (16)

enddo

write (6, 626)

deallocate(RINGNSP)
deallocate(NVAC)

625 FORMAT (/,"Writting of ",a3," ring's composition file")
626 FORMAT (/,"Ring's composition files succefully written")
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_RINGS_COMPO allocation of ",a15)

END SUBROUTINE

SUBROUTINE WRITE_RINGS_PROP(TYPN, TYPEP)

USE PARAMETERS

IMPLICIT NONE

LOGICAL :: OUTP

INTEGER, INTENT(IN) :: TYPEP

CHARACTER (LEN=3), INTENT(IN) :: TYPN
CHARACTER (LEN=6) :: DIRP

call CHARINT(Nom, TYPEP)
DIRP='prop-'//Nom(2:LEN_TRIM(Nom))
NomSys=''
NomSys='mkdir -p rstat/'//DIRP
call SYSTEM(NomSyS)

write (6, 625) TYPN
write (6, 628)
write (6, 629)
write (6, 630)
write (6, 631)
write (6, 632)
write (6, 633)

NomSys=''
NomSys='rstat/'//DIRP//'/rp-'//TYPN//RIF(TYPEP)
open (unit=16, file=NomSys, action="write", status='unknown')

do l=3, TAILLD

  OUTP=.false.
  if (TYPN .eq. 'red') then 
    if (MOYRED(l) .ne. 0.0) OUTP=.true.
  elseif (TYPN .eq. 'irr') then
    if (MOYPUR(l) .ne. 0.0) OUTP=.true.
  endif

  if (OUTP) then 

    write (16, '("Full rings of size= ",i4," nodes")') l
    write (16, '("Average Coordination:")')
    do j=1, NSP
    do i=1, NSP
      write (16, '("For spec ",A2," N(",A2,")= ",f5.3," +/- ",f7.3)') TL(j), TL(i), COORDING(l,j,i), ETCOORDING(l,j,i)
    enddo
    enddo
    write (16, '("Distance first neighbors:")')
    do j=1, NSP-1
    do i=j+1, NSP
      write (16, '("d(",A2,"-",A2,")= ",f5.3," +/- ",f7.3)') TL(j), TL(i), DISTIJ(l,j,i), ETDISTIJ(l,j,i)
    enddo
    enddo
    write (16, '("Distance second neighbors:")')
    do j=1, NSP
      write (16, '("d(",A2,"-",A2,")= ",f5.3," +/- ",f7.3)') TL(j), TL(j), DISTIJ(l,j,j), ETDISTIJ(l,j,j)
    enddo
    write (16, '("Angles statistics:")')
    do j=1, NSP
      write (16, '("For spec ",A2," average angle= ",f7.3," +/- ",f7.3)') TL(j), ANGULAR(l,j), ETANGULAR(l,j)
    enddo
    write (16, '("Average dihedral= ",f7.3," +/- ",f7.3)') DIEDRAL(l), ETDIEDRAL(l)
    write (16, *)

  endif

enddo

close(16)

write (6, 626)

open (unit=18, file='rstat/'//DIRP//'/angular'//'-'//TYPN//RIF(TYPEP), action="write", status='unknown')
open (unit=20, file='rstat/'//DIRP//'/diedral'//'-'//TYPN//RIF(TYPEP), action="write", status='unknown')
open (unit=22, file='rstat/'//DIRP//'/coording'//'-'//TYPN//RIF(TYPEP), action="write", status='unknown')
open (unit=24, file='rstat/'//DIRP//'/distij'//'-'//TYPN//RIF(TYPEP), action="write", status='unknown')
open (unit=26, file='rstat/'//DIRP//'/distl'//'-'//TYPN//RIF(TYPEP), action="write", status='unknown')

do j=1, NSP

  do l=3, TAILLD

    OUTP=.false.
    if (TYPN .eq. 'red') then 
      if (MOYRED(l) .ne. 0.0) OUTP=.true.
    elseif (TYPN .eq. 'irr') then
      if (MOYPUR(l) .ne. 0.0) OUTP=.true.
    endif
    if (OUTP) then
      write (18, 627) l, ANGULAR(l,j), ETANGULAR(l,j), ETANGULAR(l,j)
    endif
  enddo

  write (18, *)
  write (20, *)

  do k=1, NSP
      do l=3, TAILLD
      OUTP=.false.
      if (TYPN .eq. 'red') then 
        if (MOYRED(l) .ne. 0.0) OUTP=.true.
      elseif (TYPN .eq. 'irr') then
        if (MOYPUR(l) .ne. 0.0) OUTP=.true.
      endif
      if (OUTP) then
        write (22, 627) l, COORDING(l,j,k), ETCOORDING(l,j,k), ETCOORDING(l,j,k)
      endif
    enddo
    write (22, *)
  enddo

enddo

do l=3, TAILLD
  write (20, 627) l, DIEDRAL(l), ETDIEDRAL(l), ETDIEDRAL(l)
enddo

do j=1, NSP-1
  do k=j+1, NSP
    do l=3, TAILLD
      OUTP=.false.
      if (TYPN .eq. 'red') then 
        if (MOYRED(l) .ne. 0.0) OUTP=.true.
      elseif (TYPN .eq. 'irr') then
        if (MOYPUR(l) .ne. 0.0) OUTP=.true.
      endif
      if (OUTP) then
        write (24, 627) l, DISTIJ(l,j,k), ETDISTIJ(l,j,k), ETDISTIJ(l,j,k)
      endif
    enddo
    write (24, *)
   enddo
enddo

do j=1, NSP
  do l=3, TAILLD
    OUTP=.false.
    if (TYPN .eq. 'red') then 
      if (MOYRED(l) .ne. 0.0) OUTP=.true.
    elseif (TYPN .eq. 'irr') then
      if (MOYPUR(l) .ne. 0.0) OUTP=.true.
    endif
    if (OUTP) then
      write (24, 627) l, DISTIJ(l,j,j), ETDISTIJ(l,j,j), ETDISTIJ(l,j,j)
    endif
  enddo
  write (24, *)
enddo

do l=3, TAILLD
  OUTP=.false.
  if (TYPN .eq. 'red') then 
    if (MOYRED(l) .ne. 0.0) OUTP=.true.
  elseif (TYPN .eq. 'irr') then
    if (MOYPUR(l) .ne. 0.0) OUTP=.true.
  endif
  if (OUTP) then
    write (26, 627) l, DISTL(l), ETDISTL(l), ETDISTL(l)
  endif
enddo

close(18)
close(20)
close(22)
close(24)
close(26)

deallocate(COORDING)
deallocate(DISTIJ)
deallocate(ANGULAR)
deallocate(DIEDRAL)
deallocate(DISTL)
deallocate(ETCOORDING)
deallocate(ETDISTIJ)
deallocate(ETANGULAR)
deallocate(ETDIEDRAL)
deallocate(ETDISTL)

625 FORMAT (/,"Writting of ",a3," ring's Properties including:")
626 FORMAT (/,"Ring's properties succefully written")
627 FORMAT (i4,3x,3(2x,f7.3))
628 FORMAT (/,"      => Distances First Neighbors")
629 FORMAT ("      => Distances Second Neighbors")
630 FORMAT ("      => Coordination Numbers")
631 FORMAT ("      => Pseudo-diameter of the rings")
632 FORMAT ("      => Direct angles")
633 FORMAT ("      => Diedral angles")

END SUBROUTINE WRITE_RINGS_PROP 

SUBROUTINE WRITE_GRRINGS(RNG, CAR, STA)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG
DOUBLE PRECISION, DIMENSION(TAILLD), INTENT(IN) :: STA

CHARACTER(LEN=3), INTENT(IN) :: CAR
CHARACTER(LEN=26) :: RGRFILE, AGRFILE

call CHARINT(Nom1, RNG)
NomSys=''
NomSys='mkdir -p rstat/gr-'//Nom1(2:LEN_TRIM(Nom1))
call SYSTEM(NomSys)

RGRFILE='rstat/gr-'//Nom1(2:LEN_TRIM(Nom1))//'/gr-r-'//CAR(1:LEN_TRIM(CAR))//RIF(RNG)
AGRFILE='rstat/gr-'//Nom1(2:LEN_TRIM(Nom1))//'/gr-r-'//CAR(1:LEN_TRIM(CAR))//RIFA(RNG)

write (6, 624) RGRFILE, AGRFILE

open (unit=12, file=RGRFILE, action="write", status='unknown')
open (unit=13, file=AGRFILE, action="write", status='unknown')

write (13, 006) 
write (13, 007) xaxis
write (13, 008) xaxis
write (13, 009) xaxis
write (13, 010) xaxis
write (13, 011) xaxis
write (13, 014)
write (13, 007) yaxis
write (13, 008) yaxis
write (13, 009) yaxis
write (13, 010) yaxis
write (13, 011) yaxis
write (13, 012)
write (13, 013)
m=0
do l=3, TAILLD
  if (STA(l) .ne. 0)then
  call CHARINT(Nom, m)
  call CHARINT(Nom1,l)
  n=AnINT(STA(l))
  call CHARINT(Nom2, n)
  TEXT=""
  TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""g(r) T"//Nom1(2:LEN_TRIM(Nom1))//" Nr= "//Nom2(2:LEN_TRIM(Nom2))//""""
  write (13, '(a35)') TEXT
  m=m+1
  call CHARINT(Nom, m)
  call CHARINT(Nom1,l)
  TEXT=""
  TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""dn(r) T"//Nom1(2:LEN_TRIM(Nom1))//""""
  write (13, '(a28)') TEXT
  m=m+1
  endif
enddo

m=0
do l=3, TAILLD
  if (STA(l) .ne. 0)then
  call CHARINT(Nom, m)
  write (13, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (13, 017)
  do i=1, NDV/2

    write (13, 018) (i-0.5)*DELTV, GREVAC(i,l)

  enddo
  m=m+1
  call CHARINT(Nom, m)
  write (13, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (13, 017)
  do i=1, NDV/2

    write (13, 018) (i-0.5)*DELTV, DNEVAC(i,l)

  enddo
  m=m+1
  endif
enddo

write (12, '("# Ring size gr/dn:    ")', advance='no') 
do l=3, TAILLD
if (STA(l) .ne. 0) write (12, '(3x,i15)', advance='no') l
enddo
write (12, *)

do i=1, NDV/2
write (12, '(f15.10)', advance='no') (i-0.5)*DELTV
do l=3, TAILLD

  if (STA(l) .ne. 0) write (12, 019, advance='no') (i-0.5)*DELTV, GREVAC(i,l), DNEVAC(i,l)

enddo
write (12, *)
enddo

close(12)
close(13)

deallocate(GREVAC)
deallocate(DNEVAC)

006 FORMAT ("@    xaxis  label ""r[\cE\C]""")
007 FORMAT ("@    ",A5,"  tick on")
008 FORMAT ("@    ",A5,"  tick major size 0.500000")
009 FORMAT ("@    ",A5,"  tick minor size 0.250000")
010 FORMAT ("@    ",A5,"  ticklabel on")
011 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
012 FORMAT ("@    legend on")
013 FORMAT ("@    legend box linestyle 0")
014 FORMAT ("@    yaxis  label ""g(r) rings""")
017 FORMAT ("@type xy")
018 FORMAT (f10.6,5x,f15.10)
019 FORMAT (3x,f10.6,5x,f15.10,5x,f15.10)
624 FORMAT (/,"Writting of Xmgrace data files: ",A26," and ",A26)

END SUBROUTINE WRITE_GRRINGS

SUBROUTINE WRITE_SQR(RNG, CAR, STA)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG
DOUBLE PRECISION, DIMENSION(TAILLD), INTENT(IN) :: STA

CHARACTER(LEN=3), INTENT(IN) :: CAR
CHARACTER(LEN=40) :: RSQFILE, ASQFILE

call CHARINT(Nom1, RNG)
NomSys=''
NomSys='mkdir -p rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))
call SYSTEM(NomSys)

RSQFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/baryc-al-'//CAR(1:LEN_TRIM(CAR))//RIF(RNG)
ASQFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/baryc-al-'//CAR(1:LEN_TRIM(CAR))//RIFA(RNG)

write (6, 624) RSQFILE, ASQFILE

open (unit=15, file=RSQFILE, action="write", status='unknown')
open (unit=16, file=ASQFILE, action="write", status='unknown')

write (16, 643)
write (16, 650) xaxis
write (16, 651) xaxis
write (16, 652) xaxis
write (16, 653) xaxis
write (16, 654) xaxis
write (16, 644)
write (16, 650) yaxis
write (16, 651) yaxis
write (16, 652) yaxis
write (16, 653) yaxis
write (16, 654) yaxis
write (16, 655) 
write (16, 656)
m=0

do l=3, TAILLD
  if (STA(l) .ne. 0)then
    call CHARINT(Nom, m)
    call CHARINT(Nom1,l)
    TEXT=""
    TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S(q) T"//Nom1(2:LEN_TRIM(Nom1))//""""
    write (16, '(a27)') TEXT
    m=m+1
  endif
enddo

call CHARINT(Nom, m)
TEXT=""
TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S(q) Tot"""
write (16, '(a27)') TEXT

m=0
do l=3, TAILLD
  if (STA(l) .ne. 0)then
    call CHARINT(Nom, m)
    write (16, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
    write (16, 659)
    do i=1, NUMBER_OF_Q_POINTS
      if (STOTR(i) .ne. 0.0) write (16, 638) Q_POINT(i), RS(l,i)
    enddo
    m=m+1
  endif
enddo
call CHARINT(Nom, m)
write (16, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
write (16, 659)
do i=1, NUMBER_OF_Q_POINTS
  if (STOTR(i) .ne. 0.0) write (16, 638) Q_POINT(i), STOTR(i)
enddo


write (15, '("#   Ring size:    ")', advance='no') 
do l=3, TAILLD
  if (STA(l) .ne. 0) write (15, '(3x,i15)', advance='no') l
enddo
write (15, *)

do i=1, NUMBER_OF_Q_POINTS

  write (15, 633, advance='no') Q_POINT(i)
  do l=3, TAILLD
    if (STA(l) .ne. 0) write (15, 633, advance='no') RS(l,i)
  enddo
  write (15,*)

enddo

close(15)
close(16)

deallocate(RS)
deallocate(STOTR)
deallocate(MBARY)

624 FORMAT (/,"Writting of Xmgrace data files: ",A31," and ",A31)
633 FORMAT (3x,f15.10)
638 FORMAT (f15.10,5x,f15.10)
643 FORMAT ("@    xaxis  label ""q[\cE\C\S-1\N]""")
644 FORMAT ("@    yaxis  label ""S(q)""")
650 FORMAT ("@    ",A5,"  tick on")
651 FORMAT ("@    ",A5,"  tick major size 0.500000")
652 FORMAT ("@    ",A5,"  tick minor size 0.250000")
653 FORMAT ("@    ",A5,"  ticklabel on")
654 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
655 FORMAT ("@    legend on")
656 FORMAT ("@    legend box linestyle 0")
659 FORMAT ("@type xy")

END SUBROUTINE WRITE_SQR

SUBROUTINE WR_SQNG(RNG, CAR, TXING)

USE PARAMETERS

INTEGER, INTENT(IN) :: RNG

CHARACTER(LEN=3), INTENT(IN) :: CAR
CHARACTER(LEN=5), INTENT(IN) :: TXING
CHARACTER(LEN=40) :: RSQFILE, ASQFILE, RFZFILE, AFZFILE, RBTFILE, ABTFILE

call CHARINT(Nom1, RNG)
NomSys=''
Nomsys='mkdir -p rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))
call SYSTEM(NomSys)

write (6,*)
write (6, 660) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))
write (6, 661) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))
write (6, 662) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))

do o=3, TAILLD

if (MOYRED(o) .ne. 0) then

call CHARINT(Nom3, o)
RSQFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-al-'//CAR(1:LEN_TRIM(CAR))//RIF(RNG)
ASQFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-al-'//CAR(1:LEN_TRIM(CAR))//RIFA(RNG)
RFZFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-fz-'//CAR(1:LEN_TRIM(CAR))//RIF(RNG)
AFZFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-fz-'//CAR(1:LEN_TRIM(CAR))//RIFA(RNG)
RBTFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-bt-'//CAR(1:LEN_TRIM(CAR))//RIF(RNG)
ABTFILE='rstat/sq-'//Nom1(2:LEN_TRIM(Nom1))//'/'//TXING//'-t'//Nom3(2:LEN_TRIM(Nom3))//'-bt-'//CAR(1:LEN_TRIM(CAR))//RIFA(RNG)

!write (6,*)
!write (6, 624) RSQFILE, ASQFILE
!write (6, 624) RFZFILE, AFZFILE
!write (6, 624) RBTFILE, ABTFILE

open (unit=15, file=RSQFILE, action="write", status='unknown')
open (unit=16, file=ASQFILE, action="write", status='unknown')
open (unit=17, file=RFZFILE, action="write", status='unknown')
open (unit=18, file=AFZFILE, action="write", status='unknown')
open (unit=19, file=RBTFILE, action="write", status='unknown')
open (unit=20, file=ABTFILE, action="write", status='unknown')

do i=0, 4, 2

write (16+i, 643)
write (16+i, 650) xaxis
write (16+i, 651) xaxis
write (16+i, 652) xaxis
write (16+i, 653) xaxis
write (16+i, 654) xaxis
write (16+i, 644)
write (16+i, 650) yaxis
write (16+i, 651) yaxis
write (16+i, 652) yaxis
write (16+i, 653) yaxis
write (16+i, 654) yaxis
write (16+i, 655) 
write (16+i, 656)
m=0

if (i .le. 2) then

  do j=1, NSP
  do k=1, NSP

  call CHARINT(Nom, m)
  TEXT=""
  if (i .eq. 0) TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S(q)["//TL(j)//","//TL(k)//"] T"//Nom3(2:LEN_TRIM(Nom3))//""""
  if (i .eq. 2) TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""Fz(q)["//TL(j)//","//TL(k)//"] T"//Nom3(2:LEN_TRIM(Nom3))//""""
  write (16+i, '(a45)') TEXT
  m=m+1

  enddo
  enddo

else 

  do j=1, 3

    call CHARINT(Nom, m)
    TEXT=""
    TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""BT(q)["//BT(j)//"] T"//Nom3(2:LEN_TRIM(Nom3))//""""
    write (16+i, '(a45)') TEXT
    m=m+1

  enddo

endif

if (i .eq. 0) then

  call CHARINT(Nom, m)
  TEXT=""
  TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S(q) T"//Nom3(2:LEN_TRIM(Nom3))//""""
  write (16+i, '(a45)') TEXT
  m=m+1

endif

if (i .le. 2) then

m=0

do j=1, NSP
do k=1, NSP

call CHARINT(Nom, m)
write (16+i, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
write (16+i, 659)
do n=1, NUMBER_OF_Q_POINTS
  if (FULLSQ(o,n) .ne. 0.0) then
    if (i .eq. 0) write (16+i, 638) Q_POINT(n), FULLSQP(o,n,j,k)
    if (i .eq. 2) write (16+i, 638) Q_POINT(n), FULLFZQ(o,n,j,k)
  endif
enddo
m=m+1

enddo
enddo

if (i .eq. 0) then

  call CHARINT(Nom, m)
  write (16+i, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (16+i, 659)
  do n=1, NUMBER_OF_Q_POINTS
    if (FULLSQ(o,n) .ne. 0.0) write (16+i, 638) Q_POINT(n), FULLSQ(o,n)
  enddo

endif

write (15+i, '("#   S(q)/Ring size:",4x)', advance='no') 

do m=1, NSP
do n=1, NSP
  write (15+i, '("t=",I2," [",A2,",",A2,"]",5x)', advance='no') o, TL(m), TL(n)
enddo
enddo
if (i .eq. 0) write (15+i, '("Full-t=",I2)', advance='no') o

write (15+i, *)

do k=1, NUMBER_OF_Q_POINTS

  write (15+i, 633, advance='no') Q_POINT(k)
 
  do m=1, NSP
  do n=1, NSP

    if (i .eq. 0) write (15+i, 633, advance='no') FULLSQP(o,k,m,n)
    if (i .eq. 2) write (15+i, 633, advance='no') FULLFZQ(o,k,m,n)

  enddo
  enddo

    if (i .eq. 0) write (15+i, 633, advance='no') FULLSQ(o,k)

write (15+i,*)

enddo

elseif (i .eq. 4) then

write (15+i, '("#   S(q)/Ring size:",6x)', advance='no') 

m=0

do j=1, 3

  call CHARINT(Nom, m)
  write (16+i, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (16+i, 659)
  do n=1, NUMBER_OF_Q_POINTS

    if (FULLSQ(o,n) .ne. 0.0) write (16+i, 638) Q_POINT(n), FULLBTQ(o,n,j)

  enddo
  m=m+1

enddo

do j=1, 3
write (15+i, '("t=",I2," BT-",A2,8x)', advance='no') o, BT(j)
enddo

write (15+i, *)

do k=1, NUMBER_OF_Q_POINTS

  write (15+i, 633, advance='no') Q_POINT(k)

  do m=1, 3

    write (15+i, 633, advance='no') FULLBTQ(o,k,m)

  enddo
  write (15+i, *)

enddo

endif

enddo

close(15)
close(16)
close(17)
close(18)
close(19)
close(20)

!write (6,*)
!write (6, 640) RSQFILE, ASQFILE
!write (6, 640) RFZFILE, AFZFILE
!write (6, 640) RBTFILE, ABTFILE

endif

enddo

!write (6,*)
!write (6, 663) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))
!write (6, 664) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))
!write (6, 665) Nom1(2:LEN_TRIM(Nom1)), TXING, CAR(1:LEN_TRIM(CAR))

deallocate(FULLSQ)
deallocate(FULLSQP)
deallocate(FULLFZQ)
deallocate(FULLBTQ)

!624 FORMAT ("Writting of Xmgrace data files: ",A35," and ",A35)
633 FORMAT (3x,f15.10)
638 FORMAT (f15.10,5x,f15.10)
!640 FORMAT (A35," and ",A35," succesfully written")
643 FORMAT ("@    xaxis  label ""q[\cE\C\S-1\N]""")
644 FORMAT ("@    yaxis  label ""S(q)""")
650 FORMAT ("@    ",A5,"  tick on")
651 FORMAT ("@    ",A5,"  tick major size 0.500000")
652 FORMAT ("@    ",A5,"  tick minor size 0.250000")
653 FORMAT ("@    ",A5,"  ticklabel on")
654 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
655 FORMAT ("@    legend on")
656 FORMAT ("@    legend box linestyle 0")
659 FORMAT ("@type xy")
660 FORMAT ("Writting of Xmgrace data files: rstat/sq-",A1,"/",A5,"-t??-al-",A3,".???")
661 FORMAT ("Writting of Xmgrace data files: rstat/sq-",A1,"/",A5,"-t??-fz-",A3,".???")
662 FORMAT ("Writting of Xmgrace data files: rstat/sq-",A1,"/",A5,"-t??-bt-",A3,".???")
!663 FORMAT ("rstat/sq-",A1,"/",A5,"-t??-al-",A3,".??? files succesfully written")
!664 FORMAT ("rstat/sq-",A1,"/",A5,"-t??-fz-",A3,".??? files succesfully written")
!665 FORMAT ("rstat/sq-",A1,"/",A5,"-t??-bt-",A3,".??? files succesfully written")

END SUBROUTINE WR_SQNG
