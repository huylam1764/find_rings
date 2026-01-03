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
! Vacuum distribution output routine
!

SUBROUTINE WVACUUM

USE PARAMETERS

IMPLICIT NONE

NomSys=''
NomSys='mkdir -p voids'
call SYSTEM (NomSys)

write (6,004)

open (unit=12, file="voids/s-voids.dat", form='formatted', action="write", status='unknown')
open (unit=13, file="voids/s-voids.agr", form='formatted', action="write", status='unknown')

write (13, 006) 
write (13, 007) xaxis
write (13, 008) xaxis
write (13, 009) xaxis
write (13, 010) xaxis
write (13, 011) xaxis
write (13, 022)
write (13, 007) yaxis
write (13, 008) yaxis
write (13, 009) yaxis
write (13, 010) yaxis
write (13, 011) yaxis
write (13, 012)
write (13, 013)
write (13, 015) dble(MNVAC)/(NDV**3)
write (13, 016)
write (13, 017)
do i=1, NDV

  write (12, 018) MINVAC+(i-0.5)*DELV, dble(DAC(i))/NS/(NDV**3)
  write (13, 018) MINVAC+(i-0.5)*DELV, dble(DAC(i))/NS/(NDV**3)

enddo

close(12)
close(13)

write (6, 005) "voids/g-voids.dat", "voids/g-voids.agr"

open (unit=12, file="voids/g-voids.dat", form='formatted', action="write", status='unknown')
open (unit=13, file="voids/g-voids.agr", form='formatted', action="write", status='unknown')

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
write (13, 015) dble(MNVAC)/(NDV**3)
write (13, 016)
write (13, 017)
do i=1, NDV

  write (12, 019) (i-0.5)*DELTV, GRVAC(i)/NS, DNVAC(i)/NS
  write (13, 018) (i-0.5)*DELTV, GRVAC(i)/NS

enddo

write (13, 020)
write (13, 021)
write (13, 017)
do i=1, NDV/2

  write (13, 018) (i-0.5)*DELTV, DNVAC(i)/NS

enddo

close(12)
close(13)

deallocate(GRVAC)
deallocate(DNVAC)
deallocate(DAC)

004 FORMAT (/,"Writing of voids sizes repartition function : ",A17," and ",A17)
005 FORMAT (/,"Writing of voids correlation function : ",A17," and ",A17)
006 FORMAT ("@    xaxis  label ""r[\cE\C]""")
007 FORMAT ("@    ",A5,"  tick on")
008 FORMAT ("@    ",A5,"  tick major size 0.500000")
009 FORMAT ("@    ",A5,"  tick minor size 0.250000")
010 FORMAT ("@    ",A5,"  ticklabel on")
011 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
012 FORMAT ("@    legend on")
013 FORMAT ("@    legend box linestyle 0")
014 FORMAT ("@    yaxis  label ""g(r)voids""")
015 FORMAT ("@    s0 legend  ""voids ratio= ",f9.6,"""")
016 FORMAT ("@target G0.S0")
017 FORMAT ("@type xy")
018 FORMAT (f10.6,5x,f15.7)
019 FORMAT (f10.6,5x,f15.10,5x,f15.7)
020 FORMAT ("@    s1 legend  ""dn(voids)""")
021 FORMAT ("@target G0.S1")
022 FORMAT ("@    yaxis  label ""Size distribution of voids""")

END SUBROUTINE

SUBROUTINE WVACUUM2

USE PARAMETERS

CHARACTER(LEN=26) :: RGRFILE, AGRFILE

NomSys=''
NomSys='mkdir -p voids'
call SYSTEM (NomSys)

RGRFILE='voids/size-g-voids.dat'
AGRFILE='voids/size-g-voids.agr'

write (6, 005) RGRFILE, AGRFILE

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
do l=1, DTV
  if (NPVAC(l) .ne. 0)then
  call CHARINT(Nom, m)
  call CHARINT(Nom1,l)
  n=AnINT(NPVAC(l)/real(NS))
  call CHARINT(Nom2, n)
  TEXT=""
  TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""g(r) T"//Nom1(2:LEN_TRIM(Nom1))//" Nr= "//Nom2(2:LEN_TRIM(Nom2))//" Radius= "
  write (13, '(a42,f9.5,a1)') TEXT, MINVAC+l*(MAXVAC-MINVAC)/DTV, """"
  m=m+1
  call CHARINT(Nom, m)
  TEXT=""
  TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""dn(r) T"//Nom1(2:LEN_TRIM(Nom1))//""""
  write (13, '(a27)') TEXT
  m=m+1
  endif
enddo

m=0
do l=1, DTV
  if (NPVAC(l) .ne. 0)then
  call CHARINT(Nom, m)
  write (13, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (13, 017)
  do i=1, NDV/2

    write (13, 018) (i-0.5)*DELTV, GREVAC(i,l)/NS

  enddo
  m=m+1
  call CHARINT(Nom, m)
  write (13, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
  write (13, 017)
  do i=1, NDV/2

    write (13, 018) (i-0.5)*DELTV, DNEVAC(i,l)/NS

  enddo
  m=m+1
  endif
enddo

write (12, '("# voids/size gr/dn:    ")', advance='no') 
do l=1, DTV
if (NPVAC(l) .ne. 0) write (12, '(1x,i2,3x,f9.5)', advance='no') l, MINVAC+l*(MAXVAC-MINVAC)/DTV
enddo
write (12, *)

do i=1, NDV/2
write (12, '(f15.10)', advance='no') (i-0.5)*DELTV
do l=1, DTV

  if (NPVAC(l) .ne. 0) write (12, 019, advance='no') (i-0.5)*DELTV, GREVAC(i,l)/NS, DNEVAC(i,l)/NS

enddo
write (12, *)
enddo

close(12)
close(13)

deallocate(NPVAC)
deallocate(GREVAC)
deallocate(DNEVAC)

005 FORMAT (/,"Writing of voids correlation function by size: ",A22," and ",A22)
006 FORMAT ("@    xaxis  label ""r[\cE\C]""")
007 FORMAT ("@    ",A5,"  tick on")
008 FORMAT ("@    ",A5,"  tick major size 0.500000")
009 FORMAT ("@    ",A5,"  tick minor size 0.250000")
010 FORMAT ("@    ",A5,"  ticklabel on")
011 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
012 FORMAT ("@    legend on")
013 FORMAT ("@    legend box linestyle 0")
014 FORMAT ("@    yaxis  label ""g(r) voids""")
017 FORMAT ("@type xy")
018 FORMAT (f10.6,5x,f15.7)
019 FORMAT (3x,f10.6,5x,f15.10,5x,f15.7)

END SUBROUTINE
