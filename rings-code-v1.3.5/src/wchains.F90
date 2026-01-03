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
!
! Ring statistics output routine
!

SUBROUTINE WRITE_CHAINS

USE PARAMETERS

IMPLICIT NONE

INTEGER, DIMENSION(TAILLC,NS) :: PNRING
DOUBLE PRECISION :: maxi

allocate(MOYRED(TAILLC), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MOYRED"
  STOP
endif
allocate(RED(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "RED"
  STOP
endif

if (NS .gt. 1) then
  allocate(ECTYPE(TAILLC), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "ECTYPE"
    STOP
  endif
  ECTYPE(:)=0
endif

PNRING(:,:)=0

#ifdef MPI
do i=1, NS
  do j=2,TAILLC
    PNRING(j,i)=MPI_NRING(j,i)
  enddo
enddo
#else
do i=1, NS
  do j=2,TAILLC
    PNRING(j,i)=NRING(j,i)
  enddo
enddo
#endif

do l=2, TAILLC

  do i=1, NS
    RED(i)=dble(PNRING(l,i))
  enddo

  if (NS .gt. 1) then
    MOYRED(l)=0.0d0
    ECTYPE(l)=0.0d0
    call MOYENNE(RED, NS, MOYRED(l))
    call ECT_TYPE(MOYRED(l), RED, NS, ECTYPE(l))
  else
    MOYRED(l)=RED(1)
  endif

enddo

call SYSTEM('mkdir -p cstat')

allocate(TOTPSTEP(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "TOTPSTEP"
  STOP
endif

do i=1, NS
  TOTPSTEP(i)=0
  do j=2, TAILLC
    TOTPSTEP(i)=TOTPSTEP(i)+PNRING(j,i)
  enddo
enddo

TEXT=''
TEXT="cstat/evol-chains.dat"
write (6, 626) TEXT
open (unit=15, file=TEXT, action='write', status='unknown')

write (15, 630)

do i=1, NS

  write (15, '(/,"Step ",I4)') i
  write (15, '("Total number of chains: ",f5.0,/)') TOTPSTEP(i)
  do j=2, TAILLC
    k=PNRING(j,i)
    w=dble(PNRING(j,i))/NTLT
    if (k .ne. 0) then
      write (15, 632) dble(j), k, w
    else
      write (15, 632) dble(j), 0, 0.0
    endif
  enddo

enddo

close(15)

!write (6, 627) TEXT

maxi=0.0d0
do l=2, TAILLC

  maxi=max(MOYRED(l), maxi)

enddo

FILE1='cstat/chains.dat'
FILE2='cstat/chains.agr'

write (6, 621) FILE1, FILE2

open(unit=20, file=FILE1, action="write", status='unknown')
open(unit=21, file=FILE2, action="write", status='unknown')

if (NS .gt. 1) then
  write (20, 631)
else
  write (20, 630)
endif

write (21, 615)
write (21, 616)
write (21, 614) TAILLC+1, 1
write (21, 601) 
write (21, 602) xaxis
write (21, 603) xaxis
write (21, 604) xaxis
write (21, 605) xaxis
write (21, 606) xaxis
write (21, 617) xaxis, 1.0
write (21, 618) xaxis, 1
write (21, 612)
write (21, 602) yaxis
write (21, 603) yaxis
write (21, 604) yaxis
write (21, 605) yaxis
write (21, 606) yaxis
write (21, 617) yaxis, 0.5
write (21, 618) yaxis, 4
write (21, 607)
write (21, 608)
m=0
do l=2, TAILLC

  if (MOYRED(l) .ne. 0.0) then
    call CHARINT(Nom, m)
    call CHARINT(Nom2, l)
    write (21, *) "@    s",Nom(2:LEN_TRIM(Nom))," legend  ""t",Nom2(2:LEN_TRIM(Nom2)),""""
    write (21, *) "@    s",Nom(2:LEN_TRIM(Nom))," line linestyle 0"
    write (21, *) "@    s",Nom(2:LEN_TRIM(Nom))," symbol fill pattern 14"
    write (21, *) "@    s",Nom(2:LEN_TRIM(Nom))," avalue on"
    m=m+1
  endif

enddo

m=0
do l=2, TAILLC

  if (MOYRED(l) .ne. 0) then

    if (NS .gt. 1) then

      call CHARINT(Nom, m)
      write (21, *) "@target G0.S",Nom(2:LEN_TRIM(Nom))
      write (21, 611)
      write (20, 619) l, MOYRED(l), ECTYPE(l), MOYRED(l)/NTLT, ECTYPE(l)/NTLT
      write (21, 600) l, MOYRED(l), MOYRED(l)/NTLT
      m=m+1

    else

      call CHARINT(Nom, m)
      write (21, *) "@target G0.S",Nom(2:LEN_TRIM(Nom))
      write (21, 611) 
      write (20, 600) l, MOYRED(l), MOYRED(l)/NTLT
      write (21, 600) l, MOYRED(l), MOYRED(l)/NTLT
      m=m+1

    endif

  endif

enddo

close(20)
close(21)

deallocate(TOTPSTEP)
deallocate(RED)

if (NS .gt. 1) then

  deallocate(ECTYPE)

endif

write (6, 625)

!598 FORMAT (A17," and ",A18," succesfully written")
599 FORMAT ("Writting of Xmgrace data files: ",A17," and ",A18)
600 FORMAT (i4,2(5x,f7.3))
601 FORMAT ("@    xaxis  label ""Size of the chain""")
602 FORMAT ("@    ",A5,"  tick on")
603 FORMAT ("@    ",A5,"  tick major size 0.500000")
604 FORMAT ("@    ",A5,"  tick minor size 0.250000")
605 FORMAT ("@    ",A5,"  ticklabel on")
606 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
607 FORMAT ("@    legend on")
608 FORMAT ("@    legend box linestyle 0")
609 FORMAT ("@    yaxis  label ""Number of chains per atom""")
611 FORMAT ("@type bar")
612 FORMAT ("@    yaxis  label ""Number of chains""")
613 FORMAT (f4.1,5x,I5,4(5x,f9.3))
614 FORMAT ("@    world 1, 0, ",I3,",",I3)
615 FORMAT ("@version 50117")
616 FORMAT ("@with g0")
617 FORMAT ("@    ",A5,"  tick major ",f3.1)
618 FORMAT ("@    ",A5,"  tick minor ticks ",I1)
619 FORMAT (i4,4(5x,f9.3))
621 FORMAT (/,"Writting of Xmgrace data files: ",A17," and ",A18)
!622 FORMAT (/,A17," and ",A18," succesfully written")
625 FORMAT (/,"Chains statistics outputting done")
626 FORMAT (/,"Writting of chains search results for each step: ",A22)
!627 FORMAT (/,A22," succesfully written")
630 FORMAT ("#Size",6x,"Number",6x,"Cc")
631 FORMAT ("#Size",7x,"Number",10x"+/-",11x,"Cc",12x"+/-")
632 FORMAT (f4.1,5x,I5,5x,f9.3)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_CHAINS allocation of ",a15)

END SUBROUTINE WRITE_CHAINS

SUBROUTINE WRITE_CHAINS_LIST(CSTEP)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: CSTEP

j=0
do l=2, TAILLC
  if (NRING(l,CSTEP) .ne. 0) then
    j=j+1
  endif
enddo
allocate(CHAINFILE(j), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CHAINFILE"
  STOP
endif


NomSys=''
NomSys='mkdir -p cstat/liste'
call SYSTEM(NomSys)

if (OUTRINGS) then
  NomSys=''
  NomSys='mkdir -p cstat/liste/xyz'
  call SYSTEM(NomSys)
  NomSys=''
  NomSys='cstat/liste/xyz/'
endif

j=1
k=1

do l=2, TAILLC

  if (NRING(l,CSTEP) .ne. 0) then

    call CHARINT(Nom, l)
    CHAINFILE(j)='cstat/liste/c-'//Nom(2:LEN_TRIM(Nom))
    j=j+1

  endif

enddo

k=1
m=1

write (6, 623) 
write (6, 624)

do l=2, TAILLC

  if (OUTRINGS) then
    allocate(POA(l,3), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "POA"
      STOP
    endif
  endif

  if (NRING(l,CSTEP) .ne. 0) then

    open (unit=16+l, file=CHAINFILE(k), action="write", status='unknown')

    do j=1,  NRING(l,CSTEP)

      do n=1, l
        write (16+l, '(I4,3x)', advance='no') RINGORD(l,j,n,CSTEP)
      enddo
      write (16+l, *)

      if (OUTRINGS) then
        do n=1, l
          IDR=RINGORD(l,j,n,CSTEP)
          do p=1, 3
            POA(n,p)=FULLPOS(IDR,p,CSTEP)
          enddo
        enddo
        call CHARINT(Nom, l)
        call CHARINT(Nom1, j)
        NomS=NomSys(1:LEN_TRIM(NomSys))//Nom(2:LEN_TRIM(Nom))//'-'//Nom1(2:LEN_TRIM(Nom1))//'.xyz'
        open(unit=20+l, file=NomS, action="write", status='unknown')
        write (20+l, *) l
        write (20+l, *)
        do p=1, l
          IDR=RINGORD(l,j,p,CSTEP)
          write (20+l, 626) TL(LOT(IDR)), POA(p,1), POA(p,2), POA(p,3)
        enddo
        close(20+l)
      endif

    enddo

    close(16+l)
    k=k+1
    
  endif

  if (OUTRINGS) deallocate(POA)

enddo

deallocate(CHAINFILE)

623 FORMAT (/,"Writting of chain's full-list for the first MD Step")
624 FORMAT (/,"Writting in chain-size cstat/liste/c?.dat and cstat/liste/ch?.dat files")
625 FORMAT (/,"Writting in chain-size cstat/liste/c?.dat")
626 FORMAT (a2,3(3x,f15.10))
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_CHAINS_LIST allocation of ",a15)

END SUBROUTINE WRITE_CHAINS_LIST
