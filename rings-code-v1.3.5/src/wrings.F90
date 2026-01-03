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

SUBROUTINE WRITE_RINGS(TYPERING)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TYPERING
DOUBLE PRECISION :: maxi

INTEGER, DIMENSION(TAILLD,NS) :: PNRING, PNIRR
INTEGER, DIMENSION(TAILLD,NS) :: PNDRAT, PIRRAT

allocate(MOYRED(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "MOYRED"
  STOP
endif
allocate(RED(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "RED"
  STOP
endif

allocate(MOYPUR(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "MOYPUR"
  STOP
endif
allocate(IRRED(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "IRRED"
  STOP
endif

allocate(MOYRAT(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "MOYRAT"
  STOP
endif
allocate(REDAT(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "REDAT"
  STOP
endif

allocate(MOYPAT(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "MOYPAT"
  STOP
endif
allocate(IRRAT(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "IRRAT"
  STOP
endif

if (NS .gt. 1) then

  allocate(ECTYPE(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TYPERING, "ECTYPE"
    STOP
  endif
  allocate(ECTYP(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TYPERING, "ECTYP"
    STOP
  endif
  ECTYPE(:)=0
  ECTYP(:)=0

  allocate(ECTYPAT(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TYPERING, "ECTYPAT"
    STOP
  endif

  allocate(ECTAT(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TYPERING, "ECTAT"
    STOP
  endif
  ECTYPAT(:)=0
  ECTAT(:)=0

endif

PNRING(:,:)=0
PNIRR(:,:)=0
PNDRAT(:,:)=0
PIRRAT(:,:)=0

#ifdef MPI
do i=1, NS
  do j=3,TAILLD
    PNRING(j,i)=MPI_NRING(j,i)
    PNIRR(j,i)=MPI_NIRR(j,i)
    if (TYPERING .lt. 5) then
      PNDRAT(j,i)=MPI_INDRAT(j,i)
      PIRRAT(j,i)=MPI_NIRRAT(j,i)
    else
      PNDRAT(j,i)=MPI_NRING(j,i)
      PIRRAT(j,i)=MPI_NIRR(j,i)
    endif
  enddo
enddo
#else
do i=1, NS
  do j=3,TAILLD
    PNRING(j,i)=NRING(j,i)
    PNIRR(j,i)=NIRR(j,i)
    if (TYPERING .lt. 5) then
      PNDRAT(j,i)=INDRAT(j,i)
      PIRRAT(j,i)=NIRRAT(j,i)
    else
      PNDRAT(j,i)=NRING(j,i)
      PIRRAT(j,i)=NIRR(j,i)
    endif
  enddo
enddo
#endif

do l=3, TAILLD

  do i=1, NS

    RED(i)=dble(PNRING(l,i))
    IRRED(i)=dble(PNIRR(l,i))
    REDAT(i)=dble(PNDRAT(l,i))
    IRRAT(i)=dble(PIRRAT(l,i))

  enddo

  if (NS .gt. 1) then

    MOYRED(l)=0.0d0
    MOYPUR(l)=0.0d0
    ECTYPE(l)=0.0d0
    ECTYP(l)=0.0d0

    call MOYENNE(RED, NS, MOYRED(l))
    call MOYENNE(IRRED, NS, MOYPUR(l))
    call ECT_TYPE(MOYRED(l), RED, NS, ECTYPE(l))
    call ECT_TYPE(MOYPUR(l), IRRED, NS, ECTYP(l))

    MOYRAT(l)=0.0d0
    MOYPAT(l)=0.0d0
    ECTYPAT(l)=0.0d0
    ECTAT(l)=0.0d0

    call MOYENNE(REDAT, NS, MOYRAT(l))
    call MOYENNE(IRRAT, NS, MOYPAT(l))
    call ECT_TYPE(MOYRAT(l), REDAT, NS, ECTYPAT(l))
    call ECT_TYPE(MOYPAT(l), IRRAT, NS, ECTAT(l))

  else

    MOYRED(l)=RED(1)
    MOYPUR(l)=IRRED(1)
    MOYRAT(l)=REDAT(1)
    MOYPAT(l)=IRRAT(1)

  endif

enddo

call SYSTEM('mkdir -p rstat')

allocate(TOTPSTEP(NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPERING, "TOTPSTEP"
  STOP
endif

do i=1, NS
  TOTPSTEP(i)=0
  do j=3, TAILLD
    TOTPSTEP(i)=TOTPSTEP(i)+PNRING(j,i)
  enddo
enddo

call WRITE_RMATRIX(TYPERING)

TEXT=''
TEXT="rstat/evol-r"//RIF(TYPERING)
write (6, 626) TEXT
open (unit=15, file=TEXT, action='write', status='unknown')
TEXT=''
TEXT="rstat/evol-RINGS"//RIF(TYPERING)
open (unit=16, file=TEXT, action='write', status='unknown')

write (15, 631)
write (16, 630)

do i=1, NS

  do j=0, 1
    write (15+j, '(/,"Step ",I4)') i
    write (15+j, '("Total number of rings: ",f5.0,/)') TOTPSTEP(i)
  enddo
  do j=3, TAILLD

    k=PNRING(j,i)
    l=PNIRR(j,i)
    m=PNDRAT(j,i)
    n=PIRRAT(j,i)
    w=dble(PNRING(j,i))/NTLT
    x=dble(PNIRR(j,i))/NTLT
    y=dble(PNDRAT(j,i))/NTLT
    z=dble(PIRRAT(j,i))/NTLT
    if (k .ne. 0) then
      write (16, 613) dble(j), k, w, dble(PPNA(j,j,i))/NTLT, dble(PPNAMAX(j,i))/PPNA(j,j,i), dble(PPNAMIN(j,i))/PPNA(j,j,i)
      write (15, 632) dble(j), k, w, m, y, l, w, n, z
    else
      write (16, 613) dble(j), 0, 0.0, 0.0, 0.0, 0.0
      write (15, 632) dble(j), 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0
    endif
  enddo

enddo

close(15)
close(16)

deallocate(PPNA)
deallocate(PPNAMAX)
deallocate(PPNAMIN)

!write (6, 627) TEXT

maxi=0.0d0
do l=3, TAILLD

  maxi=max(MOYRED(l), maxi)

enddo

FILE1='rstat/rings'//RIF(TYPERING)
FILE2='rstat/rings'//RIFA(TYPERING)
FILE3='rstat/r-p-at'//RIF(TYPERING)
FILE4='rstat/r-p-at'//RIFA(TYPERING)

write (6, 621) FILE1, FILE3
write (6, 599) FILE2, FILE4

open(unit=20, file=FILE1, action="write", status='unknown')
open(unit=21, file=FILE2, action="write", status='unknown')
open(unit=22, file=FILE3, action="write", status='unknown')
open(unit=23, file=FILE4, action="write", status='unknown')

do i=0, 2, 2

write (21+i, 615)
write (21+i, 616)
write (21+i, 614) TAILLD+1, 1
write (21+i, 601) 
write (21+i, 602) xaxis
write (21+i, 603) xaxis
write (21+i, 604) xaxis
write (21+i, 605) xaxis
write (21+i, 606) xaxis
write (21+i, 617) xaxis, 1.0
write (21+i, 618) xaxis, 1
if (i .eq. 0) then
write (21+i, 612)
else
write (21+i, 609)
endif
write (21+i, 602) yaxis
write (21+i, 603) yaxis
write (21+i, 604) yaxis
write (21+i, 605) yaxis
write (21+i, 606) yaxis
write (21+i, 617) yaxis, 0.5
write (21+i, 618) yaxis, 4
write (21+i, 607)
write (21+i, 608)
m=0
do l=3, TAILLD

  if (MOYRED(l) .ne. 0.0) then
    call CHARINT(Nom, m)
    call CHARINT(Nom2, l)
    write (21+i, *) "@    s",Nom(2:LEN_TRIM(Nom))," legend  ""t",Nom2(2:LEN_TRIM(Nom2)),""""
    write (21+i, *) "@    s",Nom(2:LEN_TRIM(Nom))," line linestyle 0"
    write (21+i, *) "@    s",Nom(2:LEN_TRIM(Nom))," symbol fill pattern 14"
    write (21+i, *) "@    s",Nom(2:LEN_TRIM(Nom))," avalue on"
    m=m+1
  endif

enddo

m=0
do l=3, TAILLD

  if (MOYRED(l) .ne. 0) then

    if(NS .gt. 1) then

      call CHARINT(Nom, m)
      write (21+i, *) "@target G0.S",Nom(2:LEN_TRIM(Nom))
      write (21+i, 611)
      if (i .eq. 0) then
        write (20+i, 619) l, MOYRED(l)/NTLT, ECTYPE(l)/NTLT, MOYPUR(l)/NTLT, ECTYP(l)/NTLT
!        write (20+i, 619) l, MOYRED(l)/NA, ECTYPE(l)/NA, MOYPUR(l)/NA, ECTYP(l)/NA
      else
        write (20+i, 619) l, MOYRAT(l)/NTLT, ECTYPAT(l)/NTLT, MOYPAT(l)/NTLT, ECTAT(l)/NTLT
!        write (20+i, 619) l, MOYRAT(l)/NA, ECTYPAT(l)/NA, MOYPAT(l)/NA, ECTAT(l)/NA
      endif

      if (i .eq. 0) then
        write (21+i, 600) l, MOYRED(l)/NTLT
!        write (21+i, 600) l, MOYRED(l)/NA
      else
        write (21+i, 600) l, MOYRAT(l)/NTLT
!        write (21+i, 600) l, MOYRAT(l)/NA
      endif

      m=m+1

    else

      call CHARINT(Nom, m)
      write (21+i, *) "@target G0.S",Nom(2:LEN_TRIM(Nom))
      write (21+i, 611) 
      if (i .eq. 0) then
        write (20+i, 620) l, MOYRED(l)/NTLT, MOYPUR(l)/NTLT
!        write (20+i, 620) l, MOYRED(l)/NA, MOYPUR(l)/NA
      else
        write (20+i, 620) l, MOYRAT(l)/NTLT, MOYPAT(l)/NTLT
!        write (20+i, 620) l, MOYRAT(l)/NA, MOYPAT(l)/NA
      endif

      if (i .eq. 0) then
        write (21+i, 600) l, MOYRED(l)/NTLT
!        write (21+i, 600) l, MOYRED(l)/NA
      else
        write (21+i, 600) l, MOYRAT(l)/NTLT
!        write (21+i, 600) l, MOYRAT(l)/NA
      endif
      m=m+1

    endif

  endif

enddo

enddo

close(20)
close(21)
close(22)
close(23)

!write (6, 622) FILE1, FILE3
!write (6, 598) FILE2, FILE4

deallocate(TOTPSTEP)
deallocate(RED)
deallocate(IRRED)
deallocate(REDAT)
deallocate(IRRAT)
deallocate(MOYRAT)
deallocate(MOYPAT)

if (NS .gt. 1) then

  deallocate(ECTYPE)
  deallocate(ECTYP)
  deallocate(ECTYPAT)
  deallocate(ECTAT)

endif

write (6, 625)

!598 FORMAT (A17," and ",A18," succesfully written")
599 FORMAT ("Writting of Xmgrace data files: ",A17," and ",A18)
600 FORMAT (i4,5x,f7.3)
601 FORMAT ("@    xaxis  label ""Taille de l'anneau""")
602 FORMAT ("@    ",A5,"  tick on")
603 FORMAT ("@    ",A5,"  tick major size 0.500000")
604 FORMAT ("@    ",A5,"  tick minor size 0.250000")
605 FORMAT ("@    ",A5,"  ticklabel on")
606 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
607 FORMAT ("@    legend on")
608 FORMAT ("@    legend box linestyle 0")
609 FORMAT ("@    yaxis  label ""Nombre d'anneaux par atome""")
611 FORMAT ("@type bar")
612 FORMAT ("@    yaxis  label ""Nombre d'anneaux""")
613 FORMAT (f4.1,5x,I5,4(5x,f9.3))
614 FORMAT ("@    world 1, 0, ",I3,",",I3)
615 FORMAT ("@version 50117")
616 FORMAT ("@with g0")
617 FORMAT ("@    ",A5,"  tick major ",f3.1)
618 FORMAT ("@    ",A5,"  tick minor ticks ",I1)
619 FORMAT (i4,2(5x,f9.3,5x,"(",f9.3,")"))
620 FORMAT (i4,2(5x,f9.3))
621 FORMAT (/,"Writting of Xmgrace data files: ",A17," and ",A18)
!622 FORMAT (/,A17," and ",A18," succesfully written")
625 FORMAT (/,"Rings statistics outputting done")
626 FORMAT (/,"Writting of ring hunt results for each step: ",A22)
!627 FORMAT (/,A22," succesfully written")
630 FORMAT ("#Size",6x,"Number",6x,"Rc(n)",9x,"PN(n)",9x,"Pmax(n)",7x,"Pmin(n)")
631 FORMAT ("#Size",6x,"Number",6x,"Rc",11x,"Rn",9x,"Rn/NTLT",4x,"Irr-Num",6x,"Irr-Rc",6x,"Irr-Rn",6x,"Irr-Rn/NTLT")
632 FORMAT (f4.1,4(5x,I5,5x,f9.3))

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_RINGS ",I1," allocation of ",a15)

END SUBROUTINE WRITE_RINGS

SUBROUTINE WRITE_RINGS_LIST(TYPER, RSTEP)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: TYPER, RSTEP

j=0
do l=3, TAILLD
  if (NRING(l,RSTEP) .ne. 0) then
    j=j+1
  endif
enddo
allocate(RINGDFILE(j), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, TYPER, "RINGDFILE"
  STOP
endif


if (TYPER .lt. 5) then
  k=0
  do l=3, TAILLD
    if (NIRR(l,RSTEP) .ne. 0) then
      k=k+1
    endif
  enddo
  allocate(IRRFILE(k), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, TYPER, "IRRFILE"
    STOP
  endif
endif

call CHARINT(Nom1, TYPER)
NomSys=''
NomSys='mkdir -p rstat/liste-'//Nom1(2:LEN_TRIM(Nom1))
call SYSTEM(NomSys)

if (OUTRINGS) then
  NomSys=''
  NomSys='mkdir -p rstat/liste-'//Nom1(2:LEN_TRIM(Nom1))//'/xyz'
  call SYSTEM(NomSys)
  NomSys=''
  NomSys='rstat/liste-'//Nom1(2:LEN_TRIM(Nom1))//'/xyz'
endif

j=1
k=1

do l=3, TAILLD

  if (NRING(l,RSTEP) .ne. 0) then

    call CHARINT(Nom, l)
    RINGDFILE(j)='rstat/liste-'//Nom1(2:LEN_TRIM(Nom1))//'/r'//Nom(2:LEN_TRIM(Nom))//RIF(TYPER)
    j=j+1

    if (NIRR(l,RSTEP) .ne. 0 .and. TYPER .lt. 5) then
      IRRFILE(k)='rstat/liste-'//Nom1(2:LEN_TRIM(Nom1))//'/ri'//Nom(2:LEN_TRIM(Nom))//RIF(TYPER)
      k=k+1
    endif

  endif

enddo

k=1
m=1

write (6, 623) 
if (TYPER .lt. 5) then
  write (6, 624) TYPER, TYPER
else
  write (6, 625) TYPER
endif

do l=3, TAILLD

  if (OUTRINGS) then
    allocate(POA(l,3), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, TYPER, "POA"
      STOP
    endif
  endif

  if (NRING(l,RSTEP) .ne. 0) then

    open (unit=16+l, file=RINGDFILE(k), action="write", status='unknown')

    do j=1,  NRING(l,RSTEP)

      do n=1, l
        write (16+l, '(I4,3x)', advance='no') RINGORD(l,j,n,RSTEP)
      enddo
      write (16+l, *)

      if (OUTRINGS) then
        do n=1, l
          IDR=RINGORD(l,j,n,RSTEP)
          do p=1, 3
            POA(n,p)=FULLPOS(IDR,p,RSTEP)
          enddo
        enddo
        call FBARY(l, j, CBARY, RSTEP)
        call BUILDR(l, CBARY)
        call CHARINT(Nom, l)
        call CHARINT(Nom1, j)
        NomS=NomSys(1:LEN_TRIM(NomSys))//'/red-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom1(2:LEN_TRIM(Nom1))//RIFX(TYPER)
        open(unit=20+l, file=NomS, action="write", status='unknown')
        write (20+l, *) l
        write (20+l, *)
        do p=1, l
          IDR=RINGORD(l,j,p,RSTEP)
          write (20+l, 626) TL(LOT(IDR)), POA(p,1), POA(p,2), POA(p,3)
        enddo
        close(20+l)
      endif

    enddo

    close(16+l)
    k=k+1

    if (NIRR(l,RSTEP) .ne. 0 .and. TYPER .lt. 5) then

      open (unit=16+l, file=IRRFILE(m), action="write", status='unknown')

      do j=1, NRING(l,RSTEP)

        PIRR=.false.
        if (mod(INDRING(l,j,RSTEP), l) .eq. 0) then
          PIRR=.true.
        elseif (NSP.eq.2 .and. LTLT.ne.0) then
          if (mod(l,2) .eq. 0) then
            if(INDRING(l,j,RSTEP) .eq. l/2) then
              PIRR=.true.
            endif
          else
            if(INDRING(l,j,RSTEP) .gt. l/2) then
              PIRR=.true.
            endif
          endif
        endif

        if (PIRR) then
          do n=1, l
            write (16+l, '(I4,3x)', advance='no') RINGORD(l,j,n,RSTEP)
          enddo
          write (16+l, *)
          if (OUTRINGS) then
            do n=1, l
              IDR=RINGORD(l,j,n,RSTEP)
              do p=1, 3
                POA(n,p)=FULLPOS(IDR,p,RSTEP)
              enddo
            enddo
            call FBARY(l, j, CBARY, RSTEP)
            call BUILDR(l, CBARY)
            call CHARINT(Nom, l)
            call CHARINT(Nom1, j)
            NomS=NomSys(1:LEN_TRIM(NomSys))//'/irr-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom1(2:LEN_TRIM(Nom1))//RIFX(TYPER)
            open(unit=21+l, file=NomS, action="write", status='unknown')
            write (21+l, *) l
            write (21+l, *)
            do p=1, l
              IDR=RINGORD(l,j,p,RSTEP)
              write (21+l, 626) TL(LOT(IDR)), POA(p,1), POA(p,2), POA(p,3)
            enddo
            close(21+l)
          endif
        endif

      enddo

      close(16+l)
      m=m+1

    endif

  endif

  if (OUTRINGS) deallocate(POA)

enddo

deallocate(RINGDFILE)
if (TYPER .lt. 5) deallocate(IRRFILE)

623 FORMAT (/,"Writting of ring's full-list for the first MD Step")
624 FORMAT (/,"Writting in ring-size rstat/liste-",i1,"/r?.dat and rstat/liste-",i1,"/ri?.dat files")
625 FORMAT (/,"Writting in ring-size rstat/liste-",i1,"/r?.dat")
626 FORMAT (a2,3(3x,f15.10))
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_RINGS_LIST ",i1," allocation of ",a15)

END SUBROUTINE WRITE_RINGS_LIST

SUBROUTINE WRITE_RMATRIX(RG)

USE PARAMETERS

INTEGER, INTENT(IN) :: RG

CHARACTER (LEN=40) :: NFILEMX

DOUBLE PRECISION :: MAMP, EAMP
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: AMP


allocate(PPNA(TAILLD,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "PPNA"
  STOP
endif

allocate(PPNAMAX(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "PPNAMAX"
  STOP
endif

allocate(PPNAMIN(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "PPNAMIN"
  STOP
endif

PPNAMIN(:,:)=0
PPNAMAX(:,:)=0
PPNA(:,:,:)=0

#ifdef MPI
do i=2, TAILLD
  do j=1, NS
    PPNAMIN(i,j)=MPI_MINPNA(i,j)
    PPNAMAX(i,j)=MPI_MAXPNA(i,j)
  enddo
  do j=2, TAILLD
    do k=1, NS
      PPNA(i,j,k)=MPI_PNA(i,j,k)
    enddo
  enddo
enddo
#else
do i=2, TAILLD
  do j=1, NS
    PPNAMIN(i,j)=MINPNA(i,j)
    PPNAMAX(i,j)=MAXPNA(i,j)
  enddo
  do j=2, TAILLD
    do k=1, NS
      PPNA(i,j,k)=PNA(i,j,k)
    enddo
  enddo
enddo
#endif

allocate(VPNA(TAILLD,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "VPNA"
  STOP
endif

allocate(RNAMAX(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "RNAMAX"
  STOP
endif

allocate(RNAMIN(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, RG, "RNAMIN"
  STOP
endif

if (NS .gt. 1) then

  allocate(EPNA(TAILLD,TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RG, "EPNA"
    STOP
  endif

  allocate(EVMAX(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RG, "EVMAX"
    STOP
  endif

  allocate(EVMIN(TAILLD), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RG, "EVMIN"
    STOP
  endif

  allocate(MTABL(NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RG, "MTABL"
    STOP
  endif

endif

do i=2, TAILLD
  do j=2, TAILLD
    if (NS .gt. 1) then
      do k=1, NS
        MTABL(k)=PPNA(i,j,k)
      enddo
      call MOYENNE(MTABL, NS, VPNA(i,j))
      call ECT_TYPE(VPNA(i,j), MTABL, NS, EPNA(i,j))
    else
      VPNA(i,j)=dble(PPNA(i,j,1))
    endif
  enddo
enddo

do i=2, TAILLD
  if (NS .gt. 1) then
    k=0
    do j=1, NS
      if (PPNA(i,i,j) .eq. 0) then
        MTABL(j)=0.0d0
      else
        k=k+1
        MTABL(j)=dble(PPNAMAX(i,j))/PPNA(i,i,j)
      endif
    enddo
    if (k .gt. 1) then
      call MOYENNE(MTABL, NS, RNAMAX(i))
      RNAMAX(i)=RNAMAX(i)*NS/k
      call ECT_TYPE_RINGS(RNAMAX(i), MTABL, NS, k, EVMAX(i))
    elseif (k .eq. 1) then
      RNAMAX(i)=RNAMAX(i)*NS
      EVMAX(i)=0.0d0
    else
      RNAMAX(i)=0.0d0
      EVMAX(i)=0.0d0 
    endif
    k=0
    do j=1, NS
      if (PPNA(i,i,j) .eq. 0) then
        MTABL(j)=0.0d0
      else
        k=k+1
        MTABL(j)=dble(PPNAMIN(i,j))/PPNA(i,i,j)
      endif
    enddo
    if (k .gt. 1) then
      call MOYENNE(MTABL, NS, RNAMIN(i))
      RNAMIN(i)=RNAMIN(i)*NS/k
      call ECT_TYPE_RINGS(RNAMIN(i), MTABL, NS, k, EVMIN(i))
    elseif (k .eq. 1) then
      RNAMIN(i)=RNAMIN(i)*NS
      EVMIN(i)=0.0d0
    else
      RNAMIN(i)=0.0d0
      EVMIN(i)=0.0d0 
    endif
  else
    if (PPNA(i,i,1) .ne. 0) then
      RNAMAX(i)=dble(PPNAMAX(i,1))/PPNA(i,i,1)
      RNAMIN(i)=dble(PPNAMIN(i,1))/PPNA(i,i,1)
    else
      RNAMAX(i)=0.0d0
      RNAMIN(i)=0.0d0
    endif
  endif
enddo

if (NS .gt. 1) deallocate(MTABL)
call CHARINT(Nom1,RG)

NFILEMX='rstat/con-matrix-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
open(unit=15, file=NFILEMX, action='write', status='unknown')

write (6, 666) NFILEMX

write (15, '(/," Connectivity matrix - Element=PN(i,j): ",/)')
write (15, '(12x)' , advance='no')
!write (6, '(12x)' , advance='no')
do k=3, TAILLD
  write (15, '(f8.1,3x)', advance='no') k/2.0
!  write (6, '(f8.1,3x)', advance='no') k/2.0
enddo
write (15, *)
!write (6,*)
write (15, *)
!write (6,*)

do k=3, TAILLD

  write (15, '(1x,f8.1,2x)', advance='no') k/2.0
!  write (6, '(1x,f8.1,2x)', advance='no') k/2.0
  do l=3, TAILLD
!    write (15, '(1x,f8.3,2x)', advance='no') dble(VPNA(k,l))/dble(NS*NA)
    write (15, '(1x,f8.3,2x)', advance='no') VPNA(k,l)/NTLT
  enddo
  write (15,*)
!  write (6,*)

enddo
write (15,*)
!write (6,*)
close(15)

if (DOAMPAT) then
  allocate(AMP(NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, RG, "AMP"
    STOP
  endif
  do i=1, NS
    AMP(i)=0
    do j=1, NTLT
      AMP(i)=AMP(i)+dble(AMPAT(j,i))
    enddo
  enddo
  if (NS .gt. 1) then
    MAMP=0.0d0
    EAMP=0.0d0
    call MOYENNE(AMP, NS, MAMP)
    call ECT_TYPE(MAMP, AMP, NS, EAMP)
  endif
endif

!write (6, 667) NFILEMX

NFILEMX='rstat/RINGS-res-'//Nom1(2:LEN_TRIM(Nom1))//'.dat'
open(unit=19, file=NFILEMX, action='write', status='unknown')

write (6, 668) NFILEMX

if (DOAMPAT) then
 if (NS .gt. 1) then
   write (19, 674) TAILLD, MAMP, EAMP
 else
   write (19, 673) TAILLD, AMP(1)
 endif
endif

if (NS .gt. 1) then
  MAMP=0.0d0
  EAMP=0.0d0
  call MOYENNE(TOTPSTEP, NS, MAMP)
  call ECT_TYPE(MAMP, TOTPSTEP, NS, EAMP)
  write (19, 677) MAMP, EAMP
else
  write (19, 676) TOTPSTEP(1)
endif

if (NS .gt. 1) then
  write (19, 678) 
else
  write (19, 671)
endif

do l=3, TAILLD

  z=dble(NS)
  if (VPNA(l,l) .ne. 0.0d0) then
    if (RNAMAX(l).gt.1 .or. RNAMIN(l).gt.1) then
      write (6, 672) l, VPNA(l,l), l, RNAMAX(l), l, RNAMIN(l)
    endif
  else
    if (RNAMAX(l).gt.1 .or. RNAMIN(l).gt.1) then
      write (6, 672) l, VPNA(l,l), l, RNAMAX(l), l, RNAMIN(l)
    endif 
  endif
  if (VPNA(l,l) .ne. 0.0d0) then
     x=RNAMAX(l)
     y=RNAMIN(l)
     if (NS .gt. 1) then
       p1=dble(EPNA(l,l))/NTLT
       p2=EVMAX(l)
       p3=EVMIN(l)
       write (19, 679) dble(l), MOYRED(l)/NA, ECTYPE(l)/NA, VPNA(l,l)/NTLT, p1, x, p2, y, p3
     else
       write (19, 670) dble(l), MOYRED(l)/NA, VPNA(l,l)/NTLT, x, y
     endif
  endif

enddo

close(19)
!write (6, 669) NFILEMX

deallocate(VPNA)
deallocate(RNAMAX)
deallocate(RNAMIN)
if (NS .gt. 1) then
  deallocate(EPNA)
  deallocate(EVMAX)
  deallocate(EVMIN)
endif

#ifdef MPI
deallocate(MPI_PNA)
deallocate(MPI_MAXPNA)
deallocate(MPI_MINPNA)
#else
deallocate(PNA)
deallocate(MAXPNA)
deallocate(MINPNA)
#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_RMATRIX ",I1," allocation of ",a15)
666 FORMAT (/,"Writting of ",A22," connectivity matrix") 
!667 FORMAT ("Connectivity matrix ",A22," successfully written")
668 FORMAT (/,"Writting of ",A19," the new R.I.N.G.S. method global output file") 
!669 FORMAT ("R.I.N.G.S. method global results file ",A19," successfully written")
670 FORMAT (f4.1,4(5x,f9.3))
671 FORMAT ("# n",11x,"Rc",12x,"PN",11x,"Pmax",10x,"Pmin")
672 FORMAT (/,"Bug PNmax/PNmin: PN(",i2,")=",f9.3,", Pmax(",i2,")=",f9.3,", Pmin(",i2,")=",f9.3,/)
673 FORMAT ("# Number of rings with n > ",i3," nodes which potentialy exist: ",f9.3)
674 FORMAT ("# Number of rings with n > ",i3," nodes which potentialy exist: ",f8.3," +/- ",f8.3)
676 FORMAT ("# Average number of rings per configuration: ",f9.3)
677 FORMAT ("# Average number of rings per configuration: ",f9.3," +/- ",f9.3)
678 FORMAT ("# n",10x,"Rc",8x,"+/-",10x,"Pn",8x,"+/-",9x,"Pmax",7x,"+/-",9x,"Pmin",7x,"+/-")
679 FORMAT (f4.1,4(4x,f9.3,1x,f9.3))

END SUBROUTINE WRITE_RMATRIX
