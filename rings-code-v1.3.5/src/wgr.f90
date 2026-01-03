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
! g(r)/G(r) output routine
!

SUBROUTINE WRITE_GR(IDG)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: IDG
INTEGER :: idgr
CHARACTER (LEN=5), DIMENSION(2) :: DGR=(/"gr   ","grfft"/)

if (IDG .eq. 1) then
  call SYSTEM('mkdir -p gr/gr-p')
  call SYSTEM('mkdir -p gr/Gr-p')
else
  call SYSTEM('mkdir -p grfft/gr-p')
  call SYSTEM('mkdir -p grfft/Gr-p')
endif

do idgr=1, 2

  if (idgr .eq. 1) then
    NDGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr.dat"
    NAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr.agr"
    NDGRTOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/grtot.dat"
    NAGRTOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/grtot.agr"
  else
    NDGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr.dat"
    NAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr.agr"
    NDGRTOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Grtot.dat"
    NAGRTOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Grtot.agr"
  endif
  write (6, 614) NDGR, NDGRTOT
  write (6, 615) NAGR, NAGRTOT

  open (unit=12, file=NDGR, action="write", status='unknown')
  open (unit=14, file=NDGRTOT, action="write", status='unknown')
  open (unit=15, file=NAGR, action="write", status='unknown')
  open (unit=16, file=NAGRTOT, action="write", status='unknown')

  do i=0, 1

    write (15+i, 621) 
    write (15+i, 628) xaxis
    write (15+i, 629) xaxis
    write (15+i, 630) xaxis
    write (15+i, 631) xaxis
    write (15+i, 632) xaxis
    if (idgr .eq. 1) then
      if (i .eq. 0) write (15+i, 624)
      if (i .eq. 1) write (15+i, 626)
    else
      if (i .eq. 0) write (15+i, 524)
      if (i .eq. 1) write (15+i, 526)
    endif
    write (15+i, 628) yaxis
    write (15+i, 629) yaxis
    write (15+i, 630) yaxis
    write (15+i, 631) yaxis
    write (15+i, 632) yaxis
    write (15+i, 633)
    write (15+i, 634)

    if (i .eq. 0)then
      m=0
      do j=1, NSP
        do k=1, NSP
          TEXT=""
          call CHARINT(Nom, m)
          if (idgr .eq. 1) then
            TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""g(r)["
          else
            TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""G(r)["
          endif
          TEXT=TEXT(1:LEN_TRIM(TEXT))//TL(j)(1:LEN_TRIM(TL(j)))//","//TL(k)(1:LEN_TRIM(TL(k)))//"]"""
          write (15, '(a32)') TEXT
          TEXT=""
          m=m+1
          call CHARINT(Nom, m)
          TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""dn(r)["
          TEXT=TEXT(1:LEN_TRIM(TEXT))//TL(j)(1:LEN_TRIM(TL(j)))//","//TL(k)(1:LEN_TRIM(TL(k)))//"]"""
          write (15, '(a32)') TEXT
          m=m+1
        enddo
      enddo
    else
      if (idgr .eq. 1) then
        write (15+i, 637)
      else
        write (15+i, 537)
      endif
      write (15+i, 638)
      write (15+i, 639)
    endif
  enddo

  m=0
  do k=1, NSP                                 
    do l=1,NSP
      call CHARINT(Nom,m)
      write (15, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
      write (15, 639)
      if (idgr .eq. 1) then
        do j=1, NUMBER_OF_DELTA_R
          write (15, 627) (j-0.5)*DELTA, Gr_ij(j,k,l)
        enddo
      else
        do j=1, NUMBER_OF_DELTA_R
          write (15, 627) (j-0.5)*DELTA, Ggr_ij(j,k,l)
        enddo
      endif
      m=m+1
      write (15, *) "@target G0.S", Nom(2:LEN_TRIM(Nom))
      write (15, 639)
      do j=1, NUMBER_OF_DELTA_R
        write (15, 627) (j-0.5)*DELTA, Dn_ij(j,k,l)
      enddo
      m=m+1
    enddo
  enddo

  write (12, '("# r/g(r)/dn[At1,At2]:",6x)', advance='no')
  do k=1, NSP
  do l=1, NSP
    write (12, '("g(r)[",a2,",",a2,"]",12x,"dn(r)",12x)', ADVANCE='no') TL(k)(1:LEN_TRIM(TL(k))), TL(l)(1:LEN_TRIM(TL(l)))
  enddo
  enddo
  write (12, *)

  if (IDG .eq. 1) then
    if (idgr.eq.1) then
      write (14, '("# r    /    g(r) totale ")')
    else
      write (14, '("# r    /    G(r) totale ")')
    endif
  endif
  do j=1, NUMBER_OF_DELTA_R
        
    write (12, 616, ADVANCE='NO') (j-0.5)*DELTA
    if (IDG .eq. 1) then
      if (idgr .eq. 1) then
        write (14, 627) (j-0.5)*DELTA, Gr_TOT(j)
        write (16, 627) (j-0.5)*DELTA, Gr_TOT(j)
      else
        write (14, 627) (j-0.5)*DELTA, Ggr_TOT(j)
        write (16, 627) (j-0.5)*DELTA, Ggr_TOT(j)
      endif
    endif
            
    do k=1, NSP
      do l=1, NSP
        if (k .eq. NSP .AND.l .eq. NSP ) then
          if (idgr .eq. 1) then
            write (12, 617) Gr_ij(j,k,l), Dn_ij(j,k,l)
          else
            write (12, 617) Ggr_ij(j,k,l), Dn_ij(j,k,l)
          endif
        else
          if (idgr .eq. 1) then
            write (12, 617, ADVANCE='NO') Gr_ij(j,k,l), Dn_ij(j,k,l)
          else
            write (12, 617, ADVANCE='NO') Ggr_ij(j,k,l), Dn_ij(j,k,l)
          endif
        endif
      enddo
    enddo
  enddo
       
  close (12)
  close (14)
  close (15)
  close (16)

  allocate(LDG(NSP**2), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "LDG"
    STOP
  endif
  allocate(LAGR(NSP**2), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "LAGR"
    STOP
  endif

  l=1
  do i=1, NSP
    do j=1, NSP
      if (idgr .eq. 1) then
        LDG(l)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/gr-p/gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
        LAGR(l)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/gr-p/gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.agr'
        l= l+1
      else
        LDG(l)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/Gr-p/Gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
        LAGR(l)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/Gr-p/Gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.agr'
        l= l+1
      endif
    enddo
  enddo

  m=0
!do i=1, NS

!  write (11, 606) i
  do k=1, NSP

    do l=1,NSP

      m=m+1
      if (m .eq. 1) then
        write (6, 619) LDG(m), LAGR(m)
      else
        write (6, 620) LDG(m), LAGR(m)
      endif

!      write (11, 621) TL(k), TL(l)
!      write (11, 622)
      open(unit=m+13, file=LDG(m), action="write", status='unknown')
      open(unit=m+100, file=LAGR(m), action="write", status='unknown')

      write (m+100, 621) 
      write (m+100, 628) xaxis
      write (m+100, 629) xaxis
      write (m+100, 630) xaxis
      write (m+100, 631) xaxis
      write (m+100, 632) xaxis
      if (idgr .eq. 1) then
        write (m+100, *) "@    yaxis  label ""g\sij\N(r)[",TL(k)(1:LEN_TRIM(TL(k))),",",TL(l)(1:LEN_TRIM(TL(l))),"]"""
      else
        write (m+100, *) "@    yaxis  label ""G\sij\N(r)[",TL(k)(1:LEN_TRIM(TL(k))),",",TL(l)(1:LEN_TRIM(TL(l))),"]"""
      endif
      write (m+100, 628) yaxis
      write (m+100, 629) yaxis
      write (m+100, 630) yaxis
      write (m+100, 631) yaxis
      write (m+100, 632) yaxis
      write (m+100, 633) 
      write (m+100, 634)
      if (idgr .eq. 1) then
        write (m+100, 635) 0, TL(k), TL(l)
      else
        write (m+100, 535) 0, TL(k), TL(l)
      endif
      write (m+100, 638)
      write (m+100, 639)
      if (idgr .eq. 1) then
        write (m+13, 622) TL(k)(1:LEN_TRIM(TL(k))), TL(l)(1:LEN_TRIM(TL(l)))
        do j=1, NUMBER_OF_DELTA_R
!          write (11, 623) (j-0.5)*DELTA, Gr_ij(j,k,l), Dn_ij(j,k,l)
          write (m+13, 623) (j-0.5)*DELTA, Gr_ij(j,k,l), Dn_ij(j,k,l)
          write (m+100, 623) (j-0.5)*DELTA, Gr_ij(j,k,l), Dn_ij(j,k,l)
        enddo
      else
        write (m+13, 522) TL(k)(1:LEN_TRIM(TL(k))), TL(l)(1:LEN_TRIM(TL(l)))
        do j=1, NUMBER_OF_DELTA_R
!          write (11, 623) (j-0.5)*DELTA, Ggr_ij(j,k,l), Dn_ij(j,k,l)
          write (m+13, 623) (j-0.5)*DELTA, Ggr_ij(j,k,l), Dn_ij(j,k,l)
          write (m+100, 623) (j-0.5)*DELTA, Ggr_ij(j,k,l), Dn_ij(j,k,l)
        enddo
      endif
!      write (11, 614)
      close(m+13)
      close(m+100)

    enddo

  enddo

  deallocate(LAGR)
  deallocate(LDG)

!  enddo

enddo

if (NSP .eq. 2) then

  allocate(LDG(3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "LDG BT"
    STOP
  endif
  allocate(LAGR(3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "LAGR BT"
    STOP
  endif

  if (IDG .eq. 1) then
    call SYSTEM("mkdir -p gr/gr-bt")
  else
    call SYSTEM("mkdir -p grfft/gr-bt")
  endif
  do i=1, 3
    LDG(i)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/gr-bt/gr-'//BT(i)//'.dat'
    LAGR(i)=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/gr-bt/gr-'//BT(i)//'.agr'
  enddo

  open (unit=12, file=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/all-gr-bt.agr', action="write", status='unknown')
  open (unit=10, file=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//'/all-gr-bt.dat', action="write", status='unknown')

  write (12, 621) 
  write (12, 628) xaxis
  write (12, 629) xaxis
  write (12, 630) xaxis
  write (12, 631) xaxis
  write (12, 632) xaxis
  write (12, *) "@    yaxis  label "" Bathia-Thornton g(r)"""
  write (12, 628) yaxis
  write (12, 629) yaxis
  write (12, 630) yaxis
  write (12, 631) yaxis
  write (12, 632) yaxis
  write (12, 633) 
  write (12, 634)

  do k=1, 3

    if (k .eq. 1) then
      write (6, 619) LDG(k), LAGR(k)
    else
      write (6, 620) LDG(k), LAGR(k)
    endif

    open(unit=k+13, file=LDG(k), action="write", status='unknown')
    open(unit=k+100, file=LAGR(k), action="write", status='unknown')

    write (k+100, 621) 
    write (k+100, 628) xaxis
    write (k+100, 629) xaxis
    write (k+100, 630) xaxis
    write (k+100, 631) xaxis
    write (k+100, 632) xaxis
    write (k+100, *) "@    yaxis  label ""g\s"//BT(k)//"\N(r)"""
    write (k+100, 628) yaxis
    write (k+100, 629) yaxis
    write (k+100, 630) yaxis
    write (k+100, 631) yaxis
    write (k+100, 632) yaxis
    write (k+100, 633) 
    write (k+100, 634)
    write (k+100, 646) 0, BT(k)
    write (k+100, 638)
    write (k+100, 639)
    write (k+13, 640) BT(k)
    write (12, 646) k-1, BT(k)
    write (12, 638)
    write (12, 639)


    do j=1, NUMBER_OF_DELTA_R
      write (k+13, 627) (j-0.5)*DELTA, BTij(j,k)
      write (k+100, 627) (j-0.5)*DELTA, BTij(j,k)
      write (10, 627) (j-0.5)*DELTA, BTij(j,k)
      write (12, 627) (j-0.5)*DELTA, BTij(j,k)
    enddo
    write (10, *)

    close(k+13)
    close(k+100)

  enddo

  close(10)
  close(12)
  deallocate(BTij)
  deallocate(LAGR)
  deallocate(LDG)

endif

if (NS.gt.1 .and. EVOLOUT .and. IDG.eq.1) then

  l=NSP*(NSP+1)/2
  allocate(E_GR(l), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "E_GR"
    STOP
  endif
  allocate(E_DN(l), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "E_DN"
    STOP
  endif

  l=0
  do i=1, NSP-1
    do j=i+1, NSP
      l=l+1
      E_GR(l)='gr/Evol-gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
      E_DN(l)='gr/Evol-dn-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
    enddo
  enddo
  do i=1, NSP
    l=l+1
    E_GR(l)='gr/Evol-gr-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(i)(1:LEN_TRIM(TL(i)))//'.dat'
    E_DN(l)='gr/Evol-dn-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(i)(1:LEN_TRIM(TL(i)))//'.dat'
  enddo
  m=1
  do i=1, NSP-1
    do j=i+1, NSP
      if (m .eq. 1) then
        write (6, 642) E_GR(m)
        write (6, 643) E_DN(m)
      else
        write (6, 643) E_GR(m)
        write (6, 643) E_DN(m)
      endif
      open(unit=17, file=E_GR(m), action="write", status='unknown')
      open(unit=18, file=E_DN(m), action="write", status='unknown')
      do l=1, NS
        do k=1, NUMBER_OF_DELTA_R
          write (17, 623) l*NSBG*DELTA_T/1000, (k-0.5)*DELTA, Gij(k,i,j,l)
          write (18, 623) l*NSBG*DELTA_T/1000, (k-0.5)*DELTA, Dn(k,i,j,l)
        enddo
      enddo
      close(17)
      close(18)
      m=m+1
    enddo
  enddo
  do i=1, NSP
    write (6, 643) E_GR(m)
    write (6, 643) E_DN(m)
    open(unit=17, file=E_GR(m), action="write", status='unknown')
    open(unit=18, file=E_DN(m), action="write", status='unknown')
    do l=1, NS
      do k=1, NUMBER_OF_DELTA_R
        write (17, 623) l*NSBG*DELTA_T/1000, (k-0.5)*DELTA, Gij(k,i,i,l)
        write (18, 623) l*NSBG*DELTA_T/1000, (k-0.5)*DELTA, Dn(k,i,i,l)
      enddo
    enddo
    close(17)
    close(18)
    m=m+1
  enddo
  deallocate(E_GR)
  deallocate(E_DN)

  m=1
  do i=1, NSP-1
    do j=i+1, NSP
      Nom1=''
      Nom1='r[A]'
      Nom2=''
      Nom2='t[ps]'
      Nom3=''
      Nom3='gr'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))
      Nom4=''
      Nom4='g(r)['//TL(i)(1:LEN_TRIM(TL(i)))//','//TL(j)(1:LEN_TRIM(TL(j)))//']'
      if (m .eq. 1) then
        write (6, 647) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
      else
        write (6, 648) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
      endif
      allocate(DXTAB(NS,NUMBER_OF_DELTA_R), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 001) t_p, "DXTAB"
        STOP
      endif
      do l=1, NS
        do k=1, NUMBER_OF_DELTA_R
          DXTAB(l,k)=Gij(k,i,j,l)
        enddo
      enddo
      call DRAWDX(NUMBER_OF_DELTA_R, DELTA, 0.0d0, Nom1, Nom2, Nom3, Nom4)
      deallocate(DXTAB)
      m=m+1
    enddo
  enddo
  do i=1, NSP
    Nom1=''
    Nom1='r[A]'
    Nom2=''
    Nom2='t[ps]'
    Nom3=''
    Nom3='gr'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(i)(1:LEN_TRIM(TL(i)))
    Nom4=''
    Nom4='g(r)['//TL(i)(1:LEN_TRIM(TL(i)))//','//TL(i)(1:LEN_TRIM(TL(i)))//']'
    write (6, 648) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
    allocate(DXTAB(NS,NUMBER_OF_DELTA_R), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 001) t_p, "DXTAB"
      STOP
    endif
    do l=1, NS
      do k=1, NUMBER_OF_DELTA_R
        DXTAB(l,k)=Gij(k,i,i,l)
      enddo
    enddo
    call DRAWDX(NUMBER_OF_DELTA_R, DELTA, 0.0d0, Nom1, Nom2, Nom3, Nom4)
    deallocate(DXTAB)
    m=m+1
  enddo

  write (6, 644) "gr/Evol-gr-simul.dat"
  open(unit=15, file='gr/Evol-gr-simul.dat', action="write", status='unknown')

  do l=1, NS
    do k=1, NUMBER_OF_DELTA_R
      write (15, 623) l*NSBG*DELTA_T/1000, (k-0.5)*DELTA, TOT_Gr(k,l)
    enddo
  enddo

  close(15)

  Nom1=''
  Nom1='r[A]'
  Nom2=''
  Nom2='t[ps]'
  Nom3=''
  Nom3='gr-simul'
  Nom4=''
  Nom4='g(r)[tot]'
  write (6, 647) 'dx/evol/gr-simul/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
  allocate(DXTAB(NS,NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "DXTAB"
    STOP
  endif
  do l=1, NS
    do k=1, NUMBER_OF_DELTA_R
      DXTAB(l, k)=TOT_Gr(k,l)
    enddo
  enddo
  call DRAWDX(NUMBER_OF_DELTA_R, DELTA, 0.0d0, Nom1, Nom2, Nom3, Nom4)
  deallocate(DXTAB)

endif

do idgr=1, 2

  if (idgr .eq. 1) then
    NDGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr-neutrons.dat"
    NAGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr-neutrons.agr"
#ifdef OSX
    NDGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-neutron.dat"
    NAGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-neutron.agr"
#else
    NDGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-neutrons.dat"
    NAGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-neutrons.agr"
#endif

    TRDAT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Tr-neutrons.dat"
    TRAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Tr-neutrons.agr"
    DRDAT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Dr-neutrons.dat"
    DRAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Dr-neutrons.agr"
  else
    NDGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr-xrays.dat"
    NAGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/gr-xrays.agr"
#ifdef OSX
    NDGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-xray.dat"
    NAGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-xray.agr"
#else
    NDGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-xrays.dat"
    NAGGR_TOT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Gr-xrays.agr"
#endif
    TRDAT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Tr-xrays.dat"
    TRAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Tr-xrays.agr"
    DRDAT=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Dr-xrays.dat"
    DRAGR=DGR(IDG)(1:LEN_TRIM(DGR(IDG)))//"/Dr-xrays.agr"
  endif
  open(unit=14, file=NDGR_TOT, action="write", status='unknown')
  open(unit=15, file=NAGR_TOT, action="write", status='unknown')
  open(unit=16, file=NDGGR_TOT, action="write", status='unknown')
  open(unit=17, file=NAGGR_TOT, action="write", status='unknown')
  open(unit=18, file=TRDAT, action="write", status='unknown')
  open(unit=19, file=TRAGR, action="write", status='unknown')
  open(unit=20, file=DRDAT, action="write", status='unknown')
  open(unit=21, file=DRAGR, action="write", status='unknown')

  write (6, 677) NDGR_TOT, NAGR_TOT
  write (6, 688) NDGGR_TOT, NAGGR_TOT
  write (6, 688) TRDAT, TRAGR
  write (6, 688) DRDAT, DRAGR

  do i=0, 6, 2
 
    write (15+i, 621)
    write (15+i, 628) xaxis
    write (15+i, 629) xaxis
    write (15+i, 630) xaxis
    write (15+i, 631) xaxis
    write (15+i, 632) xaxis
    if (idgr .eq. 1) then
      if (i .eq. 0) write (15+i, 241)
      if (i .eq. 2) write (15+i, 441)
      if (i .eq. 4) write (15+i, 641)
      if (i .eq. 6) write (15+i, 841)
    else
      if (i .eq. 0) write (15+i, 341)
      if (i .eq. 2) write (15+i, 541)
      if (i .eq. 4) write (15+i, 741)
      if (i .eq. 6) write (15+i, 941)
    endif
    write (15+i, 628) yaxis
    write (15+i, 629) yaxis
    write (15+i, 630) yaxis
    write (15+i, 631) yaxis
    write (15+i, 632) yaxis
    write (15+i, 633) 
    write (15+i, 634)
    if (idgr .eq. 1) then
      if (i .eq. 0) write (15+i, 257)
      if (i .eq. 2) write (15+i, 457)
      if (i .eq. 4) write (15+i, 657)
      if (i .eq. 6) write (15+i, 857)
    else
      if (i .eq. 0) write (15+i, 357)
      if (i .eq. 2) write (15+i, 557)
      if (i .eq. 4) write (15+i, 757)
      if (i .eq. 6) write (15+i, 957)
    endif
    write (15+i, 638)
    write (15+i, 639)

    if (i .eq. 0) then 
      if (idgr .eq. 1) then
        write (14+i, '("# g(r) from neutrons diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, GrTOT(k)
          write (15+i, 627)(k-0.5)*DELTA, GrTOT(k)
        enddo
      else
        write (14+i, '("# g(r) from X-rays diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, XGrTOT(k)
          write (15+i, 627)(k-0.5)*DELTA, XGrTOT(k)
        enddo
      endif
    elseif (i .eq. 2) then
      if (idgr .eq. 1) then
        write (14+i, '("# G(r) from neutrons diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, GgrTOT(k)
          write (15+i, 627)(k-0.5)*DELTA, GgrTOT(k)
        enddo
      else
        write (14+i, '("# G(r) from X-rays diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, XGgrTOT(k)
          write (15+i, 627)(k-0.5)*DELTA, XGgrTOT(k)
        enddo
      endif
    else if ( i .eq. 4) then
      if (idgr .eq. 1) then
        write (14+i, '("# T(r) from neutrons diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, Trn(k)
          write (15+i, 627)(k-0.5)*DELTA, Trn(k)
        enddo
      else
        write (14+i, '("# T(r) from X-rays diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, Trx(k)
          write (15+i, 627)(k-0.5)*DELTA, Trx(k)
        enddo
      endif
    else
      if (idgr .eq. 1) then
        write (14+i, '("# D(r) from neutrons diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, Drn(k)
          write (15+i, 627)(k-0.5)*DELTA, Drn(k)
        enddo
      else
        write (14+i, '("# D(r) from X-rays diffraction")')
        do k=1, NUMBER_OF_DELTA_R
          write (14+i, 627)(k-0.5)*DELTA, Drx(k)
          write (15+i, 627)(k-0.5)*DELTA, Drx(k)
        enddo
      endif
    endif

    close (14+i)
    close (15+i)

  enddo
enddo

if (IDG.eq.1 .and. NS.gt.1 .and. EVOLOUT) then

  write (6, 670) "gr/Evol-gr-neutrons.dat", "gr/Evol-gr-xrays.dat"
  open(unit=14, file='gr/Evol-gr-neutrons.dat', action='write', status='unknown')
  open(unit=15, file='gr/Evol-gr-xrays.dat', action='write', status='unknown')
  do j=1, NS
    do i=1, NUMBER_OF_DELTA_R
      write (14, 672) j*NSBG*DELTA_T/1000, (i-0.5)*DELTA, GrTOTtn(j,i)
      write (15, 672) j*NSBG*DELTA_T/1000, (i-0.5)*DELTA, GrTOTtx(j,i)
    enddo
  enddo
  close(14)
  close(15)

  Nom1=''
  Nom1='r[A]'
  Nom2=''
  Nom2='t[ps]'
  Nom3=''
  Nom3='gr-neutrons'
  Nom4=''
  Nom4='g(r)'
  write (6, 690) 'dx/evol/gr-neutrons/gr-neutrons.dx'
  allocate(DXTAB(NS,NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "DXTAB"
    STOP
  endif
  do i=1, NS
    do j=1, NUMBER_OF_DELTA_R
      DXTAB(i,j)=GrTOTtn(i,j)
    enddo
  enddo
  call DRAWDX(NUMBER_OF_DELTA_R, DELTA, 0.0d0, Nom1, Nom2, Nom3, Nom4)
  deallocate(DXTAB)
  Nom3=''
  Nom3='gr-xrays'
  write (6, 690) 'dx/evol/gr-xrays/gr-xrays.dx'
  allocate(DXTAB(NS,NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "DXTAB"
    STOP
  endif
  do i=1, NS
    do j=1, NUMBER_OF_DELTA_R
      DXTAB(i,j)=GrTOTtx(i,j)
    enddo
  enddo
  call DRAWDX(NUMBER_OF_DELTA_R, DELTA, 0.0d0, Nom1, Nom2, Nom3, Nom4)
  deallocate(DXTAB)

  if (.not. CALC_SQ) then
    deallocate(GrTOTtn)
    deallocate(GrTOTtx)
  endif

endif

deallocate(Trn)
deallocate(Drn)
deallocate(Trx)
deallocate(Drx)
deallocate(GgrTOT)
deallocate(XGgrTOT)

write (6, 645)

deallocate(Dn_ij)
if (IDG .eq. 1) then
  deallocate(Dn)
  deallocate(TOT_Gr)
  deallocate(Gr_TOT)
  deallocate(Ggr_TOT)
endif

522 FORMAT ("# r/G(r)/dn[At1,At2]:",6x,"G(r)[",a2,",",a2,"]",12x,"dn(r)",12x)
524 FORMAT ("@    yaxis  label ""G\sij\N(r) partielles""")
526 FORMAT ("@    yaxis  label ""G(r) totale""")
535 FORMAT ("@    s",I1," legend  ""G\sij\N(r)[",A2,",",A2,"]""")
537 FORMAT ("@    s0 legend  ""G(r) totale""")
614 FORMAT (/,"Writting of Xmgrace files and data files: ",A12,", ",A15)
615 FORMAT (42x,A12,", ",A15)
616 FORMAT (5x,f10.6,3x)
617 FORMAT (2(5x,f15.10))
619 FORMAT (/,"Writting of Xmgrace data files: ",A23," and ",A23)
620 FORMAT (32x,A23," and ",A23)
621 FORMAT ("@    xaxis  label ""r[\cE\C]""")
622 FORMAT ("# r/g(r)/dn[At1,At2]:",6x,"g(r)[",a2,",",a2,"]",12x,"dn(r)",12x)
623 FORMAT (f15.3,3x,f15.10,3x,f15.10)
624 FORMAT ("@    yaxis  label ""g\sij\N(r) partielles""")
626 FORMAT ("@    yaxis  label ""g(r) totale""")
627 FORMAT (f10.6,5x,f20.10)
628 FORMAT ("@    ",A5,"  tick on")
629 FORMAT ("@    ",A5,"  tick major size 0.500000")
630 FORMAT ("@    ",A5,"  tick minor size 0.250000")
631 FORMAT ("@    ",A5,"  ticklabel on")
632 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
633 FORMAT ("@    legend on")
634 FORMAT ("@    legend box linestyle 0")
635 FORMAT ("@    s",I1," legend  ""g\sij\N(r)[",A2,",",A2,"]""")
637 FORMAT ("@    s0 legend  ""g(r) totale""")
638 FORMAT ("@target G0.S0")
639 FORMAT ("@type xy")
640 FORMAT ("#    r         g(r)",A2)
642 FORMAT (/,"Writting of data files: ",A23)
643 FORMAT (24x,A23)
644 FORMAT (/,"Writting of data file: ",A23)
645 FORMAT (/,"All g(r) files have been succesfully written")
646 FORMAT ("@    s",I1," legend  ""g\s",A2,"\N(r)""")
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_GR allocation of ",a15)
647 FORMAT (/,"Writting of OpenDX file(s): ",A30)
648 FORMAT (28x,A30)
677 FORMAT (/,"Writting of Xmgrace data files: ",A21," and ",A21)
688 FORMAT (32x,A21," and ",A21)
257 FORMAT ("@    s0 legend  ""g(r) neutrons""")
357 FORMAT ("@    s0 legend  ""g(r) X-rays""")
457 FORMAT ("@    s0 legend  ""G(r) neutrons""")
557 FORMAT ("@    s0 legend  ""G(r) X-rays""")
657 FORMAT ("@    s0 legend  ""T(r) neutrons""")
757 FORMAT ("@    s0 legend  ""T(r) X-rays""")
857 FORMAT ("@    s0 legend  ""D(r) neutrons""")
957 FORMAT ("@    s0 legend  ""D(r) X-rays""")
241 FORMAT ("@    yaxis  label ""g(r) neutrons""")
341 FORMAT ("@    yaxis  label ""g(r) X-rays""")
441 FORMAT ("@    yaxis  label ""G(r) neutrons""")
541 FORMAT ("@    yaxis  label ""G(r) X-rays""")
641 FORMAT ("@    yaxis  label ""T(r) neutrons""")
741 FORMAT ("@    yaxis  label ""T(r) X-rays""")
841 FORMAT ("@    yaxis  label ""D(r) neutrons""")
941 FORMAT ("@    yaxis  label ""D(r) X-rays""")
672 FORMAT (f15.3,3x,f15.10,3x,f15.10)
670 FORMAT (/,"Writting of data files: ",A23," and ",A20)
690 FORMAT (/,"Writting of OpenDX file(s): ",A34)

END SUBROUTINE WRITE_GR
