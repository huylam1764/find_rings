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
! Xrays and Neutrons output routine
!

SUBROUTINE WRITE_SQ(NOMSQ)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: NOMSQ
INTEGER :: idsq

  if (NOMSQ .eq. 1) then
    call SYSTEM('mkdir -p sq/al-p')
    call SYSTEM('mkdir -p sq/fz-p')
    if (NSP .eq. 2) call SYSTEM('mkdir -p sq/bt-p')
  else
    call SYSTEM('mkdir -p sk/al-p')
    call SYSTEM('mkdir -p sk/al-pl')
    call SYSTEM('mkdir -p sk/fz-p')
    if (NSP .eq. 2) call SYSTEM('mkdir -p sk/bt-p')
  endif

  do idsq=1, 2
    
    if (NOMSQ .eq. 1) then
      write (6, 623) NAS(idsq), NDS(idsq)
      open (unit=15, file=NAS(idsq), action="write", status='unknown')
      open (unit=16, file=NDS(idsq), action="write", status='unknown')
      l=0
    else
      write (6, 623) NAS(2+idsq), NDS(2+idsq)
      write (6, 624) NSD(idsq), NSS(idsq)
      open (unit=15, file=NAS(2+idsq), action="write", status='unknown')
      open (unit=16, file=NDS(2+idsq), action="write", status='unknown')
      open (unit=17, file=NSD(idsq), action="write", status='unknown')
      open (unit=18, file=NSS(idsq), action="write", status='unknown')
      l=2
    endif

    do i=0, l, 2
      write (15+i, 643)
      write (15+i, 650) xaxis
      write (15+i, 651) xaxis
      write (15+i, 652) xaxis
      write (15+i, 653) xaxis
      write (15+i, 654) xaxis
      if (idsq .eq. 1) write (15+i, 644)
      if (idsq .eq. 2) write (15+i, 645)
      write (15+i, 650) yaxis
      write (15+i, 651) yaxis
      write (15+i, 652) yaxis
      write (15+i, 653) yaxis
      write (15+i, 654) yaxis
      write (15+i, 655) 
      write (15+i, 656)
      if (idsq .eq. 1) write (15+i, 660)
      if (idsq .eq. 2) write (15+i, 635)
      write (15+i, 658)0
      write (15+i, 659)
    enddo

    if (NOMSQ .eq. 1) then
      if (idsq .eq. 1) then
        write (16, '("#  q,  S(q) neutrons")')
        do i=1, NUMBER_OF_Q_POINTS
          write (16, 638) Q_POINT(i), S(i)
          write (15, 638) Q_POINT(i), S(i)
        enddo
      else
        write (16, '("#  q,  S(q) X-rays")')
        do i=1, NUMBER_OF_Q_POINTS
          write (16, 638) Q_POINT(i), XS(i)
          write (15, 638) Q_POINT(i), XS(i)
        enddo
      endif
      close(15)
      close(16)
    else
      if (idsq .eq. 1) then
        write (18, '("#  q,  S(q) neutrons")') 
        do i=1, NUMBER_OF_Q_POINTS
          if (Ss(i) .ne. -999999.0) then
            write (17, 638) Q_POINT(i), S(i)
            write (18, 638) Q_POINT(i), S(i)
            write (15, 638) Q_POINT(i), Ss(i)
            write (16, 638) Q_POINT(i), Ss(i)
          endif
        enddo
      else
        write (18, '("#  q,  S(q) X-rays")')
        do i=1, NUMBER_OF_Q_POINTS
          if (XSs(i) .ne. -999999.0) then
            write (17, 638) Q_POINT(i), XS(i)
            write (18, 638) Q_POINT(i), XS(i)
            write (15, 638) Q_POINT(i), XSs(i)
            write (16, 638) Q_POINT(i), XSs(i)
          endif
        enddo
      endif
      close(15)
      close(16)
      close (17)
      close (18)
    endif
  enddo


  if (NOMSQ .eq. 1) then
    open(unit=l+23, file='sq/all-al-p.dat', action="write", status='unknown')
    open(unit=l+24, file='sq/all-al-p.agr', action="write", status='unknown')
    open(unit=l+25, file='sq/all-fz-p.dat', action="write", status='unknown')
    open(unit=l+26, file='sq/all-fz-p.agr', action="write", status='unknown')
    if (NSP .eq. 2) then
      open(unit=l+27, file='sq/all-bt-p.dat', action="write", status='unknown')
      open(unit=l+28, file='sq/all-bt-p.agr', action="write", status='unknown')
    endif
  else
    open(unit=l+23, file='sk/all-al-p.dat', action="write", status='unknown')
    open(unit=l+24, file='sk/all-al-p.agr', action="write", status='unknown')
    open(unit=l+25, file='sk/all-fz-p.dat', action="write", status='unknown')
    open(unit=l+26, file='sk/all-fz-p.agr', action="write", status='unknown')
    if (NSP .eq. 2) then
      open(unit=l+27, file='sk/all-bt-p.dat', action="write", status='unknown')
      open(unit=l+28, file='sk/all-bt-p.agr', action="write", status='unknown')
    endif
  endif

  m=3
  if (NSP .eq. 2) m=5

  do k=1, m, 2

    write (l+23+k, 643)
    write (l+23+k, 650) xaxis
    write (l+23+k, 651) xaxis
    write (l+23+k, 652) xaxis
    write (l+23+k, 653) xaxis
    write (l+23+k, 654) xaxis
    if (k .eq. 1) write (l+23+k, 681)
    if (k .eq. 3) write (l+23+k, 682)
    if (k .eq. 5) write (l+23+k, 683)
    write (l+23+k, 650) yaxis
    write (l+23+k, 651) yaxis
    write (l+23+k, 652) yaxis
    write (l+23+k, 653) yaxis
    write (l+23+k, 654) yaxis
    write (l+23+k, 655) 
    write (l+23+k, 656)
    m=0
    do i=1, NSP
      TEXT=""
      call CHARINT(Nom, m)
      if (k .eq. 1) then
        TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S\sij\N(q)["//TL(i)(1:LEN_TRIM(TL(i)))
        TEXT=TEXT(1:LEN_TRIM(TEXT))//","//TL(i)(1:LEN_TRIM(TL(i)))//"] Ashcroft-Langreth"""
        write (l+24, '(a55)') TEXT
      elseif (k .eq. 3) then
        TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S\sij\N(q)["//TL(i)(1:LEN_TRIM(TL(i)))
        TEXT=TEXT(1:LEN_TRIM(TEXT))//","//TL(i)(1:LEN_TRIM(TL(i)))//"] Faber-Ziman"""
        write (l+26, '(a55)') TEXT
      endif
      m=m+1
    enddo
    do i=1, NSP-1
    do j=i+1, NSP
      TEXT=""
      call CHARINT(Nom, m)
      if (k .eq. 1) then
        TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S\sij\N(q)["//TL(i)(1:LEN_TRIM(TL(i)))
        TEXT=TEXT(1:LEN_TRIM(TEXT))//","//TL(j)(1:LEN_TRIM(TL(j)))//"] Ashcroft-Langreth"""
        write (l+24, '(a55)') TEXT
      elseif (k .eq. 3) then
        TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S\sij\N(q)["//TL(i)(1:LEN_TRIM(TL(i)))
        TEXT=TEXT(1:LEN_TRIM(TEXT))//","//TL(j)(1:LEN_TRIM(TL(j)))//"] Faber-Ziman"""
        write (l+26, '(a55)') TEXT
      endif
      m=m+1
    enddo
    enddo
    if (k .eq. 5) then
    do m=1, 4
      TEXT=""
      call CHARINT(NOM, m-1)
      TEXT="@    s"//Nom(2:LEN_TRIM(Nom))//" legend  ""S\s"//BT(m)//"\N Bathia-Thornton"""
      write (l+28, '(a50)') TEXT
    enddo
    endif

    if (k .lt. 5) then

      n=0
      do i=1, NSP
        call CHARINT(Nom, n)
        NOM="@target G0.S"//Nom(2:LEN_TRIM(Nom))
        write (l+23+k, 659)
        if (k .eq. 1) then
          write (l+24, '(a15)') Nom
          do o=1, NUMBER_OF_Q_POINTS
            if (Sij(o,i,i) .ne. -999999.0) write (l+24, 628) Q_POINT(o), Sij(o,i,i)
          enddo
        elseif (k .eq. 3) then
          do o=1, NUMBER_OF_Q_POINTS
            if (FZSij(o,i,i) .ne. -999999.0) write (l+26, 628) Q_POINT(o), FZSij(o,i,i)
          enddo
        endif
        n=n+1
      enddo
      do i=1, NSP-1
      do j=1+1, NSP
        call CHARINT(Nom, n)
        NOM="@target G0.S"//Nom(2:LEN_TRIM(Nom))
        write (l+23+k, 659)
        if (k .eq. 1) then
          write (l+24, '(a15)') Nom
          do o=1, NUMBER_OF_Q_POINTS
            if (Sij(o,i,j) .ne. -999999.0) write (l+24, 628) Q_POINT(o), Sij(o,i,j)
          enddo
        elseif (k .eq. 3) then
          do o=1, NUMBER_OF_Q_POINTS
            if (FZSij(o,i,j) .ne. -999999.0) write (l+26, 628) Q_POINT(o), FZSij(o,i,j)
          enddo
        endif
        n=n+1
      enddo
      enddo

      if (k .eq. 1) then

      write (l+23, '("# Ashcroft-Langreth Sij(q)",7x)', advance='no')
      do i=1, NSP
      write (l+23, 661, advance='no') TL(i)(1:LEN_TRIM(TL(i))), TL(i)(1:LEN_TRIM(TL(i)))
      enddo
      do i=1, NSP-1
      do j=i+1, NSP
      write (l+23, 661, advance='no') TL(i)(1:LEN_TRIM(TL(i))), TL(j)(1:LEN_TRIM(TL(j)))
      enddo
      enddo
      write (l+23, *)
      do n=1, NUMBER_OF_Q_POINTS
        if (Sij(n,i,i) .ne. -999999.0) then
          write (l+23, '(5x,f15.10)', advance='no') Q_POINT(n)
          do i=1, NSP
            write (l+23, '(8x,f15.10,3x)', advance='no')  Sij(n,i,i)
          enddo
          do i=1, NSP-1
          do j=i+1, NSP
            write (l+23, '(8x,f15.10,3x)', advance='no')  Sij(n,i,j) 
          enddo
          enddo
          write (l+23, *)
        endif
      enddo

      elseif (k .eq. 3) then

      write (l+25, '("# Faber-Ziman Sij(q)",13x)', advance='no')
      do i=1, NSP
      write (l+25, 661, advance='no') TL(i)(1:LEN_TRIM(TL(i))), TL(i)(1:LEN_TRIM(TL(i)))
      enddo
      do i=1, NSP-1
      do j=i+1, NSP
      write (l+25, 661, advance='no') TL(i)(1:LEN_TRIM(TL(i))), TL(j)(1:LEN_TRIM(TL(j)))
      enddo
      enddo
      write (l+25, *)
      do n=1, NUMBER_OF_Q_POINTS
        if (S(n) .ne. -999999.0) then
          write (l+25, '(5x,f15.10)', advance='no') Q_POINT(n)
          do i=1, NSP
            write (l+25, '(8x,f15.10,3x)', advance='no')  FZSij(n,i,i)
          enddo
          do i=1, NSP-1
          do j=i+1, NSP
            write (l+25, '(8x,f15.10,3x)', advance='no')  FZSij(n,i,j) 
          enddo
          enddo
          write (l+25, *)
        endif
      enddo

      endif

    else

      write (l+27, '("# Bathia-Thornton S(q)",9x,"S(q)NN",14x,"S(q)NC",14x,"S(q)CC")')
      do i=1, 4 !5 If charge of the B species in 'ABx'

        write (l+23+k, 658) i-1
        write (l+23+k, 659)
        do n=1, NUMBER_OF_Q_POINTS
          if (BTij(n,i) .ne. -999999.0) write (l+23+k, 628) Q_POINT(n), BTij(n,i)
        enddo

      enddo

      do n=1, NUMBER_OF_Q_POINTS

        if (S(n) .ne. -999999.0) then
          write (l+27, '(5x,f15.10)', advance='no') Q_POINT(n)
          do i=1, 4 !5 If charge of the B species in 'ABx'
            write (l+27, '(5x,f15.10)', advance='no') BTij(n,i)
          enddo
          write (l+27, *)
        endif

      enddo

    endif

  enddo

  close(l+23)
  close(l+24)
  close(l+25)
  close(l+26)
  if (NSP .eq. 2) then
    close(l+27)
    close(l+28)
  endif

allocate(LPS(NSP**2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LPS"
  STOP
endif
allocate(LPSS(NSP**2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LPSS"
  STOP
endif
allocate(LAGR_S_FILE(NSP**2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LAGR_S"
  STOP
endif
if (NOMSQ .eq. 2) then
  allocate(LAGR_Ss_FILE(NSP**2), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "LAGR_Ss_FILE"
     STOP
  endif
endif

Nom1=""
Nom2=""
Nom3=""

allocate(FZPS(NSP**2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "FZPS"
  STOP
endif
allocate(FZAGR(NSP**2), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "FZAGR"
  STOP
endif

if (NSP .eq. 2) then

  if (NOMSQ .eq. 1) then 

    BTPS(1)="sq/bt-p/bt_NN.dat"
    BTPS(2)="sq/bt-p/bt_NC.dat"
    BTPS(3)="sq/bt-p/bt_CC.dat"
    BTPS(4)="sq/bt-p/bt_ZZ.dat"
!    BTAGR(5)="sq/bt-p/bt_NZ.dat"
    BTAGR(1)="sq/bt-p/bt_NN.agr"
    BTAGR(2)="sq/bt-p/bt_NC.agr"
    BTAGR(3)="sq/bt-p/bt_CC.agr"
    BTAGR(4)="sq/bt-p/bt_ZZ.agr"
!    BTAGR(5)="sq/bt-p/bt_NZ.agr"

  else

    BTPS(1)="sk/bt-p/bt_NN.dat"
    BTPS(2)="sk/bt-p/bt_NC.dat"
    BTPS(3)="sk/bt-p/bt_CC.dat"
    BTPS(4)="sk/bt-p/bt_ZZ.dat"
!    BTPS(5)="sk/bt-p/bt_NZ.dat"
    BTAGR(1)="sk/bt-p/bt_NN.agr"
    BTAGR(2)="sk/bt-p/bt_NC.agr"
    BTAGR(3)="sk/bt-p/bt_CC.agr"
    BTAGR(4)="sk/bt-p/bt_ZZ.agr"
!    BTPS(5)="sk/bt-p/bt_NZ.agr"

  endif

endif

if (NOMSQ .eq. 1) then

  Nom1='sq/al-p/al_'
!  Nom2='sq/al-ps/al-s-q_'
!  Nom3='sq/al-pp/al-p-q_'
  Nom4='sq/fz-p/fz_'

else

  Nom1='sk/al-p/al_'
  Nom2='sk/al-pl/al_'
  Nom4='sk/fz-p/fz_'

endif

  l=1
  do i=1, NSP
    do j=1, NSP
      LPS(l)=Nom1(1:LEN_TRIM(Nom1))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
      LAGR_S_FILE(l)=Nom1(1:LEN_TRIM(Nom1))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.agr'
      if (NOMSQ .eq. 2) then
        LPSS(l)=Nom2(1:LEN_TRIM(Nom2))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
        LAGR_Ss_FILE(l)=Nom2(1:LEN_TRIM(Nom2))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.agr'
      endif
      FZPS(l)=Nom4(1:LEN_TRIM(Nom4))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
      FZAGR(l)=Nom4(1:LEN_TRIM(Nom4))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.agr'
      l= l+1
    enddo
  enddo

  l=1
  do i=1, NSP
    do j=1, NSP

      open(unit=l+14, file=LPS(l), action="write", status='unknown')
      open(unit=l+19, file=LAGR_S_FILE(l), action="write", status='unknown')
      open(unit=l+15, file=FZPS(l), action="write", status='unknown')
      open(unit=l+20, file=FZAGR(l), action="write", status='unknown')
      if (NOMSQ .eq. 2) then
        open(unit=l+16, file=LPSS(l), action="write", status='unknown')
        open(unit=l+21, file=LAGR_Ss_FILE(l), action="write", status='unknown')
      endif
      if (NSP.eq.2 .and. l.le.4) then
        open(unit=l+17, file=BTPS(l), action="write", status='unknown')
        open(unit=l+22, file=BTAGR(l), action="write", status='unknown')
      endif

      if (l .eq.1 ) then
        write (6, 630) LPS(l), LAGR_S_FILE(l)
        if (NOMSQ .eq. 2) write (6, 631) LPSS(l), LAGR_Ss_FILE(l)
        write (6, 631) FZPS(l), FZAGR(l)
        if (NSP .eq. 2) write (6, 631) BTPS(l), BTAGR(l)
      else
        write (6, 631) LPS(l), LAGR_S_FILE(l)
        if (NOMSQ .eq. 2) write (6, 631) LPSS(l), LAGR_Ss_FILE(l)
        write (6, 631) FZPS(l), FZAGR(l)
        if (NSP.eq.2 .and. l.le.4) write (6, 631) BTPS(l), BTAGR(l)
      endif

!      write (11, 632) TL(i), TL(j)

      if (NOMSQ .eq. 2) then
        if (NSP .eq. 2) then
          m = 4
        else
          m = 3
        endif
      else
        if (NSP .eq. 2) then
          m = 3
        else
          m = 2
        endif
      endif
      do k=1, m

        if (NOMSQ.eq.1 .and. k.eq.3) then
          n=1
        else
          n=0
        endif
        write (l+18+k+n, 643)
        write (l+18+k+n, 650) xaxis
        write (l+18+k+n, 651) xaxis
        write (l+18+k+n, 652) xaxis
        write (l+18+k+n, 653) xaxis
        write (l+18+k+n, 654) xaxis
        if (k .eq. 1) write (l+18+k, 646) TL(i), TL(j)
        if (k .eq. 2) write (l+18+k, 648) TL(i), TL(j)
        if (k .eq. 3) then
          if (NOMSQ .eq. 1) then
            write (l+18+k+n, 649) BT(l)
          elseif (NOMSQ.eq.2) then
            write (l+18+k, 679) TL(i), TL(j)
          endif
        endif
        if (k .eq. 4) write (l+18+k, 649) BT(l)
!write (l+18+k, 649) TL(i), TL(j)
        write (l+18+k+n, 650) yaxis
        write (l+18+k+n, 651) yaxis
        write (l+18+k+n, 652) yaxis
        write (l+18+k+n, 653) yaxis
        write (l+18+k+n, 654) yaxis
        write (l+18+k+n, 655) 
        write (l+18+k+n, 656)
        if (k .eq. 1) write (l+18+k, 662) TL(i), TL(j) 
        if (k .eq. 2) write (l+18+k, 664) TL(i), TL(j)
        if (k .eq. 3) then
          if (NOMSQ .eq. 1) then
            write (l+18+k+n, 665) BT(l)
          elseif (NOMSQ.eq.2) then
            write (l+18+k, 680) TL(i), TL(j)
          endif
        endif
        if (k .eq. 4) write (l+18+k, 665) BT(l)
        write (l+18+k+n, 658) 0
        write (l+18+k+n, 659)

      enddo

      write (l+14, '("# Ashcroft-Langreth Sij(q) [",a2,",",a2,"]")') TL(i), TL(j)
      write (l+15, '("# Faber-Ziman Sij(q) [",a2,",",a2,"]")') TL(i), TL(j)
      if (NOMSQ .eq. 2) write (l+16, '("# Ashcroft-Langreth Sij(q) [",a2,",",a2,"]")') TL(i), TL(j)
      if (NSP.eq.2 .and. l.le.4) write (l+17, '("# Bathia-Thornton ",a2)') BT(l)
      do k=1, NUMBER_OF_Q_POINTS
        if (Sij(k,i,j) .ne. -999999.0) then
          write (l+14, 628) Q_POINT(k), Sij(k,i,j)
          write (l+19, 628) Q_POINT(k), Sij(k,i,j)
          if (NOMSQ .eq. 2) then
            write (l+16, 628) Q_POINT(k), Ss_ij(k,i,j)
            write (l+21, 628) Q_POINT(k), Ss_ij(k,i,j)
          endif
        endif
        if (FZSij(k,i,j) .ne. -999999.0) then
          write (l+15, 628) Q_POINT(k), FZSij(k,i,j)
          write (l+20, 628) Q_POINT(k), FZSij(k,i,j)
        endif
        if (NSP.eq.2 .and. l.le.4) then
          if (BTij(k,l) .ne. -999999.0) then
            write (l+17, 628) Q_POINT(k), BTij(k,l)
            write (l+22, 628) Q_POINT(k), BTij(k,l)
          endif
        endif
      enddo

      if (NOMSQ .eq. 2) then 
        close(l+16)
        close(l+21)
      endif
      close(l+14)
      close(l+19)
      close(l+15)
      close(l+20)
      if (NSP.eq.2 .and. l.le.4) then
        close(l+17)
        close(l+22)
      endif

      l= l+1

    enddo
  enddo

  if (NOMSQ .eq. 1) then

!    write (6, 630) SPS, SPSS

!    open(unit=16, file=SPS, action="write", status='unknown')
!    open(unit=17, file=SPSS, action="write", status='unknown')
!    open(unit=18, file=SAS, action="write", status='unknown')
!    open(unit=19, file=SASS, action="write", status='unknown')

!    do i=0, 1

!      write (18+i, 643)
!      write (18+i, 650) xaxis
!      write (18+i, 651) xaxis
!      write (18+i, 652) xaxis
!      write (18+i, 653) xaxis
!      write (18+i, 654) xaxis
!      if (i .eq. 0) write (18+i, 666)
!      if (i .eq. 1) write (18+i, 667)
!      write (18+i, 650) yaxis
!      write (18+i, 651) yaxis
!      write (18+i, 652) yaxis
!      write (18+i, 653) yaxis
!      write (18+i, 654) yaxis
!      write (18+i, 655) 
!      write (18+i, 656)
!      if (i .eq. 0) write (18+i, 668)
!      if (i .eq. 1) write (18+i, 669)
!      write (18+i, 658)0
!      write (18+i, 659)

!    enddo

!    do i=1, NUMBER_OF_Q_POINTS

!      write (16, 628) Q_POINT(i), SUM_OF_S(i)
!      write (17, 628) Q_POINT(i), SUM_OF_Ss(i)
!      write (18, 628) Q_POINT(i), SUM_OF_S(i)
!      write (19, 628) Q_POINT(i), SUM_OF_Ss(i)

!    enddo

!    close (16)
!    close (17)
!    close (18)
!    close (19)

!    write (6, 640) SPS, SPSS
!    write (6, 621) SAS, SASS

    if (NS .gt. 1 .and. EVOLOUT) then

      write (6, 670) "sq/Evol-Sq-neutrons.dat", "sq/Evol-Sq-xrays.dat"
      open (unit=12, file='sq/Evol-Sq-neutrons.dat', action='write', status='unknown')
      open (unit=13, file='sq/Evol-Sq-xrays.dat', action='write', status='unknown')
      do j=1, NS
        do i=1, NUMBER_OF_Q_POINTS
          write (12, 672) j*NSBG*DELTA_T/1000, Q_POINT(i), Stn(j,i)
          write (13, 672) j*NSBG*DELTA_T/1000, Q_POINT(i), Stx(j,i)
        enddo
      enddo
      close(12)
      close(13)

      Nom1=''
      Nom1='q[A-1]'
      Nom2=''
      Nom2='t[ps]'
      Nom3=''
      Nom3='sq-neutrons'
      Nom4=''
      Nom4='s(q)'
      write (6, 690) 'dx/evol/sq-neutrons/sq-neutrons.dx'
      allocate(DXTAB(NS,NUMBER_OF_Q_POINTS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 001) t_p, "DXTAB"
        STOP
      endif
      do i=1, NS
        do j=1, NUMBER_OF_Q_POINTS
          DXTAB(i,j)=Stn(i,j)
        enddo
      enddo
      call DRAWDX(NUMBER_OF_Q_POINTS, DELTA_Q, QMIN, Nom1, Nom2, Nom3, Nom4)
      deallocate(DXTAB)
      Nom3=''
      Nom3='sq-xrays'
      write (6, 690) 'dx/evol/sq-xrays/sq-xrays.dx'
      allocate(DXTAB(NS,NUMBER_OF_Q_POINTS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 001) t_p, "DXTAB"
        STOP
      endif
      do i=1, NS
        do j=1, NUMBER_OF_Q_POINTS
          DXTAB(i,j)=Stx(i,j)
        enddo
      enddo
      call DRAWDX(NUMBER_OF_Q_POINTS, DELTA_Q, QMIN, Nom1, Nom2, Nom3, Nom4)
      deallocate(DXTAB)

      deallocate(Stn)
      deallocate(Stx)

    endif


!  deallocate(SUM_OF_S)
!  deallocate(SUM_OF_Ss)

  endif

if(NOMSQ .eq. 2) then
  deallocate(LAGR_Ss_FILE)
  if (.not. CALC_GK) then
    deallocate(Ss)
    deallocate(XSs)
    deallocate(Ss_ij)
    deallocate(Q_POINT)
  endif
else
  deallocate(Q_POINT)
endif
deallocate(LPSS)
deallocate(LPS)
deallocate(LAGR_S_FILE)
deallocate(Sij)
deallocate(S)
deallocate(XS)
deallocate(FZPS)
deallocate(FZAGR)
deallocate(FZSij)
if (NSP .eq. 2) then 
  deallocate(BTij)
endif
!deallocate(NSCATTL)
!deallocate(XSCATTL)

623 FORMAT (/,"Writting of Xmgrace data files: ",A19," and ",A19)
624 FORMAT (32x,A19," and ",A19)
628 FORMAT (f15.10,5x,f15.10)
630 FORMAT (/,"Writting of Xmgrace data file: ",A21," and ",A21)
631 FORMAT (31x,A21," and ",A21)
638 FORMAT (f15.10,5x,f15.10)
643 FORMAT ("@    xaxis  label ""q[\cE\C\S-1\N]""")
644 FORMAT ("@    yaxis  label ""S(q) neutrons""")
645 FORMAT ("@    yaxis  label ""S(q) X-rays""")
646 FORMAT ("@    yaxis  label ""S\sij\N(q)[",A2,",",A2,"] Ashcroft-Langreth""")
648 FORMAT ("@    yaxis  label ""S\sij\N(q)[",A2,",",A2,"] Faber-Ziman""")
649 FORMAT ("@    yaxis  label ""S\s",A2,"\N Bathia-Thornton""")
650 FORMAT ("@    ",A5,"  tick on")
651 FORMAT ("@    ",A5,"  tick major size 0.500000")
652 FORMAT ("@    ",A5,"  tick minor size 0.250000")
653 FORMAT ("@    ",A5,"  ticklabel on")
654 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
655 FORMAT ("@    legend on")
656 FORMAT ("@    legend box linestyle 0")
658 FORMAT ("@target G0.S",I1)
659 FORMAT ("@type xy")
660 FORMAT ("@    s0 legend  ""S(q) neutrons""")
635 FORMAT ("@    s0 legend  ""S(q) X-rays""")
661 FORMAT ("[",a2,",",a2,"]",19x)
662 FORMAT ("@    s0 legend  ""S\sij\N(q)[",A2,",",A2,"] Ashcroft-Langreth""")
664 FORMAT ("@    s0 legend  ""S\sij\N(q)[",A2,",",A2,"] Faber-Ziman""")
665 FORMAT ("@    s0 legend  ""S\s",A2,"\N Bathia-Thornton""")
670 FORMAT (/,"Writting of data files: ",A23," and ",A20)
672 FORMAT (f15.3,3x,f15.10,3x,f15.10)
679 FORMAT ("@    yaxis  label ""S\sij\N(q)[",A2,",",A2,"] Noisy""")
680 FORMAT ("@    s0 legend  ""S\sij\N(q)[",A2,",",A2,"] Noisy""")
681 FORMAT ("@    yaxis  label ""S\sij\N(q) Ashcroft-Langreth""")
682 FORMAT ("@    yaxis  label ""S\sij\N(q) Faber-Ziman""")
683 FORMAT ("@    yaxis  label ""S\sxy\N Bathia-Thornton""")
690 FORMAT (/,"Writting of OpenDX file(s): ",A34)
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_SQ allocation of ",a15)

END SUBROUTINE WRITE_SQ

