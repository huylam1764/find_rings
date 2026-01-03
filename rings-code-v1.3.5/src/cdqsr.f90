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


SUBROUTINE COMPDQSRLOW(VRG, VVG, TAILLF, TABLCMP, CMPTEXT)

!
! Optional subroutine of the code to compare the ring factor computed in rfact.F90
! to the atomic charges and/or the short ranged charges deviation
! Activation with options CALC_DQSR / CALC_LOWD (LOGICAL)
! Atomic charges / deviations must be given in input in file(s) named 'data/lowd.dat' 'data/dqsr.dat' 
!

USE PARAMETERS

INTEGER, INTENT(IN) :: VRG, VVG, TAILLF
INTEGER :: DDQ
INTEGER, DIMENSION(:,:), ALLOCATABLE :: DIMTCMPDATA

CHARACTER (LEN=4), INTENT(IN) :: CMPTEXT

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: VCMPDATA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: CMPDATA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: RNCMPDATA, ETRNCMPDATA, MNCMPDATA
DOUBLE PRECISION, DIMENSION(TAILLF,NTLT,NS), INTENT(IN) :: TABLCMP

allocate(CMPDATA(NTLT,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT ,"CMPDATA"
  STOP
endif

NomSys="mkdir -p "//CMPTEXT
call SYSTEM(NomSys)

FILE1='data/'//CMPTEXT//'.dat'
open (unit=11, file=FILE1, action='read', status='old')
do j=1, NS
  o=0
  do i=1, NA
  if (TLT .eq. NSP+1 .or. LOT(i) .eq. TLT) then
    o=o+1
    read (11, *) z, CMPDATA(o,j)
  else
    read (11, *)
  endif
  enddo
enddo
close(11)

call CHARINT(Nom1, VVG)

if (TLT .eq. NSP+1) then

  do m=1, NSP

    Nom=''
    Nom=CMPTEXT//'/'//TL(m)(1:LEN_TRIM(TL(m)))//'-all-'
    open (unit=12, file=Nom(1:LEN_TRIM(Nom))//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG), action='write', status='unknown')
    open (unit=13, file=Nom(1:LEN_TRIM(Nom))//'coord-'//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG), action='write', status='unknown')
    write (12, '("#      Atome   ")', advance='no')
    write (13, '("#      Atome   ")', advance='no')
    do j=3, TAILLF
!  if (NRING(j,1) .ne. 0) then
      write (12, '(13x,I2)', advance='no') j
      write (13, '(13x,I2)', advance='no') j
!  endif
    enddo
    write (12, *)
    write (13, *)

    do n=1, NS
      do i=1, NA
!        k=((CONTX(i,n)-1)*CONTX(i,n))/2
!        if (k .eq. 0) k=1
!        z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
        if (LOT(i) .eq.  m) then
          write (12, '(f15.10)', advance='no') CMPDATA(i,n)
          write (13, '(f15.10)', advance='no') CMPDATA(i,n)
          do j=3, TAILLF
            write (12, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)
!            write (13, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)/CONTX(i,n)
!            write (13, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)/CMOY(LOT(i))
!            write (13, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)/z
            write (13, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)/CMRING(LOT(i),n)
          enddo
          write (12, *)
          write (13, *)
        endif
      enddo
      write (12, *)
      write (13, *)
    enddo
    close(12)
    close(13)

    do p=1, NSP

      if (p .ne. m) then

        Nom=''
        Nom=CMPTEXT//'/'//TL(m)(1:LEN_TRIM(TL(m)))//'-c-'//TL(p)(1:LEN_TRIM(TL(p)))
        open (unit=14, file=Nom(1:LEN_TRIM(Nom))//'-coord-'//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG), action='write', status='unknown')
        write (14, '("#      Atome   ")', advance='no')
        do j=3, TAILLF
!        if (NRING(j,1) .ne. 0) then
          write (14, '(13x,I2)', advance='no') j
!        endif
        enddo
        write (14, *)

        do n=1, NS
          do i=1, NA
!            v=(LA_COUNT(i,p,n)*(LA_COUNT(i,p,n)-1))/2
!            if (v .eq. 0 ) v=1
            if (LOT(i) .eq.  m) then
              write (14, '(f15.10)', advance='no') CMPDATA(i,n)
              do j=3, TAILLF
                write (14, '(5x,f10.5)', advance='no') TABLCMP(j,i,n)/LA_COUNT(i,p,n)
              enddo
              write (14, *)
            endif
          enddo
        enddo
        close(14)

      endif

    enddo

  enddo

else

  Nom=''
  Nom=CMPTEXT//'/'//TL(TLT)(1:LEN_TRIM(TL(TLT)))//'-all-'
  NomS=''
  NomS=Nom(1:LEN_TRIM(Nom))//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG)
  open (unit=12, file=NomS, action='write', status='unknown')
  TEXT=''
  TEXT=Nom(1:LEN_TRIM(Nom))//'coord-'//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG)
  open (unit=13, file=TEXT, action='write', status='unknown')
  write (12, '("#      Atome   ")', advance='no')
  write (13, '("#      Atome   ")', advance='no')

  do j=3, TAILLF
!  if (NRING(j,1) .ne. 0) then
    write (12, '(13x,I2)', advance='no') j
    write (13, '(13x,I2)', advance='no') j
!  endif
  enddo
  write (12, *)
  write (13, *)

  do n=1, NS
    o=0
    do i=1, NA
!      k=(CONTX(i,n)*(CONTX(i,n)-1))/2
!      if (k .eq. 0) k=1
!      z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
      if (LOT(i) .eq. TLT) then
        o=o+1
        write (12, '(f15.10)', advance='no') CMPDATA(o,n)
        write (13, '(f15.10)', advance='no') CMPDATA(o,n)
        do j=3, TAILLF
          write (12, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)
!          write (13, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)/CONTX(i,n)
!          write (13, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)/CMOY(LOT(i))
!          write (13, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)/z
          write (13, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)/CMRING(LOT(i),n)
        enddo
        write (12, *)
        write (13, *)
      endif
    enddo
    write (12, *)
    write (13, *)
  enddo
  close(12)
  close(13)

  do p=1, NSP

    if (p .ne. TLT) then

      Nom=''
      Nom=CMPTEXT//'/'//TL(TLT)(1:LEN_TRIM(TL(TLT)))//'-cmp-'//TL(p)(1:LEN_TRIM(TL(p)))
      TEXT=''
      TEXT=Nom(1:LEN_TRIM(Nom))//'-coord-'//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG)
      open (unit=14, file=TEXT, action='write', status='unknown')
      write (14, '("#      Atome   ")', advance='no')
      do j=3, TAILLF
!      if (NRING(j,1) .ne. 0) then
        write (14, '(13x,I2)', advance='no') j
!      endif
      enddo

      write (14, *)
      do n=1, NS
       o=0
       do i=1, NA
         if (LOT(i) .eq. TLT) then
           o=o+1
!           m=(LA_COUNT(i,p,n)*(LA_COUNT(i,p,n)-1))/2
!           if (m .eq. 0 ) m=1
           write (14, '(f15.10)', advance='no') CMPDATA(o,n)
           do j=3, TAILLF
             write (14, '(5x,f10.5)', advance='no') TABLCMP(j,o,n)/LA_COUNT(i,p,n)
           enddo
           write (14, *)
         endif
       enddo
       write (14, *)
     enddo
     close(14)

    endif

  enddo

endif

DDQ=3

allocate(DIMTCMPDATA(TAILLF,DDQ), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "DIMTCMPDATA"
  STOP
endif
allocate(RNCMPDATA(NTLT*NS,DDQ), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "RNCMPDATA"
  STOP
endif
allocate(ETRNCMPDATA(TAILLF,DDQ), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "ETCMPDATA"
  STOP
endif
allocate(VCMPDATA(DDQ), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "VCMPDATA"
  STOP
endif
allocate(MNCMPDATA(TAILLF,DDQ), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "MNCMPDATA"
  STOP
endif

VCMPDATA(1)=-0.3d0
VCMPDATA(2)=0.0d0
VCMPDATA(3)=0.3d0
!VCMPDATA(4)=0.3d0
!VCMPDATA(5)=0.5d0

open (unit=13, file=CMPTEXT//"/moy-"//Nom1(2:LEN_TRIM(Nom1))//RIF(VRG), action='write', status='unknown')

MNCMPDATA(:,:)=0.0d0
ETRNCMPDATA(:,:)=0.0d0

do j=3, TAILLF

  do i=1, DDQ
    DIMTCMPDATA(j,i)=0
    do k=1, NS*NTLT
      RNCMPDATA(k,i)=0.0d0
    enddo
  enddo

  do k=1, NS
    o=0
    do i=1, NA
!      m=(CONTX(i,k)*(CONTX(i,k)-1))/2
!      if (m .eq. 0) m=1
!      z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
      if (LOT(i) .eq. TLT) then
        o=o+1
        if (CMPDATA(o,k) .le. -0.3) then
          p=1
        elseif (CMPDATA(o,k) .lt. 0.3) then
          p=2
!        elseif (CMPDATA(o,k) .gt. 0.5) then
!          p=3
!        elseif (CMPDATA(o,k) .gt. 0.3) then
!          p=4
        else
          p=3
        endif
        DIMTCMPDATA(j,p) = DIMTCMPDATA(j,p)+1
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,o,k))/CONTX(i,k)
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,o,k))/CMOY(LOT(i))
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,o,k))/z
        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,o,k))/CMRING(LOT(i),k)
      elseif (TLT .eq. NSP+1) then
        if (CMPDATA(i,k) .le. -0.3) then
          p=1
        elseif (CMPDATA(i,k) .lt. 0.3) then
          p=2
!       elseif (CMPDATA(i,k) .gt. 0.5) then
!         p=3
!       elseif (CMPDATA(i,k) .gt. 0.3) then
!         p=4
        else
          p=3
        endif
        DIMTCMPDATA(j,p) = DIMTCMPDATA(j,p)+1
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,i,k))/CONTX(i,k)
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,i,k))/CMOY(LOT(i))
!        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,i,k))/z
        RNCMPDATA(DIMTCMPDATA(j,p),p) = dble(TABLCMP(j,i,k))/CMRING(LOT(i),k)
      endif
    enddo
  enddo

  do i=1,DDQ
    allocate(MTABL(DIMTCMPDATA(j,i)), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "MTABL"
      STOP
    endif
    do k=1, DIMTCMPDATA(j,i)
      MTABL(k)=RNCMPDATA(k,i)
    enddo
    if (DIMTCMPDATA(j,i) .gt. 1) then
      call MOYENNE(MTABL, DIMTCMPDATA(j,i), MNCMPDATA(j,i))
      call ECT_TYPE(MNCMPDATA(j,i), MTABL, DIMTCMPDATA(j,i), ETRNCMPDATA(j,i))
    else
      MNCMPDATA(j,i)=RNCMPDATA(1,i)
      ETRNCMPDATA(j,i)=0.0d0
    endif
    write (13, '(f10.6,3(3x,f15.10))') VCMPDATA(i), MNCMPDATA(j,i), ETRNCMPDATA(j,i), ETRNCMPDATA(j,i)
    deallocate(MTABL)
  enddo
  write (13, *)

enddo

close(13)

if (TLT .eq. NSP+1) then

  do r=1, NSP

    Nom=''
    Nom=CMPTEXT//'/moy-'//TL(r)(1:LEN_TRIM(TL(r)))//'-'//Nom1(2:LEN_TRIM(Nom1))
    open(unit=14, file=Nom(1:LEN_TRIM(Nom))//RIF(VRG), action='write', status='unknown')

    do i=1,DDQ
      do k=1, TAILLF
        MNCMPDATA(k,i)=0.0d0
        ETRNCMPDATA(k,i)=0.0d0
      enddo
    enddo

    do j=3, TAILLF

      do i=1, DDQ
        DIMTCMPDATA(j,i)=0
        do k=1, NS*NTLT
          RNCMPDATA(k,i)=0.0d0
        enddo
      enddo

      do k=1, NS
        do i=1, NA
!          m=(CONTX(i,k)*(CONTX(i,k)-1))/2
!          if (m .eq. 0) m=1
!           z=(CMOY(LOT(i))*(CMOY(LOT(i))-1))/2.0
          if (LOT(i) .eq. r) then
            if (CMPDATA(i,k) .le. -0.3) then
              p=1
            elseif (CMPDATA(i,k) .lt. 0.3) then
              p=2
!           elseif (CMPDATA(i,k) .gt. 0.5) then
!             p=3
!           elseif (CMPDATA(i,k) .gt. 0.3) then
!             p=4
            else
              p=3
            endif
            DIMTCMPDATA(j,p) = DIMTCMPDATA(j,p)+1
!            RNCMPDATA(DIMTCMPDATA(j,p), p) = dble(TABLCMP(j,i,k))/CONTX(i,k)
!            RNCMPDATA(DIMTCMPDATA(j,p), p) = dble(TABLCMP(j,i,k))/CMOY(LOT(i))
!            RNCMPDATA(DIMTCMPDATA(j,p), p) = dble(TABLCMP(j,i,k))/z
            RNCMPDATA(DIMTCMPDATA(j,p), p) = dble(TABLCMP(j,i,k))/CMRING(LOT(i),k)
          endif
        enddo
      enddo
      
      do i=1,DDQ
        allocate(MTABL(DIMTCMPDATA(j,i)), STAT=ERR)
        if (ERR .ne. 0) then
           write (6, 001) t_p, "CmpDqsrLow", CMPTEXT, "MTABL-2"
          STOP
        endif
        do k=1, DIMTCMPDATA(j,i)
          MTABL(k)=RNCMPDATA(k,i)
        enddo
        if (DIMTCMPDATA(j,i) .gt. 1) then
          call MOYENNE(MTABL, DIMTCMPDATA(j,i), MNCMPDATA(j,i))
          call ECT_TYPE(MNCMPDATA(j,i), MTABL, DIMTCMPDATA(j,i), ETRNCMPDATA(j,i))
        else
          MNCMPDATA(j,i)=RNCMPDATA(1,i)
          ETRNCMPDATA(j,i)=0.0d0
        endif
        write (14, '(f10.6,3(3x,f15.10))' ) VCMPDATA(i), MNCMPDATA(j,i), ETRNCMPDATA(j,i), ETRNCMPDATA(j,i)
       deallocate(MTABL)
      enddo
      write (14, *)

    enddo

    close(14)

  enddo

endif

deallocate(VCMPDATA)
deallocate(ETRNCMPDATA)
deallocate(RNCMPDATA)
deallocate(MNCMPDATA)
deallocate(DIMTCMPDATA)
deallocate(CMPDATA)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ",a15," - ",a4," allocation of ",a15)

END SUBROUTINE

