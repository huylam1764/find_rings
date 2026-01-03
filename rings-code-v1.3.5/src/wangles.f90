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
! Bond angles distribution output routine
!

SUBROUTINE WRITE_ANGLES

USE PARAMETERS

IMPLICIT NONE

call SYSTEM('mkdir -p angles')

Nom1=""
Nom1="angles/angle_"

m=1
do i=1, NSP
  do j=1, NSP
    do k=1, NSP
      if (SUM_ANGA(i,j,k) .ne. 0) then
        DATANG=''
        DATANG=Nom1(1:LEN_TRIM(Nom1))//TL(i)(1:LEN_TRIM(TL(i)))//'_'// &
        TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'.dat'
        AGRANG=''
        AGRANG=Nom1(1:LEN_TRIM(Nom1))//TL(i)(1:LEN_TRIM(TL(i)))//'_'// &
        TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'.agr'
        if (m .eq. 1) then
          write (6, 689) DATANG, AGRANG
          m=m+1
        else
          write (6, 690) DATANG, AGRANG
        endif
        open (unit=15, file=DATANG, action="write", status='unknown')
        open (unit=16, file=AGRANG, action="write", status='unknown')

        write (16, 683) TL(i), TL(j), TL(k)
        write (16, 673) xaxis
        write (16, 674) xaxis
        write (16, 675) xaxis
        write (16, 676) xaxis
        write (16, 677) xaxis
        write (16, 684)
        write (16, 673) yaxis
        write (16, 674) yaxis
        write (16, 675) yaxis
        write (16, 676) yaxis
        write (16, 677) yaxis
        write (16, 678)
        write (16, 679)
        write (16, 680) TL(i), TL(j), TL(k)
        write (16, 681)
        write (16, 682)

        write (15, '("# Deg[°]",9x,"Angle[",a2,",",a2,",",a2,"]")') TL(i), TL(j), TL(k)
        do l=1, NUMBER_OF_DELTA_ANG
          write (15, 668) (l-0.5)*DELTA_ANG, 100.0*dble(ANGLEA(i,j,k,l))/dble(SUM_ANGA(i,j,k))
          write (16, 668) (l-0.5)*DELTA_ANG, 100.0*dble(ANGLEA(i,j,k,l))/dble(SUM_ANGA(i,j,k))
        enddo
        close(15)
        close(16)
        m=m+1
      endif
    enddo
  enddo
enddo

if (NS .gt. 1 .and. EVOLOUT) then

  call SYSTEM('mkdir -p angles/Evol')

  NomSys=""
  NomSys="angles/Evol/Evol-angle_"

  m=1
  do i=1, NSP
    do j=1, NSP
      do k=1, NSP
        if (SUM_ANGA(i,j,k) .ne. 0) then
          ANGFILE=''
          ANGFILE=NomSys(1:LEN_TRIM(NomSys))//TL(i)(1:LEN_TRIM(TL(i)))// &
                  '_'//TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'.dat'
          open(unit=17, file=ANGFILE, action="write", status='unknown')
          if (m .eq. 1) then
            write (6, 685) ANGFILE
            m=m+1
          else
            write (6, 686) ANGFILE
          endif
          do n=1, NS
            do l=1, NUMBER_OF_DELTA_ANG
              if (SSUM_ANGA(i,j,k,n) .ne. 0) then
                write (17, 687) n*NSBG*DELTA_T/1000, (l-0.5)*DELTA_ANG, &
                100.0*dble(SANGLEA(i,j,k,l,n))/dble(SSUM_ANGA(i,j,k,n))
              else
                write (17, 687) n*NSBG*DELTA_T/1000, (l-0.5)*DELTA_ANG, 0.0
              endif
            enddo
          enddo
          close(17)
        endif
      enddo
    enddo
  enddo

  m=1
  do i=1, NSP
    do j=1, NSP
      do k=1, NSP
        if (SUM_ANGA(i,j,k) .ne. 0) then
          Nom1=''
          Nom1='Angle[°]'
          Nom2=''
          Nom2='t[ps]'
          Nom3=''
          Nom3='angle-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))
          SPIND=''
          SPIND='Angle ['//TL(i)(1:LEN_TRIM(TL(i)))//','//TL(j)(1:LEN_TRIM(TL(j)))//','//TL(k)(1:LEN_TRIM(TL(k)))//']'
          if (m .eq. 1) then
            write (6, 647) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
          else
            write (6, 648) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
          endif
          allocate(DXTAB(NS,NUMBER_OF_DELTA_ANG), STAT=ERR)
          if (ERR .ne. 0) then
            write (6, 001) t_p, "DXTAB"
            STOP
          endif
          do n=1, NS
            do l=1, NUMBER_OF_DELTA_ANG
              if (SSUM_ANGA(i,j,k,n) .ne. 0) then
                DXTAB(n,l)=100.0*dble(SANGLEA(i,j,k,l,n))/dble(SSUM_ANGA(i,j,k,n))
              else
                DXTAB(n,l)=0.0d0
              endif
            enddo
          enddo
          call DRAWDX(NUMBER_OF_DELTA_ANG, DELTA_ANG, 0.0d0, Nom1, Nom2, Nom3, SPIND)
          deallocate(DXTAB)
          m=m+1
        endif
      enddo
    enddo
  enddo
  deallocate(SSUM_ANGA)
  deallocate(SANGLEA)
endif

deallocate(ANGLEA)
deallocate(SUM_ANGA)

668 FORMAT (f10.3,5x,f15.10)
673 FORMAT ("@    ",A5,"  tick on")
674 FORMAT ("@    ",A5,"  tick major size 0.500000")
675 FORMAT ("@    ",A5,"  tick minor size 0.250000")
676 FORMAT ("@    ",A5,"  ticklabel on")
677 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
678 FORMAT ("@    legend on")
679 FORMAT ("@    legend box linestyle 0")
680 FORMAT ("@    s0 legend  ""Angle ",A2,"-",A2,"-",A2,"""")
681 FORMAT ("@target G0.S0")
682 FORMAT ("@type xy")
683 FORMAT ("@    xaxis  label ""Angle ",A2,"-",A2,"-",A2,"(°)""")
684 FORMAT ("@    yaxis  label ""%age""")
685 FORMAT (/,"Writting of Evol-data file: ",A35)
686 FORMAT (28x,A35)
687 FORMAT (f15.3,3x,f15.10,3x,f15.10)
689 FORMAT (/,"Writting of Xmgrace data file: ",A25," and ",A25)
690 FORMAT (31x,A25," and ",A25)
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_ANGLES allocation of ",a15)
647 FORMAT (/,"Writting of OpenDX file(s): ",A40)
648 FORMAT (28x,A40)

END SUBROUTINE WRITE_ANGLES

SUBROUTINE WRITE_DIHEDRALS

USE PARAMETERS

IMPLICIT NONE

Nom1=""
Nom1="angles/dihedral_"

o=1
do i=1, NSP
  do j=1, NSP
    do k=1, NSP
      do l=1, NSP
        if (SUM_ANGD(i,j,k,l) .ne. 0) then
          DATANG=''
          DATANG=Nom1(1:LEN_TRIM(Nom1))//'-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'// &
          TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(l)(1:LEN_TRIM(TL(l)))//'.dat'
          AGRANG=''
          AGRANG=Nom1(1:LEN_TRIM(Nom1))//'-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'// &
          TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(l)(1:LEN_TRIM(TL(l)))//'.agr'
          if (o .eq. 1) then
            write (6, 689) DATANG, AGRANG
            o=o+1
          else
            write (6, 690) DATANG, AGRANG
          endif
          open (unit=15, file=DATANG, action="write", status='unknown')
          open (unit=16, file=AGRANG, action="write", status='unknown')

          write (16, 683) TL(i), TL(j), TL(k), TL(l)
          write (16, 673) xaxis
          write (16, 674) xaxis
          write (16, 675) xaxis
          write (16, 676) xaxis
          write (16, 677) xaxis
          write (16, 684)
          write (16, 673) yaxis
          write (16, 674) yaxis
          write (16, 675) yaxis
          write (16, 676) yaxis
          write (16, 677) yaxis
          write (16, 678)
          write (16, 679)
          write (16, 680) TL(i), TL(j), TL(k), TL(l)
          write (16, 681)
          write (16, 682)

          write (15, '("# Deg[°]",9x,"Dihedral[",a2,",",a2,",",a2,",",a2,"]")') TL(i), TL(j), TL(k), TL(l)
          do m=1, NUMBER_OF_DELTA_ANG
            write (15, 668) (m-0.5)*DELTA_ANG, 100.0*dble(ANGLED(i,j,k,l,m))/dble(SUM_ANGD(i,j,k,l))
            write (16, 668) (m-0.5)*DELTA_ANG, 100.0*dble(ANGLED(i,j,k,l,m))/dble(SUM_ANGD(i,j,k,l))
          enddo
          close(15)
          close(16)
        endif
      enddo
    enddo
  enddo
enddo

if (NS .gt. 1 .and. EVOLOUT) then

  NomSys=""
  NomSys="angles/Evol/Evol-dihedral_"

  o=1
  do i=1, NSP
    do j=1, NSP
      do k=1, NSP
        do l=1, NSP
          if (SUM_ANGD(i,j,k,l) .ne. 0) then
            ANGFILE=''
            ANGFILE=NomSys(1:LEN_TRIM(NomSys))//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))// &
                    '_'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(l)(1:LEN_TRIM(TL(l)))//'.dat'
            open(unit=17, file=ANGFILE, action="write", status='unknown')
            if (o .eq. 1) then
              write (6, 685) ANGFILE
              o=o+1
            else
              write (6, 686) ANGFILE
            endif
            do n=1, NS
              do m=1, NUMBER_OF_DELTA_ANG
                if (SSUM_ANGD(i,j,k,l,n) .ne. 0) then
                  write (17, 687) n*NSBG*DELTA_T/1000, (m-0.5)*DELTA_ANG, &
                  100.0*dble(SANGLED(i,j,k,l,m,n))/dble(SSUM_ANGD(i,j,k,l,n))
                else
                  write (17, 687) n*NSBG*DELTA_T/1000, (m-0.5)*DELTA_ANG, 0.0
                endif
              enddo
            enddo
            close(17)
          endif
        enddo
      enddo
    enddo
  enddo

  o=1
  do i=1, NSP
    do j=1, NSP
      do k=1, NSP
        do l=1, NSP
          if (SUM_ANGD(i,j,k,l) .ne. 0) then
            Nom1=''
            Nom1='Dihedral[°]'
            Nom2=''
            Nom2='t[ps]'
            Nom3=''
            Nom3='di-'//TL(i)(1:LEN_TRIM(TL(i)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))// &
                 '_'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(l)(1:LEN_TRIM(TL(l)))
            SPIND=''
            SPIND='D['//TL(i)(1:LEN_TRIM(TL(i)))//','//TL(j)(1:LEN_TRIM(TL(j)))// &
                  ','//TL(k)(1:LEN_TRIM(TL(k)))//','//TL(l)(1:LEN_TRIM(TL(l)))//']'
            if (o .eq. 1) then
              write (6, 647) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
              o=o+1
            else
              write (6, 648) 'dx/evol/'//Nom3(1:LEN_TRIM(Nom3))//'/'//Nom3(1:LEN_TRIM(Nom3))//'.dx'
            endif
            allocate(DXTAB(NS,NUMBER_OF_DELTA_ANG), STAT=ERR)
            if (ERR .ne. 0) then
              write (6, 001) t_p, "DXTAB"
              STOP
            endif
            do n=1, NS
              do m=1, NUMBER_OF_DELTA_ANG
                if (SSUM_ANGD(i,j,k,l,n) .ne. 0) then
                  DXTAB(n,m)=100.0*dble(SANGLED(i,j,k,l,m,n))/dble(SSUM_ANGD(i,j,k,l,n))
                else
                  DXTAB(n,m)=0.0d0
                endif
              enddo
            enddo
            call DRAWDX(NUMBER_OF_DELTA_ANG, DELTA_ANG, 0.0d0, Nom1, Nom2, Nom3, SPIND)
            deallocate(DXTAB)
          endif
        enddo
      enddo
    enddo
  enddo
  deallocate(SSUM_ANGD)
  deallocate(SANGLED)
endif

deallocate(ANGLED)
deallocate(SUM_ANGD)

668 FORMAT (f10.3,5x,f15.10)
673 FORMAT ("@    ",A5,"  tick on")
674 FORMAT ("@    ",A5,"  tick major size 0.500000")
675 FORMAT ("@    ",A5,"  tick minor size 0.250000")
676 FORMAT ("@    ",A5,"  ticklabel on")
677 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
678 FORMAT ("@    legend on")
679 FORMAT ("@    legend box linestyle 0")
680 FORMAT ("@    s0 legend  ""Dihedral ",A2,"-",A2,"-",A2,"-",A2,"""")
681 FORMAT ("@target G0.S0")
682 FORMAT ("@type xy")
683 FORMAT ("@    xaxis  label ""Dihedral ",A2,"-",A2,"-",A2,"-",A2,"(°)""")
684 FORMAT ("@    yaxis  label ""%age""")
685 FORMAT (/,"Writting of Evol-data file: ",A40)
686 FORMAT (28x,A40)
687 FORMAT (f15.3,3x,f15.10,3x,f15.10)
689 FORMAT (/,"Writting of Xmgrace data file: ",A31," and ",A31)
690 FORMAT (31x,A31," and ",A31)
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_DIHEDRALS allocation of ",a15)
647 FORMAT (/,"Writting of OpenDX file(s): ",A40)
648 FORMAT (28x,A40)

END SUBROUTINE WRITE_DIHEDRALS
