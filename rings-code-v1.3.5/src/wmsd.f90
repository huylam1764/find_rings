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
! Mean square displacement routine
!

SUBROUTINE WRITE_MSD

USE PARAMETERS

IMPLICIT NONE
CHARACTER (LEN=2), DIMENSION(6) :: dir

dir(1)="x"
dir(2)="y"
dir(3)="z"
dir(4)="xy"
dir(5)="xz"
dir(6)="yz"

  call SYSTEM('mkdir -p msd')

  write (6, 590) D2DAT, D2AGR
  write (6, 591) D2nacDAT, D2nacAGR

  open (unit=11, file=D2DAT, action="write", status='unknown')
  open (unit=12, file=D2nacDAT, action="write", status='unknown')
  open (unit=13, file=D2AGR, action="write", status='unknown')
  open (unit=14, file=D2nacAGR, action="write", status='unknown')

  do i=13, 14

    write (i, 675)
    write (i, 677) xaxis
    write (i, 678) xaxis
    write (i, 679) xaxis
    write (i, 680) xaxis
    write (i, 681) xaxis
    write (i, 688)
    write (i, 676)
    write (i, 677) yaxis
    write (i, 678) yaxis
    write (i, 679) yaxis
    write (i, 680) yaxis
    write (i, 681) yaxis
    write (i, 689)
    write (i, 682)
    write (i, 683)

  enddo

  do j=13, 14

  do i=1, NSP

    write (j, 684) i-1, TL(i), Dcte(i)*0.1

  enddo

  enddo

  do j=13, 14

  do i=1, NSP

    write (j, 685) i-1
    write (j, 686)
    do k=1, NS-1

      if (j .eq. 13) write (j, 687) k*NSBG*DELTA_T/1000, D2i(i,k)
      if (j .eq. 14) write (j, 687) k*NSBG*DELTA_T/1000, D2iNAC(i,k)

    enddo

  enddo

  enddo


  write (11, '("#   MSD [At]:",5X)', advance='no')
  write (12, '("# MSDnac[At]:",5x)', advance='no')
  do k=1, NSP
    write (11, '(5x,"MSD[",a2,"]",4x)', ADVANCE='no') TL(k)(1:LEN_TRIM(TL(k)))
    write (12, '(3x,"MSDnac[",a2,"]",3x)', ADVANCE='no') TL(k)(1:LEN_TRIM(TL(k)))
  enddo
  write (11, *)
  write (12, *)

  do k=1, NS-1

    write (11, 674, ADVANCE='no') k*NSBG*DELTA_T/1000
    write (12, 674, ADVANCE='no') k*NSBG*DELTA_T/1000
    do i=1, NSP

      write (11, 674, ADVANCE='no') D2i(i,k)
      write (12, 674, ADVANCE='no') D2iNAC(i,k)

    enddo
    write (11,*)
    write (12,*)

  enddo

  close(11)
  close(12)
  close(13)
  close(14)

  call SYSTEM('mkdir -p msd/dir')

  write (6, 690) D2dirDAT, D2dirAGR
  write (6, 691) D2dirnacDAT, D2dirnacAGR

  open (unit=11, file=D2dirDAT, action="write", status='unknown')
  open (unit=12, file=D2dirnacDAT, action="write", status='unknown')
  open (unit=13, file=D2dirAGR, action="write", status='unknown')
  open (unit=14, file=D2dirnacAGR, action="write", status='unknown')

  do i=13, 14
    write (i, 675)
    write (i, 677) xaxis
    write (i, 678) xaxis
    write (i, 679) xaxis
    write (i, 680) xaxis
    write (i, 681) xaxis
    write (i, 688)
    write (i, 676)
    write (i, 677) yaxis
    write (i, 678) yaxis
    write (i, 679) yaxis
    write (i, 680) yaxis
    write (i, 681) yaxis
    write (i, 689)
    write (i, 682)
    write (i, 683)
  enddo

  do j=13, 14
    l=0
    do i=1, NSP
      do k=1, 6
        if (l .lt. 10) then
          write (j, 702) l, dir(k), TL(i) 
        else
          write (j, 705) l, dir(k), TL(i) 
        endif
        l=l+1
      enddo
    enddo
  enddo

  do j=13, 14

    l=0
    do i=1, NSP

      do m=1, 6

        call CHARINT(Nom, l)
        write (j, *) "@target G0.S"//Nom(2:LEN_TRIM(Nom)) 
        write (j, 686)

        do k=1, NS-1

          if (j .eq. 13) write (j, 687) k*NSBG*DELTA_T/1000, D2dir(i,m,k)
          if (j .eq. 14) write (j, 687) k*NSBG*DELTA_T/1000, D2dirNAC(i,m,k)

        enddo
        l=l+1

      enddo

    enddo

  enddo

  do k=1, NS-1

    write (11, 674, ADVANCE='no') k*NSBG*DELTA_T/1000
    write (12, 674, ADVANCE='no') k*NSBG*DELTA_T/1000
    do i=1, NSP

      do m=1, 6

        write (11, 674, ADVANCE='no') D2dir(i,m,k)
        write (12, 674, ADVANCE='no') D2dirNAC(i,m,k)

      enddo

    enddo
    write (11,*)
    write (12,*)

  enddo

  close(11)
  close(12)
  close(13)
  close(14)

  if (MSDEA) then

    allocate(MSDFILE(NSP), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "MSDFILE"
      STOP
    endif
    allocate(MSDFAGR(NSP), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "MSDFAGR"
      STOP
    endif
    allocate(MSDnacFILE(NSP), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "MSDnacFILE"
      STOP
    endif
    allocate(MSDnacFAGR(NSP), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "MSDnacFAGR"
      STOP
    endif

    do i=1, NSP

      MSDFILE(i)='msd/atoms/msd-'//TL(i)(1:LEN_TRIM(TL(i)))//'.dat'
      MSDFAGR(i)='msd/atoms/msd-'//TL(i)(1:LEN_TRIM(TL(i)))//'.agr'
      MSDnacFILE(i)='msd/atoms/msd-'//TL(i)(1:LEN_TRIM(TL(i)))//'-nac.dat'
      MSDnacFAGR(i)='msd/atoms/msd-'//TL(i)(1:LEN_TRIM(TL(i)))//'-nac.agr'

    enddo

    call SYSTEM('mkdir -p msd/atoms')
    write (6, 692) MSDFAGR(1), MSDnacFAGR(1)
    do i=2, NSP
      write (6, 693) MSDFAGR(i), MSDnacFAGR(i)
    enddo

    do i=1, NSP

      open (unit=12+i, file=MSDFAGR(i), action="write", status='unknown')
      open (unit=13+i, file=MSDnacFAGR(i), action="write", status='unknown')

      do j=0, 1
        write (12+i+j, 675)
        write (12+i+j, 677) xaxis
        write (12+i+j, 678) xaxis
        write (12+i+j, 679) xaxis
        write (12+i+j, 680) xaxis
        write (12+i+j, 681) xaxis
        write (12+i+j, 688)
        write (12+i+j, 676)
        write (12+i+j, 677) yaxis
        write (12+i+j, 678) yaxis
        write (12+i+j, 679) yaxis
        write (12+i+j, 680) yaxis
        write (12+i+j, 681) yaxis
        write (12+i+j, 689)
        write (12+i+j, 682)
        write (12+i+j, 683)
        write (12+i+j, 697)
      enddo

      l=0
      do k=1, NA

        call CHARINT(Nom, k)
        call CHARINT(Nom2, l)
        write (12+i, *) "@    s",Nom2(2:LEN_TRIM(Nom2))," legend  ""msd[",TL(i)(1:LEN_TRIM(TL(i))),Nom(2:LEN_TRIM(Nom)),"]"""
        write (13+i, *) "@    s",Nom2(2:LEN_TRIM(Nom2))," legend  ""msd[",TL(i)(1:LEN_TRIM(TL(i))),Nom(2:LEN_TRIM(Nom)),"]"""
        l=l+1

      enddo

      do m=0, 1

      l=0
      do k=1, NA

        if (LOT(k) .eq. i) then

          call CHARINT(Nom, l)
          write (12+i+m, *) "@target G0.S"//Nom(2:LEN_TRIM(Nom)) 
          write (12+i+m, 686)
          do j=1, NS-1

            if (m .eq. 0) write (12+i, 687) j*NSBG*DELTA_T/1000, D2ij(j,i,k)/(NS-j)
            if (m .eq. 1) write (13+i, 687) j*NSBG*DELTA_T/1000, D2ijNAC(j,i,k)

          enddo
          l=l+1

        endif

      enddo

      enddo

      close(12+i)
      close(13+i)

    enddo

    write (6, 692) MSDFILE(1), MSDnacFILE(1)
    do i=2, NSP

      write (6, 693) MSDFILE(i), MSDnacFILE(i)

    enddo

    do i=1, NSP

      open (unit=12+i, file=MSDFILE(i), action="write", status='unknown')
      open (unit=13+i, file=MSDnacFILE(i), action="write", status='unknown')

      do m=0, 1

        write (12+i+m, 694, ADVANCE='no')
        do k=1, NA

          if (LOT(k) .eq. i) then

            write (12+i+m, 695, ADVANCE='no') k

          endif

        enddo
        write (12+i+m, *)

        do j=1, NS-1

          write (12+i+m, 674, ADVANCE='no') j*NSBG*DELTA_T/1000
          do k=1, NA

            if (LOT(k) .eq. i) then

            if (m .eq. 0) then ! write (12+i, 674, ADVANCE='no') D2ij(k,i,j)/(NS-j+1)

!              write (6,'("0 : ",f9.6,1x,I4,1x,I4,1x,I4)') D2ij(k,i,j)/(NS-j+1), i, j, k
              write (12+i, 674, ADVANCE='no') D2ij(j,i,k)/(NS-j)

            elseif (m .eq. 1) then !write (13+i, 674, ADVANCE='no') D2ijNAC(k,i,j)

!              write (6,'("1 : ",f9.6,1x,I4,1x,I4,1x,I4)') D2ijNAC(k,i,j), i, j, k
              write (13+i, 674, ADVANCE='no') D2ijNAC(j,i,k)

            endif

            endif

          enddo

        write (12+i+m, *)

        enddo

      enddo

      close(12+i)
      close(13+i)

    enddo

    deallocate(D2ijNAC)
    deallocate(MSDFILE)
    deallocate(MSDFAGR)
    deallocate(MSDnacFILE)
    deallocate(MSDnacFAGR)


  endif

deallocate(Dcte)
deallocate(D2i)
deallocate(D2iNAC)
deallocate(D2dir)
deallocate(D2dirNAC)

if (allocated(FULLVEL)) then

  open (unit=10, file="msd/drift-other.dat", action='write', status='unknown')
  write (10, '("# Total drift of the center of mass (m/s) on x, y and z")')
  write (10, '("# Calculation done using the velocities found in the msf/trj files")')
  write (10, '("#")')
  write (10, '("#",4x,"t[ps]",11x,"(x)",14x,"(y)",14x,"(z)")')
  do i=1, NS-1
    write (10, 703) i*NSBG*DELTA_T/1000, MDRIFT(1,i), MDRIFT(2,i), MDRIFT(3,i)
  enddo

  close(10)

  deallocate(MDRIFT)
  deallocate(FULLVEL)

endif

open (unit=11, file="msd/drift.dat", action='write', status='unknown')
write (11, '("# Total drift of the center of mass (m/s) on x, y and z")')
write (11, '("#")')
write (11, '("#",4x,"t[ps]",11x,"(x)",14x,"(y)",14x,"(z)")')
do i=1, NS-1
  write (11, 703) i*NSBG*DELTA_T/1000, DRIFT(1,i), DRIFT(2,i), DRIFT(3,i)
enddo

close(11)
deallocate(DRIFT)

open (unit=13, file="msd/corrections.dat", action='write', status='unknown')
write (13, '("# Total correction applied during the MSD calculaton on x,y and z directions")')
write (13, '("#")')
write (13, '("#",4x,"t[ps]")', advance='no')
write (13, '(11x,"(x)",14x,"(y)",14x,"(z)")')
do i=1, NS-1

  write (13, '(f12.6)', advance='no') i*NSBG*DELTA_T/1000
  do j=1, 3
    write (13, '(2x,f15.10)', advance='no') COR(j,i)
  enddo
  write (13,*)

enddo

close(13)

deallocate(COR)

674 FORMAT (1x,f20.10)
675 FORMAT ("@    xaxis  label ""Time [ps]""")
676 FORMAT ("@    yaxis  label ""msd [\cE\C\S2\N]""")
677 FORMAT ("@    ",A5,"  tick on")
678 FORMAT ("@    ",A5,"  tick major size 0.500000")
679 FORMAT ("@    ",A5,"  tick minor size 0.250000")
680 FORMAT ("@    ",A5,"  ticklabel on")
681 FORMAT ("@    ",A5,"  ticklabel char size 0.800000")
682 FORMAT ("@    legend on")
683 FORMAT ("@    legend box linestyle 0")
684 FORMAT ("@    s",I1," legend  ""msd[",A2,"] with D= ",ES11.4," cm\S2\Ns\S-1\N""")
685 FORMAT ("@target G0.S",I1)
686 FORMAT ("@type xy")
687 FORMAT (f10.3,5x,f15.10)
688 FORMAT ("@    xaxes scale Logarithmic")
689 FORMAT ("@    yaxes scale Logarithmic")
590 FORMAT (/,"Writting of Xmgrace data files: ",A15," and ",A15)
591 FORMAT (32x,A15," and ", A15)
690 FORMAT (/,"Writting of Xmgrace data files: ",A21," and ",A21)
691 FORMAT (32x,A21," and ", A21)
692 FORMAT (/,"Writting of MSD/Atoms .agr files: ",A20," and ", A24)
693 FORMAT (34x,A20," and ", A24)
694 FORMAT ("#",15x)
695 FORMAT (6x,I5,5x)
697 FORMAT ("@    legend char size 0.5000000")
!700 FORMAT (32x,A15," and ",A15)
702 FORMAT ("@    s",I1," legend  ""msd(",A2,")[",A2,"]""")
705 FORMAT ("@    s",I2," legend  ""msd(",A2,")[",A2,"]""")
703 FORMAT (f12.3,5x,f15.10,2x,f15.10,2x,f15.10)
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_MSD allocation of ",a15)

END SUBROUTINE WRITE_MSD
