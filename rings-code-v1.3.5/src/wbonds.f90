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
! Bond properties output routine
!

SUBROUTINE WRITE_BONDS

USE PARAMETERS

IMPLICIT NONE

  write (6, 641) BONDS
  call SYSTEM('mkdir -p bonds')

  open(unit=30, file=BONDS, action="write", status='unknown')

  write (30, 642) Gr_cutoff
  write (6, 642) Gr_cutoff
  do i=1, NSP
    write (30, 644) TL(i), dble(SA_COUNT(i))/NS/NBSPBS(i)
    write (6, 644) TL(i), dble(SA_COUNT(i))/NS/NBSPBS(i)
    if (SA_COUNT(i) .ne. 0) then
      do j=1, NSP
        write (30, 646) TL(i), TL(j), Gr_CUT(i,j), &
        dble(MA_COUNT(i,j))/NS/NBSPBS(i), dble(MA_COUNT(i,j))*100.0/SA_COUNT(i)
        write (6, 646) TL(i), TL(j), Gr_CUT(i,j), &
        dble(MA_COUNT(i,j))/NS/NBSPBS(i), dble(MA_COUNT(i,j))*100.0/SA_COUNT(i)
      enddo
    else
      do j=1, NSP
        write (30, 646) TL(i), TL(j), Gr_CUT(i,j), &
        dble(MA_COUNT(i,j))/NS/NBSPBS(i), 0.0d0
        write (6, 646) TL(i), TL(j), Gr_CUT(i,j), &
        dble(MA_COUNT(i,j))/NS/NBSPBS(i), 0.0d0
      enddo
    endif
  enddo

  write (30, 657)

  do i=1, NSP

    write(30, 660) TL(i)
    write(30, '(1x)', advance='NO')
    do j=1, NSP
      write (30, 656, advance='NO') TL(j)
    enddo
    write(30, *)
    write(30, *)

    if (NS .eq. 1) then
      do j=1, TOT_GSA(i)
!      if (100.0d0*(dble(NUM_GSA(i,j))/dble(TGSA(i))) .gt. 1.0)then
        write (30, '(A)', advance='no') LISTE_GEOMSA(i,j)(1:LEN_TRIM(LISTE_GEOMSA(i,j)))
        write (30, 658) NUM_GSA(i,j)/dble(NS), & 
        100.0d0*(dble(NUM_GSA(i,j))/dble(TGSA(i)))
!        endif
      enddo
    else
      do j=1, TOT_GSA(i)
!      if (100.0d0*(dble(NUM_GSA(i,j))/dble(TGSA(i))) .gt. 1.0)then
        write (30, '(A)', advance='no') LISTE_GEOMSA(i,j)(1:LEN_TRIM(LISTE_GEOMSA(i,j)))
        write (30, 696) NUM_GSA(i,j)/dble(NS), ECT_GEOMSA(i,j), & 
        100.0d0*(dble(NUM_GSA(i,j))/dble(TGSA(i))), 100.0d0*(ECT_GEOMSA(i,j)*NS/dble(TGSA(i)))
!        endif
      enddo
    endif

    write(30, *)
    do j=1, NSP

      if (j.ne.i) then 

        if (EDGETA(i,j).ne.0 .or. CORTA(i,j).ne.0) then

          write(30, 661)
          write (30, 662) TL (j)
          if (NS .eq. 1) then

        write (30, 664) EDGETA(i,j)/dble(NS), 100.0d0*(dble(EDGETA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))
        write (30, 663) CORTA(i,j)/dble(NS), 100.0d0*(dble(CORTA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))

            if (DEFTA(i,j) .ne. 0) then 

        write (30, 665) DEFTA(i,j)/dble(NS), 100.0d0*(dble(DEFTA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))

            endif

          else

            p1= 100.0d0*(dble(EDGETA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))
            p2= 100.0d0*ETYPEA(i,j)/((EDGETA(i,j)+CORTA(i,j))/NS)
            write (30, 667) EDGETA(i,j)/dble(NS), ETYPEA(i,j), p1, p2
            p1= 100.0d0*(dble(CORTA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))
            p2= 100.0d0*CTYPEA(i,j)/((EDGETA(i,j)+CORTA(i,j))/NS)
            write (30, 666) CORTA(i,j)/dble(NS), CTYPEA(i,j), p1, p2

            if (DEFTA(i,j) .ne. 0) then

              p1= 100.0d0*(dble(DEFTA(i,j))/dble(EDGETA(i,j)+CORTA(i,j)))
              p2= 100.0d0*DETYPEA(i,j)/DEFTA(i,j)/dble(NS)
              write (30, 668) DEFTA(i,j)/dble(NS), DETYPEA(i,j),  p1, p2

            endif

          endif

        endif

        if (TDA(i,j) .ne. 0) then

          if (NS .eq. 1) then

            write (30, *)
            write (30, 692) TDA(i,j)
            write (30, 694) dble(TDA(i,j)-2*EDGETA(i,j))/NS, 2.0d0*dble(EDGETA(i,j))/NS
            p1=100.0d0*dble(TDA(i,j)-2*EDGETA(i,j))/TDA(i,j)
            p2=100.0d0*2.0d0*dble(EDGETA(i,j))/TDA(i,j)
            write (30, 695) p1, p2

          else

            write (30, *)
            write (30, 693) dble(TDA(i,j))/NS, ETDA(i,j)
            write (30, 694) dble(TDA(i,j)-2*EDGETA(i,j))/NS, 2*dble(EDGETA(i,j))/NS
            p1=100.0d0*dble(TDA(i,j)-2*EDGETA(i,j))/TDA(i,j)
            p2=100.0d0*2.0d0*dble(EDGETA(i,j))/TDA(i,j)
            write (30, 695) p1, p2

          endif

        endif

      endif

    enddo
    write(30, *)

  enddo

  if (NS.gt.1 .and. EVOLOUT) then

    allocate(EvolES(NL+2), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "EvolES"
      STOP
    endif
    allocate(EvolCS(NL+2), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "EvolCS"
      STOP
    endif

    m=1
    do j=1, NSP-1

      do k=j+1, NSP

        EvolCS(m)='bonds/Evol-CS-'//TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'.dat'
        EvolCS(m+1)='bonds/Evol-CS-'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
        EvolES(m)='bonds/Evol-ES-'//TL(j)(1:LEN_TRIM(TL(j)))//'_'//TL(k)(1:LEN_TRIM(TL(k)))//'.dat'
        EvolES(m+1)='bonds/Evol-ES-'//TL(k)(1:LEN_TRIM(TL(k)))//'_'//TL(j)(1:LEN_TRIM(TL(j)))//'.dat'
        m=m+2

      enddo

    enddo

    write (6, 689)
    m=1
    do j=1, NSP-1

      do k=j+1, NSP

        if (EDGETA(j,k).ne.0 .and. CORTA(j,k).ne.0) then

          open (unit=20, file=EvolCS(m), action="write", status='unknown')
          open (unit=21, file=EvolES(m), action="write", status='unknown')
          do i=1, NS

      write (20, 691) i*NSBG*DELTA_T/1000, 100.0d0*(dble(EDGEA(j,k,i))/dble(EDGEA(j,k,i)+CORNERA(j,k,i)))
      write (21, 691) i*NSBG*DELTA_T/1000, 100.0d0*(dble(CORNERA(j,k,i))/dble(EDGEA(j,k,i)+CORNERA(j,k,i)))

          enddo
          close(21)
          close(22)

        endif
        if (EDGETA(k,j).ne.0 .and. CORTA(k,j).ne.0) then

          open (unit=22, file=EvolCS(m+1), action="write", status='unknown')
          open (unit=23, file=EvolES(m+1), action="write", status='unknown')
          do i=1, NS

      write (22, 691) i*NSBG*DELTA_T/1000, 100.0d0*(dble(EDGEA(k,j,i))/dble(EDGEA(k,j,i)+CORNERA(k,j,i)))
      write (23, 691) i*NSBG*DELTA_T/1000, 100.0d0*(dble(CORNERA(k,j,i))/dble(EDGEA(k,j,i)+CORNERA(k,j,i)))

          enddo
          close(22)
          close(23)

        endif

        m=m+2

      enddo

    enddo

    deallocate(EvolES)
    deallocate(EvolCS)

  endif

deallocate(EDGETA)
deallocate(CORTA)
deallocate(DEFTA)
deallocate(TDA)
deallocate(NUM_GSA)
deallocate(LISTE_GEOMSA)
!deallocate(TOT_GEOMSA)
deallocate(TOT_GSA)
deallocate(TGSA)
deallocate(MA_COUNT)
if (NS .gt. 1) then
  deallocate(TOT_GEOMSA)
  deallocate(ECT_GEOMSA)
  deallocate(ETDA)
  deallocate(ETYPEA)
  deallocate(CTYPEA)
  deallocate(DETYPEA)
  deallocate(CORNERA)
  deallocate(EDGEA)
  deallocate(DEFA)
  deallocate(TDSA)
endif

641 FORMAT (/,"Writting of bonding properties file: ",A19)
642 FORMAT (/, "Existence of a bond between two atoms i (α) and j (β)", &
            /, "if the two following conditions are verified:", &
            /, "    1) Dij < first minimum of the total RDF (",f10.7", Å )", &
            /, "    2) Dij < rcut(α,β)\n")
644 FORMAT (/,"Averaged coordination number (total) for ",A2,": ",f12.6)
646 FORMAT ("Averaged coordination number ",A2,"-",A2," (Rcut[α,β]= ",f10.7,"): ",f10.6," or ",f6.2,"%")
656 FORMAT (1x,A2)
657 FORMAT (/,"Local structural environments = f(Rcut[α,β]):")
658 FORMAT (5x,f9.2,5x,f9.2,"%")
696 FORMAT (5x,f9.2,1x,"+/-",f9.2,5x,f9.2,"%",1x,"+/-",f9.2,"%")
660 FORMAT (/,"Configurations for the ",A2," atom:"/)
661 FORMAT ("Edge/Corner-Sharing links ratio:")
662 FORMAT ("With the ",A2," atom:")
663 FORMAT ("Corner-Sharing: ",f9.2,5x,"or ",f6.2,"%")
664 FORMAT ("Edge-Sharing  : ",f9.2,5x,"or ",f6.2,"%")
665 FORMAT ("With ",f6.2," so ",f6.2,"% in bound deffects")
666 FORMAT ("Corner-Sharing: ",f6.2,5x,"sigma= ",f9.6,"  so ",f6.2,"% sigma= ",f9.6)
667 FORMAT ("Edge-Sharing  : ",f6.2,5x,"sigma= ",f9.6,"  so ",f6.2,"% sigma= ",f9.6)
668 FORMAT ("with ",f6.2," sigma= ",f9.6,"  so ",f6.2,"% sigma= ",f9.6," in bound deffects")
689 FORMAT (/,"Writting of ES/CS evolution data files: bonds/Evol-CS*.dat and bonds/Evol-ES*.dat")
691 FORMAT (f15.3,5x,f15.10)
692 FORMAT ("Number of tetrahedra: ",I5)
693 FORMAT ("Number of tetrahedra: ",f10.6," sigma= ",f9.6)
694 FORMAT ("Corner-sharing tetrahedra: ",f12.6," and edge-sharing tetrahedra: ",f10.6)
695 FORMAT ("Which gives Td(CS): ",f6.2," %  and Td(ES): ",f6.2," %") 
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_BONDS allocation of ",a15)

END SUBROUTINE WRITE_BONDS
