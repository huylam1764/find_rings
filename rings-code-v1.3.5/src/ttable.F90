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

SUBROUTINE TIME_TABLE

!
! Outputting of CPU times
!

USE PARAMETERS

  TIME_TOT = 0.0d0
  do i=1, NSUB

    REAL_TIME(i) = dble(TIME_PANEL(i)) / dble(RATE_COUNT)
    TIME_TOT=TIME_TOT+REAL_TIME(i)

  enddo

  do i=1, NSUB

    PERCENT(i) = REAL_TIME(i)*100.0d0/TIME_TOT

  enddo

  open (unit=10, file=NOM_TIME, action="write", status='unknown')

  write (10, 709) sdate(7:8), sdate(5:6), sdate(1:4), stime(1:2), stime(3:4), stime(5:6), szone(1:3), szone(4:5)
  write (10, *)

#ifdef MPI
  write (6, *)
  write (10, 704)
  write (6, 704)
  write (10, *)
  write (6, *)
  write (10, 708)
  write (6, 708)
  write (10, '(30x,"MPI run - Using ",I2," CPU in //")') n_p
  write (6, '(30x,"MPI run - Using ",I2," CPU in //")') n_p
  write (10, '(20x,"The given times are obtained by summing the ones from each CPU")')
  write (6, '(20x,"The given times are obtained by summing the ones from each CPU")')
  write (10, 708)
  write (6, 708)
  write (10, *)
  write (6, *)
  write (10, 705)
  write (6, 705)
  write (10, *)
  write (6, *)
  write (10, 706) "Total time for the calculation", TIME_TOT, 100.00, TIME_TOT/n_p, 100.00/n_p
  write (6, 706) "Total time for the calculation", TIME_TOT, 100.00, TIME_TOT/n_p, 100.00/n_p
  write (10, *)
  write (6, *)
  do i=1, NSUB

    write (10, 706) NAME_SUB(i), REAL_TIME(i), PERCENT(i), REAL_TIME(i)/n_p, PERCENT(i)/n_p
    write (6, 706) NAME_SUB(i), REAL_TIME(i), PERCENT(i), REAL_TIME(i)/n_p, PERCENT(i)/n_p

  enddo
  write (10, 707)
  write (6, 707)
#else
  write (6, *)
  write (10, 700)
  write (6, 700)
  write (10, *)
  write (6, *)
  write (10, 701)
  write (6, 701)
  write (10, 703)
  write (6, 703)
  write (10, *)
  write (6, *)
  write (10, 702) "Total time for the calculation", TIME_TOT, 100.00
  write (6, 702) "Total time for the calculation", TIME_TOT, 100.00
  write (10, *)
  write (6, *)
  do i=1, NSUB

    write (10, 702) NAME_SUB(i), REAL_TIME(i), PERCENT(i)
    write (6, 702) NAME_SUB(i), REAL_TIME(i), PERCENT(i)

  enddo
  write (10, 703)
  write (6, 703)
#endif

  write (10, 710) edate(7:8), edate(5:6), edate(1:4), etime(1:2), etime(3:4), etime(5:6), ezone(1:3), ezone(4:5)

  close (10)

700 FORMAT ("------------------------ WallTime by Subroutine -----------------------")
701 FORMAT (13x,"Subroutine",13x,"|",6x,"Time (s)",7x,"|",5x,"%age")
702 FORMAT (1x,A30,5x,"|",2x,f17.2,2x,"|",4x,f6.2)
703 FORMAT ("-----------------------------------------------------------------------")
704 FORMAT ("------------------------------------- WallTime by Subroutine ----------------------------------------")
705 FORMAT (13x,"Subroutine",13x,"|",6x,"Time (s)",7x,"|",5x,"%age",2x,"|| ","  Time/CPU (s) ","|",3x,"%age/CPU ")
706 FORMAT (1x,A30,5x,"|",2x,f17.2,2x,"|",3x,f6.2,2x,"||",4x,f8.2,4x,"|",3x,f6.2)
707 FORMAT ("-----------------------------------------------------------------------------------------------------")
708 FORMAT ("#####################################################################################################")
709 FORMAT (/,5X,"Started on ",2(A2,"/"),A4," at ",2(A2,":"),A2," MET ",A3,":",A2," from GMT")
710 FORMAT (/,5X,"Stopped on ",2(A2,"/"),A4," at ",2(A2,":"),A2," MET ",A3,":",A2," from GMT")

END SUBROUTINE
