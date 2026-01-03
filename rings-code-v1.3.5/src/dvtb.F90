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

SUBROUTINE DVTBOX

!
! Create a superlattice - primitive and strong rings analysis
! Size of the superlattice will be NBX*NBX*NBX with NBX >= 3
!

USE PARAMETERS
USE EXTRA

INTEGER, DIMENSION(:), ALLOCATABLE :: TLOT

  NSUB=NSUB+1
  NAME_SUB(NSUB) = "Add Boxes"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB)=COUNTER

! Set the size of the superlattice
NBX=5

NNA=NBX**3*NA

allocate(TLOT(NNA), STAT=ERR)
if (ERR .ne. 0) then
    write (6, 001) t_p, "TLOT"
  STOP
endif

allocate(NFULLPOS(NNA,3,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NFULLPOS"
  STOP
endif

!open (unit=200, file='big.xyz', action='write', status='unknown')
!write (200, *) NNA
!write (200, *)

do i=1, NS

  n=0

  do j=0, NBX-1

    do k=0, NBX-1

      do l=0, NBX-1

        x=j*lvect(1,1)+k*lvect(2,1)+l*lvect(3,1)
        y=j*lvect(1,2)+k*lvect(2,2)+l*lvect(3,2)
        z=j*lvect(1,3)+k*lvect(2,3)+l*lvect(3,3)

        do m=1, NA

          n=n+1
          NFULLPOS(n,1,i)=FULLPOS(m,1,i)+x
          NFULLPOS(n,2,i)=FULLPOS(m,2,i)+y
          NFULLPOS(n,3,i)=FULLPOS(m,3,i)+z
          TLOT(n)=LOT(m)
!          write (200, '(a2,3(3x,f15.10))') TL(LOT(m)), NFULLPOS(n,1,i), NFULLPOS(n,2,i), NFULLPOS(n,3,i)
        enddo

      enddo

    enddo

  enddo

enddo

!close (200)
NNP=(NBX**2 + NBX**2/2 - 1)*NA

! To give its new shape to the MD box
do i=1, 3
  modv(i)=modv(i)*NBX
  do j=1, 3
    lvect(i,j)=lvect(i,j)*NBX
  enddo
enddo

call DISTMTX(NNA, TLOT, 1)

deallocate(TLOT)
if (.not.DEBUGST) deallocate(NFULLPOS)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)

#ifdef MPI

TIME_PANEL(NSUB-1) = COUNTER - TIME_PANEL(NSUB-1)
NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB-1),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
  TIME_PANEL(NSUB-1)=NOA-TIME_PANEL(NSUB)
endif

#else

TIME_PANEL(NSUB-1) = COUNTER - TIME_PANEL(NSUB-1) - TIME_PANEL(NSUB)

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DVTB allocation of ",a15)

END SUBROUTINE
