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

SUBROUTINE RINGS_PROP4(RPT, TPRNG)

!
! Advanced properties from ring statistics part 4
!

USE PARAMETERS

INTEGER, INTENT(IN) :: RPT

CHARACTER (LEN=3), INTENT(IN) :: TPRNG

! S(q) for all atoms members of Size n-membered rings
! This has to be done size of rings by size of rings
! We start with the allocation of the tabs to store the results

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  call CHARINT(Nom, RPT)
  NSUB = NSUB+1
  NTSUB = NTSUB+1
  NAME_SUB(NSUB) = "    RP4: s(q) atoms in n-rings "//Nom(2:LEN_TRIM(Nom))//" "//TPRNG
  TIME_PANEL(NSUB) = COUNTER

! Separate particles by ring size 

  if (TPRNG .eq. 'red') then
    call PREPARTS(NRING, 0)
  else
    call PREPARTS(NIRR, 1)
  endif

! If not then we have to prepare S(k) run
if (.not.RING_P2 .and. .not.RING_P3) then
  call COMP_Q_VAL_FULL
endif

! and then we need to allocate data to store the results

allocate(FULLSQ(TAILLD,NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-2), RPT, "FULLSQ"
  STOP
endif
allocate(FULLSQP(TAILLD,NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-2), RPT, "FULLSQP"
  STOP
endif
allocate(FULLFZQ(TAILLD,NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-2), RPT, "FULLFZQ"
  STOP
endif
allocate(FULLBTQ(TAILLD,NUMBER_OF_Q_POINTS,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB-2), RPT, "FULLBTQ"
  STOP
endif
FULLSQ(:,:)=0.0d0
FULLSQP(:,:,:,:)=0.0d0
FULLFZQ(:,:,:,:)=0.0d0
FULLBTQ(:,:,:)=0.0d0

do o=3, TAILLD

if (SPOS(o) .ne. 0) then

  call SQKRNG(o)

  do j=1, NUMBER_OF_Q_POINTS

    FULLSQ(o,j)=S(j)
    do k=1, NSP
    do l=1, NSP
      FULLSQP(o,j,k,l)=Sij(j,k,l)
      FULLFZQ(o,j,k,l)=FZSij(j,k,l)
    enddo
    enddo
    if (NSP .eq. 2) then
      do k=1, 3
        FULLBTQ(o,j,k)=BTij(j,k)
      enddo
    endif
  enddo
  deallocate(S)
  deallocate(Sij)
  deallocate(FZSij)
  if (NSP .eq. 2) deallocate(BTij)

endif

enddo

deallocate(SPOS)
deallocate(NPOS)
deallocate(SPPOS)
deallocate(PPOS)

if (.not. RING_P5) then
  deallocate(degeneracy)
  deallocate(qvectx)
  deallocate(qvecty)
  deallocate(qvectz)
  deallocate(modq)
endif

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI
  NOA=0
  call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) TIME_PANEL(NSUB)=NOA
#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ",a15," ",i3," allocation of ",a15)

END SUBROUTINE

SUBROUTINE PREPARTS(NANN, IDNANN)

USE PARAMETERS

INTEGER :: IDA
INTEGER, INTENT(IN) :: IDNANN

INTEGER, DIMENSION(TAILLD,NS), INTENT(IN) :: NANN

allocate(PPOS(NS,TAILLD,NA))
if (ERR .ne. 0) then
   write (6, 001) t_p, "PPOS"
  STOP
endif
allocate(NPOS(NS,TAILLD))
if (ERR .ne. 0) then
   write (6, 001) t_p, "NPOS"
  STOP
endif
allocate(SPOS(TAILLD))
if (ERR .ne. 0) then
   write (6, 001) t_p, "SPOS"
  STOP
endif
allocate(SPPOS(TAILLD,NSP))
if (ERR .ne. 0) then
   write (6, 001) t_p, "SPPOS"
  STOP
endif

SPOS(:)=0
SPPOS(:,:)=0.0d0
NPOS(:,:)=0
PPOS(:,:,:)=0

do m=1, NS
do n=3, TAILLD

  do k=1, NANN(n,m)

    if (k .eq. 1) then

      do l=1, n

! IDNANN=0 for all 'reducible' rings
        if (IDNANN .eq. 0) then
          IDA=RINGORD(n,k,l,m)
        else
! IDNANN=1 for 'irreducible' rings
          IDA=RINGORD(n,LIRR(n,k,m),l,m)
        endif
        PPOS(m,n,l)=IDA
        NPOS(m,n)=NPOS(m,n)+1
        SPPOS(n,LOT(IDA))=SPPOS(n,LOT(IDA))+1.0d0

      enddo

    else

      do l=1, n

! IDNANN=0 for all 'reducible' rings
        if (IDNANN .eq. 0) then
          IDA=RINGORD(n,k,l,m)
        else
! IDNANN=1 for 'irreducible' rings
          IDA=RINGORD(n,LIRR(n,k,m),l,m)
        endif

        do i=1, NPOS(m,n)
          if (PPOS(m,n,i) .eq. IDA) goto 003
        enddo

        NPOS(m,n)=NPOS(m,n)+1
        PPOS(m,n,NPOS(m,n))=IDA
        SPPOS(n,LOT(IDA))=SPPOS(n,LOT(IDA))+1.0d0

        003 continue

      enddo

    endif

  enddo

  SPOS(n)=SPOS(n)+NPOS(m,n)

enddo
enddo

do n=3, TAILLD
do j=1, NSP
SPPOS(n,j)=SPPOS(n,j)/NS
enddo
enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," PREPARTS allocation of ",a15)

END SUBROUTINE

