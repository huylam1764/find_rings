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

SUBROUTINE TO_READ_MSF

!
! Lecture of atom types and coordinates - FIREBALL files
! Lecture des types d'atomes et des coordonées
!

USE PARAMETERS

IMPLICIT NONE
LOGICAL :: isok

NSTP=(LAST_INDEX-FIRST_INDEX)/NSBG
if (FIRST_INDEX+NSTP*NSBG .gt. LAST_INDEX) then
  if (t_p .eq. 0) write (6, 002) NSBG
  STOP
endif

allocate(LMSF(NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "LMSF"
  STOP
endif

do NOS=1, NS

  INDEXMSF = FIRST_INDEX + (NOS-1)*NSBG
  call CHARINT(MSF_F, INDEXMSF)
  LMSF(NOS)='data/'//MSF_ROOT(1:14-LEN_TRIM(MSF_F))//MSF_F(2:LEN_TRIM(MSF_F))//'.msf'
  inquire (file=LMSF(NOS), exist=isok)
  if (.not.isok) then
    write (6, 003) t_p, LMSF(NOS)
    STOP
  endif

enddo

open (unit=15, file=NOM_FILE, action="write", status='unknown')

call WRITE_ANI

close(15)

deallocate(LMSF)

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," TO_READ_MSF allocation of ",a15)
002 FORMAT (/," Input problem, please check the MSF files spacing parameter =",i4,/,"Exiting ...")
003 FORMAT ("Error: MSF file does not exist :: node ",i3," Check file ",a50,/,"Exiting ...")

END SUBROUTINE


SUBROUTINE READ_MSF(STEP_TO_READ)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: STEP_TO_READ

!do STEP_TO_READ=1, NS

open (unit=12, file=LMSF(STEP_TO_READ), action="read", status='old')
!read (12, *) NUMBER_OF_A
read (12, 302) NUMBER_OF_A

if (NUMBER_OF_A /= NA) then

  write (6, 303) LMSF(STEP_TO_READ)
  STOP

endif

read (12, *)
!  do NOA=1, 6
!  read (12, *)            ! for MSF2
!  enddo
!  read (10, 304) BOX_S(1), BOX_S(2), BOX_S(3)
!  if ( BOX_S(1) /= moda .or. BOX_S(2) /= modb .or. BOX_S(3) /= modc) then

!    write (6, 305) NOM_MSF
!    STOP

!  endif

read (12, *)

do NOA=1, NA

  read (12, *) NOB, TAB_OF_TYPE(NOA), POS_OF_ATOMS(NOA,1), POS_OF_ATOMS(NOA,2), POS_OF_ATOMS(NOA,3)
  if (ATOMIC_UNITS) then
    do NOB=1, 3
      POS_OF_ATOMS(NOA,NOB)= POS_OF_ATOMS(NOA,NOB) * AU_TO_ANG
    enddo
  endif
!  FULLPOS(NOA,1,STEP_TO_READ)=POS_OF_ATOMS(NOA,1)
!  FULLPOS(NOA,2,STEP_TO_READ)=POS_OF_ATOMS(NOA,2)
!  FULLPOS(NOA,3,STEP_TO_READ)=POS_OF_ATOMS(NOA,3)

enddo

#ifndef MPI

read (12, *)
do NOA=1, NA

  read (12, *) NOB, Nom, FULLVEL(NOA,1,STEP_TO_READ), FULLVEL(NOA,2,STEP_TO_READ), FULLVEL(NOA,3,STEP_TO_READ)

enddo

Nom=""

#endif

close(12)

302 FORMAT (18x,I4)
303 FORMAT (/,"Err --> The number of atom has changed see file: ",A22,/)
!304 FORMAT (22x,f11.8,1x,f11.8,1x,f11.8)
!305 FORMAT (/,"Err --> The box size has changed see file: ",A17,/)
!306 FORMAT (9x,A2,1x,f10.7,1x,f10.7,1x,f10.7)

END SUBROUTINE READ_MSF

SUBROUTINE WRITE_ANI

USE PARAMETERS

IMPLICIT NONE

INTEGER :: STEP_TO_WRITE

allocate(POS_OF_ATOMS(NA,3), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "POS_OF_ATOMS"
  STOP
endif

allocate(POA(NA,3), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "POA"
  STOP
endif

allocate(POA2(NA,3), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "POA2"
  STOP
endif

call READ_MSF(1)
write (15, *) NA
write (15, *)
do NOA=1, NA

  do NOB=1, 3

    POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)
    POA2(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)

  enddo
  write(15, 002) TAB_OF_TYPE(NOA), POA(NOA,1), POA(NOA,2), POA(NOA,3)

enddo


do STEP_TO_WRITE=1, NS-1

  call READ_MSF(STEP_TO_WRITE+1)

  do NOA=1, NA

    call CALCRIJ(NOA, NOA, -1, -1)
    do NOB=1, 3

      POA2(NOA,NOB)=POA2(NOA,NOB)+Rij(NOB)
      POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)

    enddo

  enddo

  write (15, *) NA
  write (15, *)
  do NOA=1, NA

  write(15, 002) TAB_OF_TYPE(NOA), POA2(NOA,1), POA2(NOA,2), POA2(NOA,3)

  enddo

enddo

ATOMIC_UNITS=.false.

deallocate(POA)
deallocate(POA2)
deallocate(POS_OF_ATOMS)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_ANI allocation of ",a15)
002 FORMAT (a2,3(2x,f16.10))

END SUBROUTINE


#ifdef MPI

! MPI subroutine for the reading/writting of MSF files
! during the // evaluation of the MSD

SUBROUTINE TO_READ_MSF2

!
! Lecture of atom types and coordinates
! Lecture des types d'atomes et des coordonées
!

USE PARAMETERS

IMPLICIT NONE

NSTP=(LAST_INDEX-FIRST_INDEX)/NSBG
if (FIRST_INDEX+NSTP*NSBG .gt. LAST_INDEX) then
  if (t_p .eq. 0) write (6, 002) NSBG
  STOP
endif

allocate(LMSF(NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "LMSF"
  STOP
endif

do NOS=1, NS

  INDEXMSF = FIRST_INDEX + (NOS-1)*NSBG
  call CHARINT(MSF_F, INDEXMSF)
  LMSF(NOS)='data/'//MSF_ROOT(1:14-LEN_TRIM(MSF_F))//MSF_F(2:LEN_TRIM(MSF_F))//'.msf'

enddo

call CHARINT(Nom1, t_p)
NOM_TMP=NOM_FILE(1:LEN_TRIM(NOM_FILE))//'-'//Nom1(2:LEN_TRIM(Nom1))
open (unit=15, file=NOM_TMP, action="write", status='unknown')

call WRITE_ANI2

close(15)

deallocate(LMSF)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," TO_READ_MSF2 allocation of ",a15)
002 FORMAT (/," Input problem, please check the MSF files spacing parameter =",i4)

END SUBROUTINE

SUBROUTINE READ_MSF2(STEP_TO_READ)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: STEP_TO_READ

open (unit=12, file=LMSF(STEP_TO_READ), action="read", status='old')
read (12, 302) NUMBER_OF_A

if (NUMBER_OF_A /= nelem_p) then

  write (6, 303) LMSF(STEP_TO_READ)
  STOP

endif

read (12, *)

!  do NOA=1, 6
!  read (12, *)            ! for MSF2
!  enddo
!  read (10, 304) BOX_S(1), BOX_S(2), BOX_S(3)
!  if ( BOX_S(1) /= moda .or. BOX_S(2) /= modb .or. BOX_S(3) /= modc) then

!    write (6, 305) NOM_MSF
!    STOP

!  endif

read (12, *)

!  Go the to good line for each node
do NOA=1, cd_p(t_p)-1
  read (12,*)
enddo
!  The start to read
do NOA=1, NA
  read (12, *) NOB, TAB_OF_TYPE(NOA), POS_OF_ATOMS(NOA,1), POS_OF_ATOMS(NOA,2), POS_OF_ATOMS(NOA,3)
  if (ATOMIC_UNITS) then
    do NOB=1, 3
      POS_OF_ATOMS(NOA,NOB)= POS_OF_ATOMS(NOA,NOB) * AU_TO_ANG
    enddo
  endif
enddo
do NOA=cf_p(t_p)+1, nelem_p
  read(12, *)
enddo

read (12, *)

!  Go the to good line for each node
do NOA=1, cd_p(t_p)-1
  read (12,*)
enddo

do NOA=1, NA

  read (12, *) NOB, Nom, FULLVEL(NOA,1,STEP_TO_READ), FULLVEL(NOA,2,STEP_TO_READ), FULLVEL(NOA,3,STEP_TO_READ)

enddo

Nom=""

close(12)

ATOMIC_UNITS=.false.

302 FORMAT (18x,I4)
303 FORMAT (/,"Err --> The number of atom has changed see file: ",A22,/)
!304 FORMAT (22x,f11.8,1x,f11.8,1x,f11.8)
!305 FORMAT (/,"Err --> The box size has changed see file: ",A17,/)
!306 FORMAT (9x,A2,1x,f10.7,1x,f10.7,1x,f10.7)

END SUBROUTINE READ_MSF2


SUBROUTINE WRITE_ANI2

USE PARAMETERS

IMPLICIT NONE

INTEGER :: STEP_TO_WRITE

allocate(POS_OF_ATOMS(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "POS_OF_ATOMS"
  STOP
endif

allocate(POA(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "POA"
  STOP
endif

allocate(POA2(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "POA2"
  STOP
endif

call READ_MSF2(1)
write (15, *) NA
write (15, *)
do NOA=1, NA

  do NOB=1, 3

    POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)
    POA2(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)

  enddo
  write(15, 002) TAB_OF_TYPE(NOA), POA(NOA,1), POA(NOA,2), POA(NOA,3)

enddo


do STEP_TO_WRITE=1, NS-1

call READ_MSF2(STEP_TO_WRITE+1)

do NOA=1, NA

  call CALCRIJ(NOA, NOA, -1, -1)
  do NOB=1, 3

    POA2(NOA,NOB)=POA2(NOA,NOB)+Rij(NOB)
    POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)

  enddo

enddo

write (15, *) NA
write (15, *)
do NOA=1, NA

  write(15, 002) TAB_OF_TYPE(NOA), POA2(NOA,1), POA2(NOA,2), POA2(NOA,3)

enddo

enddo

deallocate(POA)
deallocate(POA2)
deallocate(POS_OF_ATOMS)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," WRITE_ANI2 allocation of ",a15)
002 FORMAT (a2,3(2x,f16.10))

END SUBROUTINE

#endif
