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

SUBROUTINE READ_TRJ(STEP_TO_R)

!
! Lecture of atom types and coordinates - CPMD trajectories
! Lecture des types d'atomes et des coordonées
!

USE PARAMETERS

IMPLICIT NONE
INTEGER, INTENT(IN) :: STEP_TO_R
LOGICAL :: RFT=.true.
INTERFACE
INTEGER FUNCTION FILE_LENGTH(UNITFILE)
  INTEGER, INTENT(IN) :: UNITFILE
END FUNCTION
END INTERFACE

open (unit=17, file=NOM_FILE, action="read", status='old')

i=FILE_LENGTH(17)
if (mod(i,NA) .ne. 0) then
! Wrong file FORMAT  
  RFT=.false.
endif

if (RFT) then

  if (.not. allocated (POS_OF_ATOMS)) then
  allocate(POS_OF_ATOMS(NA,3), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "POS_OF_ATOMS"
    STOP
  endif
  endif

  allocate(FTAB(NA), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "FTAB" 
    STOP
  endif

  NOA=0
  do NOS=1, NSP
  do NOB=1, NBSPBS(NOS)
    NOA=NOA+1
    FTAB(NOA)=LABEL(NOS)
  enddo
  enddo

  do NOS=1, STEP_TO_R-1
    do NOA=1, NA
      read (17, *)
    enddo
  enddo

  do NOA=1, NA

    read(17, *) NOC, POS_OF_ATOMS(NOA,1), POS_OF_ATOMS(NOA,2), POS_OF_ATOMS(NOA,3) 

!   In the CPMD trajectory files the atomic coordinates are in atomic units
!   We have to transform them to angstrom
    TAB_OF_TYPE(NOA)=FTAB(NOA)

  enddo

  deallocate(FTAB)

  close (17)

  call PREP_DATA

  deallocate(POS_OF_ATOMS)

else

  write (6, 003) t_p, NOM_FILE
  close (17)
  STOP

endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," READ_TRJ allocation of ",a15)
003 FORMAT (/,"Error in CPMD file format :: node ",i3,", Please check file:",a50,/,"Exiting ...")

END SUBROUTINE

SUBROUTINE READ_FULL_TRJ

USE PARAMETERS

IMPLICIT NONE

open (unit=17, file=NOM_FILE, action="read", status='old')

allocate(FTAB(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "FTAB" 
  STOP
endif

NOA=0
do NOS=1, NSP
do NOB=1, NBSPBS(NOS)
  NOA=NOA+1
  FTAB(NOA)=TL(NOS)
enddo
enddo

#ifdef MPI

if (t_p .ne. 0) then
do NOS=1, cd_p(t_p)-1
  do NOA=1, NA
    read (17,*)
  enddo
enddo
endif

#endif

do NOS=1, NS

  do NOA=1, NA

    read (17, *) NOC, FULLPOS(NOA,1,NOS), FULLPOS(NOA,2,NOS), FULLPOS(NOA,3,NOS) , &
                      FULLVEL(NOA,1,NOS), FULLVEL(NOA,2,NOS), FULLVEL(NOA,3,NOS)
! In the CPMD trajectory files the atomic coordinates are in atomic units
! We have to transform them to angstrom
    TAB_OF_TYPE(NOA)=FTAB(NOA)

  enddo

enddo

deallocate(FTAB)

close (17)

!call PUTINBOX(NA, NS)

#ifdef MPI
  call CHARINT(Nom1, t_p)
  NOM_TMP='data/full.ani-'//Nom1(2:LEN_TRIM(Nom1))
#else
  NOM_TMP='data/full.ani'
#endif

ATOMIC_UNITS=.true.

call PREPOS("TRJ-1")
if (.not.(FULLANI)) call SYSTEM ('rm -f '//NOM_TMP)

ATOMIC_UNITS=.false.

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," READ_FULL_TRJ allocation of ",a15)

END SUBROUTINE

#ifdef MPI

SUBROUTINE READ_FULL_TRJ2

USE PARAMETERS

IMPLICIT NONE

open (unit=17, file=NOM_FILE, action="read", status='old')

allocate(FTAB(nelem_p), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "FTAB" 
  STOP
endif

NOA=0
do NOS=1, NSP
do NOB=1, NBSPBS(NOS)
  NOA=NOA+1
  FTAB(NOA)=TL(NOS)
enddo
enddo

do NOS=1, NS

  do NOB=1, cd_p(t_p)-1
    read (17, *)
  enddo

  do NOA=1, NA

    read(17, *) NOC, FULLPOS(NOA,1,NOS), FULLPOS(NOA,2,NOS), FULLPOS(NOA,3,NOS), &
                     FULLVEL(NOA,1,NOS), FULLVEL(NOA,2,NOS), FULLVEL(NOA,3,NOS)
    TAB_OF_TYPE(NOA)=FTAB(NOA+cd_p(t_p)-1)

  enddo
  do NOB=cf_p(t_p)+1, nelem_p
    read(17, *)
  enddo

enddo

deallocate(FTAB)

close (17)

call CHARINT(Nom1, t_p)
NOM_TMP='data/msd.trj-'//Nom1(2:LEN_TRIM(Nom1))

ATOMIC_UNITS=.true.
call PREPOS("TRJ-2")
ATOMIC_UNITS=.false.

if (.not.(FULLANI)) call SYSTEM('rm -f '//NOM_TMP)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," READ_FULL_TRJ2 allocation of ",a15)

END SUBROUTINE

#endif
