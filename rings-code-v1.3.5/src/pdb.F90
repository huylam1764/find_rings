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

CHARACTER (LEN=2) FUNCTION ATOMPDB(PDBSTR)

INTEGER :: PA, PB, PC
CHARACTER (LEN=4), INTENT(IN) :: PDBSTR
CHARACTER (LEN=4) :: TMP

TMP=PDBSTR
do PB=1, 4
  if (TMP(PB:PB).eq.'0') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'1') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'2') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'3') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'4') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'5') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'6') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'7') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'8') TMP(PB:PB)=' '
  if (TMP(PB:PB).eq.'9') TMP(PB:PB)=' '
enddo

ATOMPDB='  '
PC=0
do PA=1, 4
  if (TMP(PA:PA) .ne. ' ') then
    PC= PC+1
    ATOMPDB(PC:PC)=TMP(PA:PA)
  endif
enddo

if (PC .eq. 2) then
  if (ATOMPDB(2:2).eq.'A') ATOMPDB(2:2)='a'
  if (ATOMPDB(2:2).eq.'B') ATOMPDB(2:2)='b'
  if (ATOMPDB(2:2).eq.'C') ATOMPDB(2:2)='c'
  if (ATOMPDB(2:2).eq.'D') ATOMPDB(2:2)='d'
  if (ATOMPDB(2:2).eq.'E') ATOMPDB(2:2)='e'
  if (ATOMPDB(2:2).eq.'F') ATOMPDB(2:2)='f'
  if (ATOMPDB(2:2).eq.'G') ATOMPDB(2:2)='g'
  if (ATOMPDB(2:2).eq.'H') ATOMPDB(2:2)='h'
  if (ATOMPDB(2:2).eq.'I') ATOMPDB(2:2)='i'
  if (ATOMPDB(2:2).eq.'J') ATOMPDB(2:2)='j'
  if (ATOMPDB(2:2).eq.'K') ATOMPDB(2:2)='k'
  if (ATOMPDB(2:2).eq.'L') ATOMPDB(2:2)='l'
  if (ATOMPDB(2:2).eq.'M') ATOMPDB(2:2)='m'
  if (ATOMPDB(2:2).eq.'N') ATOMPDB(2:2)='n'
  if (ATOMPDB(2:2).eq.'O') ATOMPDB(2:2)='o'
  if (ATOMPDB(2:2).eq.'P') ATOMPDB(2:2)='p'
  if (ATOMPDB(2:2).eq.'Q') ATOMPDB(2:2)='q'
  if (ATOMPDB(2:2).eq.'R') ATOMPDB(2:2)='r'
  if (ATOMPDB(2:2).eq.'S') ATOMPDB(2:2)='s'
  if (ATOMPDB(2:2).eq.'T') ATOMPDB(2:2)='t'
  if (ATOMPDB(2:2).eq.'U') ATOMPDB(2:2)='u'
  if (ATOMPDB(2:2).eq.'V') ATOMPDB(2:2)='v'
  if (ATOMPDB(2:2).eq.'W') ATOMPDB(2:2)='w'
  if (ATOMPDB(2:2).eq.'X') ATOMPDB(2:2)='x'
  if (ATOMPDB(2:2).eq.'Y') ATOMPDB(2:2)='y'
  if (ATOMPDB(2:2).eq.'Z') ATOMPDB(2:2)='z'
endif

END FUNCTION

SUBROUTINE READ_PDB

!
! Lecture of atom types and coordinates - pdb files
!
!---------------------------------------------------------------------------
!Field |    Column    | FORTRAN |
!  No. |     range    | format  | Description
!---------------------------------------------------------------------------
!   1. |    1 -  6    |   A6    | Record ID (eg ATOM, HETATM)
!   2. |    7 - 11    |   I5    | Atom serial number
!   -  |   12 - 12    |   1X    | Blank
!   3. |   13 - 16    |   A4    | Atom name (eg " CA " , " ND1")
!   4. |   17 - 17    |   A1    | Alternative location code (if any)
!   5. |   18 - 20    |   A3    | Standard 3-letter amino acid code for residue
!   -  |   21 - 21    |   1X    | Blank
!   6. |   22 - 22    |   A1    | Chain identifier code
!   7. |   23 - 26    |   I4    | Residue sequence number
!   8. |   27 - 27    |   A1    | Insertion code (if any)
!   -  |   28 - 30    |   3X    | Blank
!   9. |   31 - 38    |  F8.3   | Atom's x-coordinate
!  10. |   39 - 46    |  F8.3   | Atom's y-coordinate
!  11. |   47 - 54    |  F8.3   | Atom's z-coordinate
!  12. |   55 - 60    |  F6.2   | Occupancy value for atom
!  13. |   61 - 66    |  F6.2   | B-value (thermal factor)
!   -  |   67 - 67    |   1X    | Blank
!  14. |   68 - 70    |   I3    | Footnote number
!---------------------------------------------------------------------------

USE PARAMETERS

IMPLICIT NONE

INTEGER, DIMENSION(:), ALLOCATABLE :: LINEA
CHARACTER (LEN=4) :: ANAME
CHARACTER (LEN=6) :: RID
INTEGER :: ASI
CHARACTER (LEN=1) :: ALB
CHARACTER (LEN=3) :: ACC
CHARACTER (LEN=1) :: CIC
INTEGER :: RSN
CHARACTER (LEN=1) :: IC
DOUBLE PRECISION :: OCA
DOUBLE PRECISION THF
INTEGER :: FN

INTERFACE
  CHARACTER (LEN=2) FUNCTION ATOMPDB(PDBSTR)
    CHARACTER (LEN=4), INTENT(IN) :: PDBSTR
  END FUNCTION
END INTERFACE

open (unit=20, file=NOM_FILE, action="read", status='old')

l = 0
m = 0
do while (.true.)
  read (20, '(A6)', end=999) RID
  l = l+1
  if (RID.eq.'HETATM' .or. RID.eq.'ATOM') m=m+1
enddo
999 continue

if (m .eq. NA) then
  rewind(20)
  if (allocated(LINEA)) deallocate(LINEA)
  allocate (LINEA(l), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "LINEA" 
    STOP
  endif
  if (.not. allocated (POS_OF_ATOMS)) then
  allocate(POS_OF_ATOMS(NA,3), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "POS_OF_ATOMS"
    STOP
  endif
  endif
  l=0
  do while (.true.)
    read (20, '(A6)', end=888) RID
    l = l+1
    LINEA(l)=0
    if (RID.eq.'HETATM' .or. RID.eq.'ATOM') LINEA(l) = 1
  enddo
  888 continue
  rewind(20)

  do i=1, NS
    m = 0
    do j=1, l-1
      if (LINEA(j) .eq. 1) then
        m = m+1
        read (20, 002) RID, &
                       ASI, &
                       ANAME, &
                       ALB, &
                       ACC, &
                       CIC, &
                       RSN, &
                       IC, &
                       POS_OF_ATOMS(m,1), &
                       POS_OF_ATOMS(m,2), &
                       POS_OF_ATOMS(m,3), &
                       OCA, &
                       THF, &
                       FN
        TAB_OF_TYPE(m)=ATOMPDB(ANAME)
      else
        read (20, *)
      endif
    enddo
  enddo
  deallocate(LINEA)

  call PREP_DATA
  deallocate(POS_OF_ATOMS)

else
  write (6, 003) t_p, m
endif

close(20)

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," READ_PDB allocation of ",a15)
002 FORMAT (A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,F8.3,F8.3,F8.3,F6.2,F6.2,1X,I3)
003 FORMAT ("Err node :: ",i3," => Number of atoms ",I6," has changed, see input file line 2",/,"Exiting ...")

END SUBROUTINE

SUBROUTINE READ_FULL_PDB

USE PARAMETERS

IMPLICIT NONE

INTEGER, DIMENSION(:), ALLOCATABLE :: LINEA
CHARACTER (LEN=4) :: ANAME
CHARACTER (LEN=6) :: RID
INTEGER :: ASI
CHARACTER (LEN=1) :: ALB
CHARACTER (LEN=3) :: ACC
CHARACTER (LEN=1) :: CIC
INTEGER :: RSN
CHARACTER (LEN=1) :: IC
DOUBLE PRECISION :: OCA
DOUBLE PRECISION THF
INTEGER :: FN

INTERFACE
  CHARACTER (LEN=2) FUNCTION ATOMPDB(PDBSTR)
    CHARACTER (LEN=4), INTENT(IN) :: PDBSTR
  END FUNCTION
END INTERFACE

open (unit=20, file=NOM_FILE, action="read", status='old')

l = 0
m = 0
do while (.true.)
  read (20, '(A6)', end=999) RID
  l = l+1
  if (RID.eq.'HETATM' .or. RID.eq.'ATOM') m=m+1
enddo
999 continue

rewind(20)
if (allocated(LINEA)) deallocate(LINEA)
allocate (LINEA(l), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "LINEA" 
  STOP
endif
l=0
do while (.true.)
  read (20, '(A6)', end=888) RID
  l = l+1
  LINEA(l)=0
  if (RID.eq.'HETATM' .or. RID.eq.'ATOM') LINEA(l) = 1
enddo
888 continue
rewind(20)

do i=1, NS
  m = 0
  do j=1, l-1
    if (LINEA(j) .eq. 1) then
      m = m+1
      read (20, 002) RID, &
                     ASI, &
                     ANAME, &
                     ALB, &
                     ACC, &
                     CIC, &
                     RSN, &
                     IC, &
                     FULLPOS(m,1,i), &
                     FULLPOS(m,2,i), &
                     FULLPOS(m,3,i), &
                     OCA, &
                     THF, &
                     FN
      TAB_OF_TYPE(m)=ATOMPDB(ANAME)
    else
      read (20, *)
    endif
  enddo
enddo
deallocate(LINEA)

close(20)

#ifdef MPI
  call CHARINT(Nom1, t_p)
  NOM_TMP='data/full.ani-'//Nom1(2:LEN_TRIM(Nom1))
#else
  NOM_TMP='data/full.ani'
#endif

  call PREPOS("PDB-1")
  if (.not.(FULLANI)) call SYSTEM ('rm -f '//NOM_TMP)

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," READ_FULL_PDB allocation of ",a15)
002 FORMAT (A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,F8.3,F8.3,F8.3,F6.2,F6.2,1X,I3)

END SUBROUTINE

#ifdef MPI

SUBROUTINE READ_FULL_PDB2

USE PARAMETERS

IMPLICIT NONE

INTEGER, DIMENSION(:), ALLOCATABLE :: LINEA
CHARACTER (LEN=4) :: ANAME
CHARACTER (LEN=6) :: RID
INTEGER :: ASI
CHARACTER (LEN=1) :: ALB
CHARACTER (LEN=3) :: ACC
CHARACTER (LEN=1) :: CIC
INTEGER :: RSN
CHARACTER (LEN=1) :: IC
DOUBLE PRECISION :: OCA
DOUBLE PRECISION THF
INTEGER :: FN

INTERFACE
  CHARACTER (LEN=2) FUNCTION ATOMPDB(PDBSTR)
    CHARACTER (LEN=4), INTENT(IN) :: PDBSTR
  END FUNCTION
END INTERFACE

open (unit=20, file=NOM_FILE, action="read", status='old')

l = 0
m = 0
do while (.true.)
  read (20, '(A6)', end=999) RID
  l = l+1
  if (RID.eq.'HETATM' .or. RID.eq.'ATOM') m=m+1
enddo
999 continue

rewind(20)
if (allocated(LINEA)) deallocate(LINEA)
allocate (LINEA(l), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "LINEA" 
  STOP
endif
l=0
do while (.true.)
  read (20, '(A6)', end=888) RID
  l = l+1
  LINEA(l)=0
  if (RID.eq.'HETATM' .or. RID.eq.'ATOM') LINEA(l) = 1
enddo
888 continue
rewind(20)

do i=1, NS
  m = 0
  n = 0
  do j=1, l-1
    if (LINEA(j) .eq. 1) then
      m = m+1
      if (m .lt. cd_p(t_p)) then
        read (20, *)
      elseif (m .le. cf_p(t_p)) then
        n=n+1
        read (20, 002) RID, &
                       ASI, &
                       ANAME, &
                       ALB, &
                       ACC, &
                       CIC, &
                       RSN, &
                       IC, &
                       FULLPOS(n,1,i), &
                       FULLPOS(n,2,i), &
                       FULLPOS(n,3,i), &
                       OCA, &
                       THF, &
                       FN
        TAB_OF_TYPE(n)=ATOMPDB(ANAME)
      endif
    else
      read (20, *)
    endif
  enddo
enddo
deallocate(LINEA)

close(20)

call CHARINT(Nom1, t_p)
NOM_TMP='data/msd.pdb-'//Nom1(2:LEN_TRIM(Nom1))

call PREPOS("PDB-2")

if (.not.(FULLANI)) call SYSTEM('rm -f '//NOM_TMP)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," Read_FULL_PDB2 allocation of ",a15)
002 FORMAT (A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,F8.3,F8.3,F8.3,F6.2,F6.2,1X,I3)

END SUBROUTINE

#endif
