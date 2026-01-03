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
#include "version.h"

SUBROUTINE PREP_DATA

!
! Data initialization
!

USE PARAMETERS
USE MENDELEIEV

IMPLICIT NONE

INTEGER :: ATOMID

if (allocated(LOT)) deallocate(LOT)
allocate(LOT(NA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "LOT"
  STOP
endif
if (allocated(NBSPBS)) deallocate(NBSPBS)
allocate(NBSPBS(NSP+1), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NBSPBS"
  STOP
endif
if (allocated(TL)) deallocate(TL)
allocate(Tl(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "TL"
  STOP
endif
if (allocated(NSCATTL)) deallocate(NSCATTL)
allocate(NSCATTL(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NSCATTL"
  STOP
endif
if (allocated(XSCATTL)) deallocate(XSCATTL)
allocate(XSCATTL(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "XNSCATTL"
  STOP
endif
if (allocated(MASS)) deallocate(MASS)
allocate(MASS(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MASS"
  STOP
endif
if (allocated(RVDW)) deallocate(RVDW)
allocate(RVDW(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MASS"
  STOP
endif

!
! Attribution of a number to each type of atom
! Attribution d'une numéro à chaque type d'atome
!

  do NOA=1, NA
  LOT(NOA)=0        ! Initialisation du tableau
  enddo

  NOC=1
  do NOA=1, NA 
 
    if (NOA .eq. 1) then

      LOT(NOA)=NOC
 
    else if (LOT(NOA) .eq. 0) then

      do NOB=1, NOA

        if (TAB_OF_TYPE(NOA) .eq. TAB_OF_TYPE(NOB)) then
 
          LOT(NOA) = LOT(NOB)

        endif

      enddo
  
      if (LOT(NOA) .eq. 0) then

        LOT(NOA)=NOC+1
        NOC=NOC+1

      endif

    endif

  enddo

  NSP_BY_STEP=NOC
  if (NSP_BY_STEP /= NSP) then

    write (6, 002) t_p, NSP_BY_STEP, NSP
    STOP

  endif  

  do NOA=1, NSP

    NOC=0
    do NOB=1, NA
 
      if (LOT(NOB) == NOA) then
        NOC=NOC+1
      endif

    enddo

    NBSPBS(NOA)=NOC

  enddo

  NBSPBS(NSP+1)=NA

!
! Link between index and label
! Correspondance entre indice de type et label
!

  do NOB=1, NSP
    do NOA=1, NA

      if (LOT(NOA) == NOB) then
        TL(NOB)=TAB_OF_TYPE(NOA)
        exit
      endif

    enddo
  enddo

  allocate (Gr_CUT(NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
   write (6, 001) t_p, "Gr_CUT"
  STOP
  endif
  do NOA=1, NSP
  do NOB=1, NSP
    Gr_CUT(NOB,NOA)=0.0d0
  enddo
  enddo

  do NOA=1, NSP
    do NOB=1, NSP

      if (LABEL(NOB) .eq. TL(NOA)) then
        ATOMID=FINDID(TL(NOA))
        XSCATTL(NOA) = ATOMID
        if (XSCATTL(NOA) .eq. 0.00) then
          if (t_p .eq. 0) write (6, 003) TL(NOA)
          XSCATTL(NOA) = 1.0d0
        endif
        NSCATTL(NOA) = COHEB(ATOMID)
        if (NSCATTL(NOA) .eq. 0.00) then
          if (t_p .eq. 0) write (6, 004) TL(NOA)
          NSCATTL(NOA) = 1.0d0
        endif
        MASS(NOA) = AMASS(ATOMID)
! Covalent radius are the defaut values
        RVDW(NOA) = ARCOV(ATOMID)
        if (RVDW(NOA) .eq. 0.0) then
          if (t_p .eq. 0) write (6, 005) TL(NOA)
          RVDW(NOA) = 1.0d0
        endif
! To use ionic radius uncomment the following line
!        RVDW(NOA) = ARION(ATOMID)
! To use Wander Waals radius uncomment the following line
!        RVDW(NOA) = ARVDW(ATOMID)
! To use radius in crystal uncomment the following line
!        RVDW(NOA) = ARCRY(ATOMID)

        do NOC=1, NSP
          do NOD=1, NSP
            if(LABEL(NOD) == TL(NOC)) Gr_CUT(NOA,NOC)=GCUT(NOB,NOD)
          enddo
        enddo

      endif

    enddo
  enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," PREP_DATA allocation of ",a15)
002 FORMAT ("Err node :: ",i3," => Number of species in step ",I4," has changed, see input file line 3",/,"Exiting ...")
003 FORMAT (/," Warning: no X-rays scattering length (coherent beta) for atom: ",A2," a value of 1.0 is assumed",/)
004 FORMAT (/," Warning: no neutron scattering length (coherent beta) for atom: ",A2," a value of 1.0 is assumed",/)
005 FORMAT (/," Warning: no radius for atom: ",A2," a value of 1.0 is assumed",/)

CONTAINS

FUNCTION FINDID(NAMEAT)

USE MENDELEIEV

INTEGER :: ELEMT
INTEGER :: FINDID
CHARACTER (LEN=2), INTENT(IN) :: NAMEAT

FINDID=0
do ELEMT=1, MAXE

 if (ATSYM(ELEMT) .eq. NAMEAT) then
   FINDID=ELEMT
   exit
 endif

enddo

if (FINDID .eq. 0) then
  if (t_p .eq. 0) then
    write (6, 002) NAMEAT
    write (6, 003)
    write (6, 004) PACKAGE_BUGREPORT
  endif
#ifdef MPI
    call MPI_FINALIZE(info_p)
#endif
  STOP
endif

002 FORMAT ("Error: element ",A2," not found check name or update the MENDELEIEV module")
003 FORMAT (/,"Exiting",/)
004 FORMAT (/, "Report a bug to <",A13">",/)

END FUNCTION

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                Reconstruction des trajectoires réelles
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
SUBROUTINE PREPOS(INFO)

USE PARAMETERS

CHARACTER (LEN=3), INTENT(IN) :: INFO

allocate(POS_OF_ATOMS(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, INFO, "POS_OF_ATOMS"
  STOP
endif

allocate(POA(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, INFO, "POA"
  STOP
endif

allocate(POA2(NA,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, INFO, "POA2"
  STOP
endif

open (unit=17, file=NOM_TMP, action="write", status='unknown')

write (17, *) NA
write (17, *)
do NOA=1, NA
  if (FRAC) then
    POS_OF_ATOMS(NOA,1)=FULLPOS(NOA,1,1)*ftodc(1,1)+FULLPOS(NOA,2,1)*ftodc(2,1)+FULLPOS(NOA,3,1)*ftodc(3,1)
    POS_OF_ATOMS(NOA,2)=FULLPOS(NOA,1,1)*ftodc(1,2)+FULLPOS(NOA,2,1)*ftodc(2,2)+FULLPOS(NOA,3,1)*ftodc(3,2)
    POS_OF_ATOMS(NOA,3)=FULLPOS(NOA,1,1)*ftodc(1,3)+FULLPOS(NOA,2,1)*ftodc(2,3)+FULLPOS(NOA,3,1)*ftodc(3,3)
  else
    do NOB=1, 3
      POS_OF_ATOMS(NOA,NOB)=FULLPOS(NOA,NOB,1)
      if (ATOMIC_UNITS) POS_OF_ATOMS(NOA,NOB) = POS_OF_ATOMS(NOA,NOB)*AU_TO_ANG
    enddo
  endif
  do NOB=1, 3
    POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)
    POA2(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)
  enddo
  write(17, 002) TAB_OF_TYPE(NOA), POA(NOA,1), POA(NOA,2), POA(NOA,3)
enddo

do NOC=1, NS-1
  do NOA=1, NA

    if (FRAC) then
      POS_OF_ATOMS(NOA,1)=FULLPOS(NOA,1,NOC+1)*ftodc(1,1)+FULLPOS(NOA,2,NOC+1)*ftodc(2,1)+FULLPOS(NOA,3,NOC+1)*ftodc(3,1)
      POS_OF_ATOMS(NOA,2)=FULLPOS(NOA,1,NOC+1)*ftodc(1,2)+FULLPOS(NOA,2,NOC+1)*ftodc(2,2)+FULLPOS(NOA,3,NOC+1)*ftodc(3,2)
      POS_OF_ATOMS(NOA,3)=FULLPOS(NOA,1,NOC+1)*ftodc(1,3)+FULLPOS(NOA,2,NOC+1)*ftodc(2,3)+FULLPOS(NOA,3,NOC+1)*ftodc(3,3)
    else
      do NOB=1, 3
        POS_OF_ATOMS(NOA,NOB)=FULLPOS(NOA,NOB,NOC+1)
        if (ATOMIC_UNITS) POS_OF_ATOMS(NOA,NOB) = POS_OF_ATOMS(NOA,NOB)*AU_TO_ANG
      enddo
    endif

    call CALCRIJ(NOA, NOA, -1, -1)

    do NOB=1, 3
      POA2(NOA,NOB)=POA2(NOA,NOB)+Rij(NOB)
      POA(NOA,NOB)=POS_OF_ATOMS(NOA,NOB)
    enddo

  enddo

  write (17, *) NA
  write (17, *)
  do NOA=1, NA
    write(17, 002) TAB_OF_TYPE(NOA), POA2(NOA,1), POA2(NOA,2), POA2(NOA,3)
  enddo

enddo

close(17)

deallocate(POS_OF_ATOMS)
deallocate(POA)
deallocate(POA2)

open (unit=18, file=NOM_TMP, action="read", status='old')

do NOS=1, NS

  read (18, *)
  read (18, *)

  do NOA=1, NA

    read(18, *) TAB_OF_TYPE(NOA), FULLPOS(NOA,1,NOS), FULLPOS(NOA,2,NOS), FULLPOS(NOA,3,NOS)

  enddo

enddo

close(18)

001 FORMAT (/," Allocation Problem -> No space left ?! ::  node ",i3," PREPOS ",a7," allocation of ",a15)
002 FORMAT (a2,3(2x,f16.10))

END SUBROUTINE
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

