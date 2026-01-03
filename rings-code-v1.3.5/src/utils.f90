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
! This file containes various tools
!

!********************************************************************
!
! Renvoie le nombre de lignes d'un fichier
! To obtain the number of lignes in a file
!


INTEGER FUNCTION FILE_LENGTH(UNITFILE)

IMPLICIT NONE
INTEGER, INTENT(IN) :: UNITFILE
INTEGER :: EOF=0

rewind(UNITFILE)
EOF=0
FILE_LENGTH=0
do while (EOF .eq. 0)
  read (UNITFILE, *, iostat=EOF)
  FILE_LENGTH=FILE_LENGTH+1
enddo
FILE_LENGTH=FILE_LENGTH-1
rewind(UNITFILE)

END FUNCTION


!********************************************************************
!
! Transformer un entier en chaine de charactères
! Transform an integer into character
!

SUBROUTINE CHARINT(Word, Num)

IMPLICIT NONE

INTEGER :: lc

INTEGER, INTENT(IN) :: Num

CHARACTER (LEN=16) :: Pseudo

CHARACTER (LEN=15), INTENT(INOUT) :: Word


Word=' '
write (Word, *) Num
lc=1
do while (Word(1:lc) .eq. ' ')

  lc= lc+1

enddo

Pseudo=Word
Word=' '

write (Word, *) Pseudo(lc:LEN_TRIM(Pseudo))

END SUBROUTINE


SUBROUTINE CREAT_LIST(ELEM_CR, CONT_CR)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: ELEM_CR, CONT_CR

TYPE (RING), POINTER :: DEB
TYPE (RING), POINTER :: PREC

nullify(DEB)
nullify(PREC)

allocate(FIRST, STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "FIRST"
  STOP
endif

FIRST%INDICE = 0
FIRST%ELEMENT = ELEM_CR
FIRST%NEIGHBOR = CONT_CR
FIRST%PAST => PREC
FIRST%NEXT => DEB

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," CREAT_LIST from ",a15)

END SUBROUTINE


SUBROUTINE DO_LIST(ELEM_DO, NEIGB_DO)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: ELEM_DO, NEIGB_DO

TYPE (RING), POINTER :: NEW

allocate(NEW, STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NEW"
  STOP
endif

ANNEAUX%NEXT => NEW
NEW%PAST => ANNEAUX
NEW%INDICE = ANNEAUX%INDICE+1
NEW%ELEMENT = ELEM_DO
NEW%NEIGHBOR = NEIGB_DO
ANNEAUX => NEW
if (allocated(RPAT)) then
  if (RPAT(ANNEAUX%ELEMENT) .eq. 0) then
    RPAT(ANNEAUX%ELEMENT) = 1
  endif
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," DO_LIST from ",a15)

END SUBROUTINE


SUBROUTINE CLEAN_LIST(EDEL)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: EDEL
INTEGER :: ELT

do ELT=1, EDEL

  ANNEAUX => ANNEAUX%PAST
  deallocate(ANNEAUX%NEXT)

enddo
deallocate(ANNEAUX)

END SUBROUTINE

!********************************************************************
!
! Calculer une distance
! Compute a distance
!

SUBROUTINE CALCRIJ(AT1, AT2, STEP_1, STEP_2)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: AT1, AT2, STEP_1, STEP_2
INTEGER :: R1, R2, R3, R4, R5, R6, R7, R8
DOUBLE PRECISION, DIMENSION(3) :: COORDA, COORDB
DOUBLE PRECISION, DIMENSION(6) :: Dik
DOUBLE PRECISION, DIMENSION(6,3) ::  Rik
LOGICAL :: NO_PBC

if (STEP_1 .eq. -4) then

  NO_PBC=.false.
  do R1=1, 3
    COORDA(R1) = POA(AT1,R1)
    COORDB(R1) = POA(AT2,R1)
  enddo
  if (STEP_2 .eq. 0) NO_PBC=.true.

elseif (STEP_1 .eq. -3 .or. STEP_1 .eq. -2) then

  NO_PBC=.false.
  do R1=1, 3
    COORDA(R1) = NFULLPOS(AT1,R1,STEP_2)
    COORDB(R1) = NFULLPOS(AT2,R1,STEP_2)
  enddo
  if (STEP_1 .eq. -3) NO_PBC=.true.

elseif (STEP_1 .eq. -1) then

  NO_PBC=.false.
! Prepos for MSD
  do R1=1, 3
    COORDA(R1) = POS_OF_ATOMS(AT2,R1)
    COORDB(R1) = POA(AT1,R1)
  enddo

elseif (STEP_1 .eq. 0) then

! During rings or vacuum statistics evaluation
  NO_PBC=.false.
  if (AT1 .eq. 0) then
    if (AT2 .eq. 0) then
      do R1=1,3
        COORDA(R1) = Rij(R1)
        COORDB(R1) = 0.0d0
      enddo
    else
      do R1=1,3
        COORDA(R1) = FULLPOS(AT2,R1,STEP_2)
        COORDB(R1) = Ril(R1)
      enddo
    endif
  endif

else

  NO_PBC=.false.
! Standard inter-atomic distance
  do R1=1, 3
    COORDA(R1) = FULLPOS(AT1,R1,STEP_1)
    COORDB(R1) = FULLPOS(AT2,R1,STEP_2)
  enddo

endif

Dij=0.0d0
do R1=1, 3
  Rij(R1) = COORDA(R1) - COORDB(R1)
  Dij = Dij+Rij(R1)**2
enddo

if (NO_PBC .or. .not.PBC) goto 001

! Test if the simulation box is cubic-like symetric
! For that we check the lattice angles
if ((ALPHA .eq. BETA .and. BETA .eq. GAMA) .and. GLASS) then

  Dij=0.0d0
  do R1=1, 3
    Rij(R1)=Rij(R1) - ANint(Rij(R1)/(modv(R1)))*(modv(R1))
    Dij=Dij+Rij(R1)**2
  enddo
  goto 001

else

! Else we have to check for symteric transformations
  R2=1

  do while (R2 .eq. 1)

    R2=0
    do R1=1, 3

! We need to see if we can reduce the (x,y,z) components of Rij
! by removing or adding the lattice vectors, as many times as required
! to put back the atoms in the same vritual MD box
      R7=0
      do R3=1, 6
        Dik(R3)=0.0d0
      enddo

      do R6=1, 3

! if the lattice is not cubic like we have to modify each component (x,y,z)
! of the distance according to the (x,y,z) component of the lattice
! construction vectors.

        R7=R7+1
        do R8=1, 3
! Each modification of the distance is stored before
! being compared with the original one
          Rik(R7,R8) = Rij(R8) - lvect(R6,R8)
          Dik(R7)=Dik(R7)+Rik(R7,R8)**2
        enddo

        R7=R7+1
        do R8=1, 3
! Each modification of the distance is stored before
! being compared with the original one
          Rik(R7,R8) = Rij(R8) + lvect(R6,R8)
          Dik(R7)=Dik(R7)+Rik(R7,R8)**2
        enddo

      enddo

      do R6=1, R7

! Now we look for the lowest distance
        if (Dik(R6) .lt. Dij .and. Dik(R6) .gt. 0.01d0) then
          Dij=Dik(R6)
          R2=1
          do R8=1,3
            Rij(R8) = Rik(R6,R8)
          enddo
         endif

       enddo
    enddo

  enddo

! At this point we have simply "put-back" the points in the same cell

  fact(1)=1
  fact(2)=-1
  fact(3)=0

! Now we contstruct the different vectors that you can add or substract
! to the inter-atomic distance to find the shortest one according to
! the lattice symetry.

  R5=0
  do R1=1,3
  do R2=1,3
  do R3=1,3
    R5=R5+1
    do R4=1,3
      pvect(R5,R4)=fact(R1)*lvect(1,R4)+fact(R2)*lvect(2,R4)+fact(R3)*lvect(3,R4)
    enddo
  enddo
  enddo
  enddo

  do R1=1,27
    pDij(R1)=0.0d0
  enddo

! Compute all the possible inter-atomic distances

  do R1=1,27
    do R2=1, 3
      pRij(R1,R2)=Rij(R2)+pvect(R1,R2)
      pDij(R1)=pDij(R1)+pRij(R1,R2)**2
    enddo
  enddo

! And then find the shortest one

  do R1=1,27

    if(pDij(R1) .lt. Dij) then

      Dij=pDij(R1)
      do R2=1,3
        Rij(R2)=pRij(R1,R2)
      enddo

    endif

  enddo

endif

001 continue

Dij=sqrt(Dij)

END SUBROUTINE


!********************************************************************
!
! Home made arcosine calculation
!

DOUBLE PRECISION FUNCTION SACOS (ANG)

USE PARAMETERS

DOUBLE PRECISION, INTENT(IN) :: ANG
DOUBLE PRECISION :: SCOS

if (ANG .lt. -1.0d0) then
  SCOS = -2.0d0 - ANG
else if (ANG .gt. 1.0d0) then
  SCOS = 2.0d0 - ANG
else
  SCOS = ANG
endif
SACOS = DACOS(SCOS)*180.d0/PI

END FUNCTION

!********************************************************************
!
! Calculer un angle direct
! Compute a direct angle
!

SUBROUTINE ANGIJK(ATG1, ATG2, ATG3, ASTEP)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: ATG1, ATG2, ATG3, ASTEP
INTEGER :: AG1

INTERFACE
  DOUBLE PRECISION FUNCTION SACOS (ANG)
    DOUBLE PRECISION, INTENT(IN) :: ANG
  END FUNCTION
END INTERFACE

TETA=0.0d0

call CALCRIJ(ATG2,ATG1,ASTEP,ASTEP)
Dil=Dij
do AG1=1, 3
  Ril(AG1) = Rij(AG1)
enddo

call CALCRIJ(ATG2,ATG3,ASTEP,ASTEP)
Vij=0.0d0
do AG1=1, 3
  Vij=Vij+Rij(AG1)*Ril(AG1)
enddo

TETA = SACOS(Vij/(Dij*Dil))

END SUBROUTINE

!********************************************************************
!
! Calculer un angle dièdre
! Compute a dihedral angle
!

SUBROUTINE DIEDRE(DG1, DG2, DG3, DG4, DSTEP)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: DG1, DG2, DG3, DG4, DSTEP
INTEGER :: AG
DOUBLE PRECISION :: D1, D2
DOUBLE PRECISION, DIMENSION(3) :: D12, D23, D34
DOUBLE PRECISION, DIMENSION(3) :: V1, V2

INTERFACE
  DOUBLE PRECISION FUNCTION SACOS (ANG)
    DOUBLE PRECISION, INTENT(IN) :: ANG
  END FUNCTION
END INTERFACE

call CALCRIJ(DG1,DG2,DSTEP,DSTEP)
do AG=1, 3
  D12(AG) = Rij(AG)
enddo
call CALCRIJ(DG2,DG3,DSTEP,DSTEP)
do AG=1, 3
  D23(AG) = Rij(AG)
enddo
call CALCRIJ(DG3,DG4,DSTEP,DSTEP)
do AG=1, 3
  D34(AG) = Rij(AG)
enddo

V1(1) = D12(2)*D23(3) - D12(3)*D23(2)
V1(2) = D12(3)*D23(1) - D12(1)*D23(3)
V1(3) = D12(1)*D23(2) - D12(2)*D23(1)

V2(1) = D23(2)*D34(3) - D23(3)*D34(2)
V2(2) = D23(3)*D34(1) - D23(1)*D34(3)
V2(3) = D23(1)*D34(2) - D23(2)*D34(1)

D1=0.0d0
D2=0.0d0
do AG=1, 3
  D1 = D1 + V1(AG)*V1(AG)
  D2 = D2 + V2(AG)*V2(AG)
enddo
D1=sqrt(D1)
D2=sqrt(D2)
Vij=0.0d0
if (D1.eq.0.0d0 .or. D2.eq.0.0d0) then
  TETA = 0.0d0
else
  do AG=1, 3
    Vij=Vij+V1(AG)*V2(AG)
  enddo
  Vij=Vij/(D1*D2)
  TETA = SACOS (Vij)
endif

END SUBROUTINE

!********************************************************************
!
! Trier une liste de valeur
! Sort a list of values - INTEGER
! This is the most simple sort
! For an improved routine (huge data to sort) see SORT3 in this file
!

SUBROUTINE TRI(TAB, DIMTAB)

IMPLICIT NONE

INTEGER, INTENT(IN) :: DIMTAB
INTEGER, DIMENSION(DIMTAB), INTENT(INOUT) :: TAB
INTEGER :: SORTX, SORTY, VALUE

do SORTX=2, DIMTAB

  VALUE=TAB(SORTX)

  do SORTY=SORTX-1, 1, -1

    if (TAB(SORTY) .le. VALUE) exit

    TAB(SORTY+1)=TAB(SORTY)

  enddo

  TAB(SORTY+1)=VALUE

enddo

END SUBROUTINE

!********************************************************************
!
! Trier une liste de valeur
! Sort a list of values - DOUBLE PRECISION
! This is the most simple sort
! For an improved routine (huge data to sort) see SORT3 in this file
!

SUBROUTINE TRI2DB(TAB, ITAB, DIMTAB)

IMPLICIT NONE

INTEGER, INTENT(IN) :: DIMTAB
INTEGER, DIMENSION(DIMTAB), INTENT(INOUT) :: ITAB
INTEGER :: SORTX, SORTY, VUE

DOUBLE PRECISION, DIMENSION(DIMTAB), INTENT(INOUT) :: TAB
DOUBLE PRECISION :: VALUE

do SORTX=2, DIMTAB

  VALUE=TAB(SORTX)
  VUE=ITAB(SORTX)

  do SORTY=SORTX-1, 1, -1

    if (TAB(SORTY) .le. VALUE) exit

    TAB(SORTY+1)=TAB(SORTY)
    ITAB(SORTY+1)=ITAB(SORTY)

  enddo

  TAB(SORTY+1)=VALUE
  ITAB(SORTY+1)=VUE

enddo

END SUBROUTINE

!********************************************************************
!
! Générateur de nombre aléatoire
! Numerical recipes random number generator 3
!

SUBROUTINE RAN3(idum, ran_3)

INTEGER, INTENT(INOUT) :: idum
INTEGER :: MBIG,MSEED,MZ
INTEGER ::  iii,iff,ii,inext,inextp,k
INTEGER :: mj,mk,ma(55)

DOUBLE PRECISION, INTENT(INOUT) :: ran_3
DOUBLE PRECISION :: FAC

PARAMETER (MBIG=1000000000,MSEED=161803398,MZ=0,FAC=1./MBIG)
SAVE  iff,inext,inextp,ma
DATA  iff /0/
if(idum.lt.0.or.iff.eq.0)then

  iff=1
  mj=MSEED-iabs(idum)
  mj=mod(mj,MBIG)
  ma(55)=mj
  mk=1
  do 11 iii=1,54

    ii=mod(21*iii,55)
    ma(ii)=mk
    mk=mj-mk
    if(mk.lt.MZ)mk=mk+MBIG
    mj=ma(ii)

11  continue

  do 13 k=1,4

    do 12 iii=1,55

      ma(iii)=ma(iii)-ma(1+mod(iii+30,55))
      if(ma(iii).lt.MZ)ma(iii)=ma(iii)+MBIG

12    continue

13  continue
  inext=0
  inextp=31
  idum=1

endif

inext=inext+1
if(inext.eq.56)inext=1
inextp=inextp+1
if(inextp.eq.56)inextp=1
mj=ma(inext)-ma(inextp)
if(mj.lt.MZ)mj=mj+MBIG
ma(inext)=mj
ran_3=mj*FAC

END SUBROUTINE

!********************************************************************
!
! Calculer la somme d'une série de valeurs
! Compute sum of a list of values
!

SUBROUTINE SOMME(TABS, LONGTS, SOMTAB)

INTEGER :: posm
INTEGER, INTENT(IN) :: LONGTS

DOUBLE PRECISION, INTENT(INOUT) :: SOMTAB
DOUBLE PRECISION, INTENT(IN), DIMENSION(LONGTS) :: TABS

SOMTAB=0.0d0

do posm=1, LONGTS

SOMTAB=SOMTAB+TABS(posm)

enddo

END SUBROUTINE

!********************************************************************
!
! Calculer la moyenne d'une série de valeurs
! Compute the average of list of values
!

SUBROUTINE MOYENNE(TABLEAU, LONGTM, MOYTAB)

INTEGER :: posm
INTEGER, INTENT(IN) :: LONGTM

DOUBLE PRECISION, INTENT(INOUT) :: MOYTAB
DOUBLE PRECISION, INTENT(IN), DIMENSION(LONGTM) :: TABLEAU

MOYTAB=0.0d0

do posm=1, LONGTM

MOYTAB=MOYTAB+TABLEAU(posm)

enddo

MOYTAB=MOYTAB/dble(LONGTM)

END SUBROUTINE

!********************************************************************
!
! Calculer l'écart type sur une série de valeurs
! Compute the standard error on a list of values
!

SUBROUTINE ECT_TYPE(MOYENNE, TABLEAU, LONGTE, EC_TYPE)

INTEGER :: pose
INTEGER, INTENT(IN) :: LONGTE

DOUBLE PRECISION, INTENT(IN) :: MOYENNE
DOUBLE PRECISION, INTENT(IN), DIMENSION(LONGTE) :: TABLEAU
DOUBLE PRECISION, INTENT(INOUT) :: EC_TYPE

EC_TYPE=0.0d0

do pose=1, LONGTE

EC_TYPE= EC_TYPE + (TABLEAU(pose) - MOYENNE)**2

enddo

EC_TYPE=sqrt(EC_TYPE/dble(LONGTE-1))

END SUBROUTINE

! Cas particulier lors des statistiques d'anneaux

SUBROUTINE ECT_TYPE_RINGS(MOYENNE, TABLEAU, LONGTE, LREPRES, EC_TYPE)

INTEGER :: pose
INTEGER, INTENT(IN) :: LONGTE, LREPRES

DOUBLE PRECISION, INTENT(IN) :: MOYENNE
DOUBLE PRECISION, INTENT(IN), DIMENSION(LONGTE) :: TABLEAU
DOUBLE PRECISION, INTENT(INOUT) :: EC_TYPE

EC_TYPE=0.0d0

do pose=1, LONGTE

  if (TABLEAU(pose) .ne. 0.0) EC_TYPE= EC_TYPE + (TABLEAU(pose) - MOYENNE)**2

enddo

EC_TYPE=sqrt(EC_TYPE/dble(LREPRES-1))

END SUBROUTINE

!********************************************************************
!
! Lisser une courbe / To smooth a curve
!

SUBROUTINE SMOOTH(TABTOLISS, GTOLISS, DIMTOLISS, SIGMALISS)

! Lissage selon une gaussienne

IMPLICIT NONE

INTEGER, INTENT(IN) :: DIMTOLISS
INTEGER :: INDA, INDB, INDC, ERR

DOUBLE PRECISION, PARAMETER :: PI=3.14159265359d0
DOUBLE PRECISION :: DQ, DQ2
DOUBLE PRECISION :: FACTLISS
DOUBLE PRECISION, INTENT(IN) :: SIGMALISS

DOUBLE PRECISION, INTENT(INOUT), DIMENSION(DIMTOLISS) :: TABTOLISS
DOUBLE PRECISION, INTENT(IN), DIMENSION(DIMTOLISS) :: GTOLISS
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: NEWTAB

allocate(NEWTAB(DIMTOLISS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001)  "NEWTAB"
  STOP
endif

do INDA=1, DIMTOLISS
NEWTAB(INDA)=0.0d0
enddo

FACTLISS=1.0d0/(SIGMALISS*sqrt(2.0d0*PI))

do INDA=1, DIMTOLISS
  if (TABTOLISS(INDA) .ne. -999999.0) then
    do INDB=1, DIMTOLISS
      if (TABTOLISS(INDB) .ne. -999999.0) then
        if(INDB .eq. 1)then
          INDC=2
          do while (TABTOLISS(INDC).eq.-999999.0)
            INDC=INDC+1
          enddo
          DQ= GTOLISS(INDC)-GTOLISS(INDC)
        elseif (INDB .eq. DIMTOLISS) then
          INDC=DIMTOLISS-1
          do while (TABTOLISS(INDC).eq.-999999.0)
            INDC=INDC-1
          enddo
          DQ = GTOLISS(DIMTOLISS)- GTOLISS(INDC)
        else
          INDC=INDB+1
          do while (TABTOLISS(INDC).eq.-999999.0)
            if (INDC .eq. DIMTOLISS) then
              INDC=INDB+1
              goto 002
            endif
            INDC=INDC+1
          enddo
          002 continue
          DQ=GTOLISS(INDC)
          INDC=INDB-1
          do while (TABTOLISS(INDC).eq.-999999.0)
            if (INDC .eq. 1) then
              INDC=INDB-1
              goto 003
            endif
            INDC=INDC-1
          enddo
          003 continue
          DQ = (DQ - GTOLISS(INDC))*0.5
        endif
        DQ2=(GTOLISS(INDA)-GTOLISS(INDB))*(GTOLISS(INDA)-GTOLISS(INDB))
        NEWTAB(INDA) = NEWTAB(INDA) + exp(-DQ2/(2.0d0*SIGMALISS*SIGMALISS))*TABTOLISS(INDB)*DQ
      endif
    enddo
  endif
  NEWTAB(INDA)=FACTLISS*NEWTAB(INDA)
enddo

do INDA=1, DIMTOLISS
  TABTOLISS(INDA)=NEWTAB(INDA)
enddo

deallocate(NEWTAB)

001 FORMAT (/," Allocation Problem -> No space left ?! :: SMOOTH allocation of ",a15)

END SUBROUTINE

!********************************************************************
!
! Construire un anneau plein
! Construct a full-linked ring
!

SUBROUTINE BUILDR(DIMP, CIMP)

USE PARAMETERS

INTEGER :: BLA, BLB, BLC
INTEGER, INTENT(IN) :: DIMP

DOUBLE PRECISION, DIMENSION(3), INTENT(IN) :: CIMP
DOUBLE PRECISION :: DISTBB

do BLA=1, DIMP-1

  BLB=BLA+1
  call CALCRIJ(BLA, BLB, -4, 0)
  DISTBB = Dij
  call CALCRIJ(BLA, BLB, -4, 1)
  if (DISTBB .ne. Dij) then
    do BLC=1, 3
      POA(BLB, BLC)=POA(BLA, BLC)-Rij(BLC)
    enddo
  endif

enddo

do BLA=1, DIMP
  do BLB=1, 3
    POA(BLA, BLB)= POA(BLA, BLB) - CIMP(BLB)
  enddo
enddo


END SUBROUTINE

!********************************************************************
!
! Trouver le barycentre d'un anneau
!

SUBROUTINE FBARY(SWH, NRW, CBW, SPW)

USE PARAMETERS

INTEGER, INTENT(IN) :: SWH, NRW, SPW

INTEGER :: WHI, WHJ, IDW

DOUBLE PRECISION :: MTW

DOUBLE PRECISION, DIMENSION(3), INTENT(INOUT) :: CBW

do  WHI=1, 3
  CBW(WHI)=0.0d0
enddo

MTW=0.0d0
do WHI=1, SWH
  IDW=RINGORD(SWH,NRW,WHI,SPW)
  MTW=MTW+MASS(LOT(IDW))
enddo

IDW=RINGORD(SWH,NRW,1,SPW)
do WHI=1,3
  Ril(WHI)=FULLPOS(IDW, WHI, SPW)
  Rim(WHI)=Ril(WHI)*MASS(LOT(IDW))
enddo

do WHI=2, SWH
  IDW=RINGORD(SWH,NRW,WHI,SPW)
  call CALCRIJ(0, IDW, 0 , SPW)
  do WHJ=1,3
    Ril(WHJ)=Ril(WHJ)+Rij(WHJ)
    Rim(WHJ)=Rim(WHJ)+Ril(WHJ)*MASS(LOT(IDW))
  enddo
enddo

do WHI=1, 3
 CBW(WHI)=Rim(WHI)/MTW
enddo


ENDSUBROUTINE

!********************************************************************
!
! Placer toutes les particules dans une boite de simulation
! dont le centre est de coordonnées (0,0,0)
! To put all particles in the simulation box
! Center of the box has (0,0,0) as coordinates
!

SUBROUTINE PUTINBOX(NP, NPS)

USE PARAMETERS

INTEGER, INTENT(IN) :: NP, NPS
INTEGER :: PIB, PIA, PIC

do PIC=1, NPS
  do PIB=1, NP
!    if (GLASS) then
      do PIA=1, 3
        if (ATOMIC_UNITS) FULLPOS(PIB,PIA,PIC)=FULLPOS(PIB,PIA,PIC)*AU_TO_ANG
        FULLPOS(PIB,PIA,PIC)=FULLPOS(PIB,PIA,PIC)-ANint(FULLPOS(PIB,PIA,PIC)/(modv(PIA)))*(modv(PIA))
      enddo
!    endif
  enddo
enddo

ATOMIC_UNITS=.false.

END SUBROUTINE

!********************************************************************
!
! Trouver les clones pour chaque particule
! Find the clones for each particle

SUBROUTINE FINDCLONES(NCT)

USE PARAMETERS

INTEGER :: FCA, FCB, FCC, FCD, FCE, FCF

DOUBLE PRECISION :: DFC
DOUBLE PRECISION, INTENT(INOUT) :: NCT

allocate(NFPOS(NA,3,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NFPOS"
STOP
endif
allocate(NFLOT(NA,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NFLOT"
STOP
endif
allocate(NFBSP(NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NFBSP"
STOP
endif
allocate(FNBSPBS(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "FNBSPBS"
STOP
endif

do FCB=1, NSP
  FNBSPBS(FCB)=0
enddo

NCT=0.0d0

do FCA=1, NS

do FCB=1, NSP
NFBSP(FCB,FCA)=0
enddo

FCE=0
do FCB=1, NA

do FCC=1, CONTJ(FCB,FCA)

  FCF=VOISJ(FCC,FCB,FCA)
  DFC=0.0d0
  call CALCRIJ(FCB, FCF, -2, FCA)
  DFC=Dij
  call CALCRIJ(FCB, FCF, -3, FCA)

  if (DFC .ne. Dij) then

    do FCD=1, 3

      NFPOS(FCE+1,FCD,FCA)=NFULLPOS(FCB,FCD,FCA)+Rij(FCD)

    enddo
    NFLOT(FCE+1,FCA)=LOT(FCB)
    NFBSP(LOT(FCB),FCA)=NFBSP(LOT(FCB),FCA)+1
    FCE=FCE+1
    FNBSPBS(LOT(FCB))=FNBSPBS(LOT(FCB))+1.0
    NCT=NCT+1.0

  endif

enddo

enddo

enddo

NCT=NCT/NS
do FCB=1, NSP
FNBSPBS(FCB)=FNBSPBS(FCB)/NS
enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FINDCLONES allocation of ",a15)

END SUBROUTINE


!********************************************************************
!
! Sort routine adapted from:
! Numerical sort array 3 - Quicksort
!

!SUBROUTINE SORT3(arr, ndum)
SUBROUTINE SORT3(arr, qvx, qvy, qvz, ndum)

INTEGER, INTENT(IN) :: ndum
!INTEGER, DIMENSION(ndum), INTENT(INOUT) :: index
INTEGER, DIMENSION(ndum) :: index

!INTEGER, DIMENSION(ndum), INTENT(INOUT) :: arr
DOUBLE PRECISION, DIMENSION(ndum), INTENT(INOUT) :: arr
DOUBLE PRECISION, DIMENSION(ndum), INTENT(INOUT) :: qvx, qvy, qvz

call indexx_dp(arr, index, ndum)

arr=arr(index)
qvx=qvx(index)
qvy=qvy(index)
qvz=qvz(index)

END SUBROUTINE

  SUBROUTINE indexx_dp(arr, index, n)

  IMPLICIT NONE
  INTEGER, PARAMETER :: NPAR_ARTH=16,NPAR2_ARTH=8
  INTEGER, DIMENSION(n), INTENT(INOUT) :: index
  INTEGER, PARAMETER :: NN=15, NSTACK=50
  INTEGER, INTENT(IN) :: n
  INTEGER :: k,i,j,indext,jstack,l,r
  INTEGER, DIMENSION(NSTACK) :: istack
!  INTEGER :: a
!  INTEGER, DIMENSION(n), INTENT(IN) :: arr
  DOUBLE PRECISION, DIMENSION(n), INTENT(IN) :: arr
  DOUBLE PRECISION :: a

  call arth(1,1,n,index)
  jstack=0
  l=1
  r=n
  do
    if (r-l < NN) then
      do j=l+1,r
        indext=index(j)
        a=arr(indext)
        do i=j-1,l,-1
          if (arr(index(i)) <= a) exit
          index(i+1)=index(i)
        end do
        index(i+1)=indext
      end do
      if (jstack .eq. 0) RETURN
      r=istack(jstack)
      l=istack(jstack-1)
      jstack=jstack-2
    else
      k=(l+r)/2
      call swap(index(k),index(l+1))
      call icomp_xchg(index(l),index(r))
      call icomp_xchg(index(l+1),index(r))
      call icomp_xchg(index(l),index(l+1))
      i=l+1
      j=r
      indext=index(l+1)
      a=arr(indext)
      do
        do
          i=i+1
          if (arr(index(i)) >= a) exit
        end do
        do
          j=j-1
          if (arr(index(j)) <= a) exit
        end do
        if (j < i) exit
        call swap(index(i),index(j))
      end do
      index(l+1)=index(j)
      index(j)=indext
      jstack=jstack+2
      if (jstack > NSTACK) write (6, *) 'Sort3 error: indexx: NSTACK too small'
      if (r-i+1 >= j-l) then
        istack(jstack)=r
        istack(jstack-1)=i
        r=j-1
      else
        istack(jstack)=j-1
        istack(jstack-1)=l
        l=i
      end if
    end if
  end do
  CONTAINS
!BL
  SUBROUTINE icomp_xchg(i, j)
  INTEGER, INTENT(INOUT) :: i,j
  INTEGER :: swp
  if (arr(j) < arr(i)) then
    swp=i
    i=j
    j=swp
  end if
  END SUBROUTINE icomp_xchg

  SUBROUTINE arth(first, increment, m, arth_i)
  INTEGER, INTENT(IN) :: first,increment,m
  INTEGER, DIMENSION(m) :: arth_i
  INTEGER :: k,k2,temp
  if (m > 0) arth_i(1)=first
  if (m <= NPAR_ARTH) then
    do k=2,m
      arth_i(k)=arth_i(k-1)+increment
    end do
  else
    do k=2,NPAR2_ARTH
      arth_i(k)=arth_i(k-1)+increment
    end do
    temp=increment*NPAR2_ARTH
    k=NPAR2_ARTH
    do
      if (k >= m) exit
      k2=k+k
      arth_i(k+1:min(k2,m))=temp+arth_i(1:min(k,m-k))
      temp=temp+temp
      k=k2
    end do
  end if
  END SUBROUTINE

  SUBROUTINE swap(a,b)
  INTEGER, INTENT(INOUT) :: a,b
  INTEGER :: dum
  dum=a
  a=b
  b=dum
  END SUBROUTINE swap

  END SUBROUTINE indexx_dp
!********************************************************************
