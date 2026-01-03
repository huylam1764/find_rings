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

SUBROUTINE  BCONSOUT(TRB, VA, VB, VC)

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: VA, VB, VC
INTEGER :: VE, VF

CHARACTER (len=3), INTENT(IN) :: TRB

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     Research of the barycenters of the rings found during the search                          !
!                                                                                               !
do VE=1, 3                                                                                      !
  CBARY(VE)=0.0d0                                                                               !
enddo                                                                                           !
call FBARY(VA, VB, CBARY, VC)                                                                   !
if (BARYCROUT) then                                                                             !
  if (TRB .eq. 'red') then                                                                      !
    write (16, 003) VA, CBARY(1), CBARY(2), CBARY(3)                                            !
    do VE=1, 3                                                                                  !
      BARYC(VA,VB,VE,VC)=CBARY(VE)                                                              !
    enddo                                                                                       !
    if (PBC) call PUTINB(TRB, VA, VB, VC)                                                       !
  elseif (TRB .eq. 'irr') then                                                                  !
    write (17, 003) VA, CBARY(1), CBARY(2), CBARY(3)                                            !
    do VE=1, 3                                                                                  !
      IBARYC(VA,VB,VE,VC)=CBARY(VE)                                                             !
    enddo                                                                                       !
    if (PBC) call PUTINB(TRB, VA, VB, VC)                                                       !
  endif                                                                                         !
endif                                                                                           !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Test of reconstruction of the rings ... to be sure ... just in case                           !
! Test de reconstruction des anneaux ... au cas où pour y voir clair                            !
if (CONSOUT) then                                                                               !
                                                                                                !
  do VE=1, VA                                                                                   !
    IDR=RINGORD(VA,VB,VE,VC)                                                                    !
    do VF=1, 3                                                                                  !
      POA(VE,VF)=FULLPOS(IDR,VF,VC)                                                             !
    enddo                                                                                       !
  enddo                                                                                         !
                                                                                                !
  call BUILDR(VA, CBARY)                                                                        !
                                                                                                !
  call CHARINT(Nom, VB)                                                                         !
  call CHARINT(Nom4, VC)                                                                        !
                                                                                                !
#ifdef MPI                                                                                      
call CHARINT(Nom1, t_p)                                                                         !
TEXT=''                                                                                         !
TEXT='rstat/liste-'//Nom3(2:LEN_TRIM(Nom3))//'/builds/'//TRB//'/'//'Step_'//Nom4(2:LEN_TRIM(Nom4))
FILETOOPEN=TEXT(1:LEN_TRIM(TEXT))//'-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom2(2:LEN_TRIM(Nom2))//'.xyz'//'-'//Nom1(2:LEN_TRIM(Nom1))
#else
TEXT=''
TEXT='rstat/liste-'//Nom3(2:LEN_TRIM(Nom3))//'/builds/'//TRB//'/'//'Step_'//Nom4(2:LEN_TRIM(Nom4))
FILETOOPEN=TEXT(1:LEN_TRIM(TEXT))//'-'//Nom(2:LEN_TRIM(Nom))//'-'//Nom2(2:LEN_TRIM(Nom2))//'.xyz'
#endif

  open (unit=12, file=FILETOOPEN, action='write', status='unknown')                             !
  write (12, '(i5)') VA                                                                         !
  write (12, *)                                                                                 !
  do VE=1, VA                                                                                   !
    IDR=RINGORD(VA,VB,VE,VC)                                                                    !
    write (12,  002) LABEL(LOT(IDR)), POA(VE,1), POA(VE,2), POA(VE,3)                           !
  enddo                                                                                         !
  close(12)                                                                                     !
                                                                                                !
endif                                                                                           !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

002 FORMAT (A2,3(3x,f15.10))
003 FORMAT (i5,3(3x,f15.10))

ENDSUBROUTINE

!********************************************************************
!
! Placer toutes les barycentres des anneaux dans une boite de simulation 
! dont le centre est de coordonnées (0,0,0)
! To put all ring barycenters in the simulation box 
! Center of the box has (0,0,0) as coordinates
! 

SUBROUTINE PUTINB(VCB, TB, NP, NPS)

USE PARAMETERS

INTEGER, INTENT(IN) :: TB, NP, NPS
INTEGER :: PIA
!INTEGER :: PIB
!INTEGER :: NX, NY, NZ
!LOGICAL :: CHANGE
DOUBLE PRECISION, DIMENSION (3) :: CREF
CHARACTER (LEN=3), INTENT(IN) :: VCB

CREF(1)=lvect(1,1)+lvect(2,1)+lvect(3,1)
CREF(2)=lvect(1,2)+lvect(2,2)+lvect(3,2)
CREF(3)=lvect(1,3)+lvect(2,3)+lvect(3,3)

if (GLASS) then
  if (VCB .eq. 'red') then
    do PIA=1, 3
      BARYC(TB,NP,PIA,NPS)=BARYC(TB,NP,PIA,NPS)-ANint(BARYC(TB,NP,PIA,NPS)/(modv(PIA)))*(modv(PIA))
    enddo
  else
    do PIA=1, 3
      IBARYC(TB,NP,PIA,NPS)=IBARYC(TB,NP,PIA,NPS)-ANint(IBARYC(TB,NP,PIA,NPS)/(modv(PIA)))*(modv(PIA))
    enddo
  endif
else
!  002 continue
!  CHANGE=.false.
!  if (VCB .eq. 'red') then
!    NX=ANint(BARYC(TB,NP,1,NPS)/CREF(1))*CREF(1)
!    NY=ANint(BARYC(TB,NP,2,NPS)/CREF(2))*CREF(2)
!    NZ=ANint(BARYC(TB,NP,3,NPS)/CREF(3))*CREF(3)
!  else
!    NX=ANint(IBARYC(TB,NP,1,NPS)/CREF(1))*CREF(1)
!    NY=ANint(IBARYC(TB,NP,2,NPS)/CREF(2))*CREF(2)
!    NZ=ANint(IBARYC(TB,NP,3,NPS)/CREF(3))*CREF(3)
!  endif
!  if (NX .ne. 0) then
!    CHANGE=.true.
!    if (VCB .eq. 'red') then
!      do PIB=1, 3
!        BARYC(TB,NP,PIB,NPS)=BARYC(TB,NP,PIB,NPS) - lvect(1,PIB)*(NX/abs(NX))
!      enddo
!    else
!      do PIB=1, 3
!        IBARYC(TB,NP,PIB,NPS)=IBARYC(TB,NP,PIB,NPS) - lvect(1,PIB)*(NX/abs(NX))
!      enddo
!    endif
!  endif
!  if (CHANGE) goto 002
!  if (NY .ne. 0) then
!    CHANGE=.true.
!    if (VCB .eq. 'red') then
!      do PIB=1, 3
!        BARYC(TB,NP,PIB,NPS)=BARYC(TB,NP,PIB,NPS) - lvect(2,PIB)*(NY/abs(NY))
!      enddo
!    else
!      do PIB=1, 3
!        IBARYC(TB,NP,PIB,NPS)=IBARYC(TB,NP,PIB,NPS) - lvect(2,PIB)*(NY/abs(NY))
!      enddo
!    endif
!  endif
!  if (CHANGE) goto 002
!  if (NZ .ne. 0) then
!    CHANGE=.true.
!    if (VCB .eq. 'red') then
!      do PIB=1, 3
!        BARYC(TB,NP,PIB,NPS)=BARYC(TB,NP,PIB,NPS) - lvect(3,PIB)*(NZ/abs(NZ))
!      enddo
!    else
!      do PIB=1, 3
!        IBARYC(TB,NP,PIB,NPS)=IBARYC(TB,NP,PIB,NPS) - lvect(3,PIB)*(NZ/abs(NZ))
!      enddo
!    endif
!  endif
!  if (CHANGE) goto 002
endif

END SUBROUTINE
