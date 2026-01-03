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

#ifdef MPI

SUBROUTINE INITMPI(IDMPI, VNELMTS)

!
! MPI initialization routine
! depends on IDMPI
! IDMPI = 2 => Mean Square Displacement
! IDMPI = 1 => Others
!

USE PARAMETERS
USE EXTRA

INTEGER, INTENT(IN) :: IDMPI, VNELMTS

! nelem_p pour le calcul des tranches pour chaque proc dans chunck.h
nelem_p = VNELMTS
call CHUNK

if (IDMPI .eq. 1) then
!
!      Initialisation for "gatherv" and the first part of the code 
!      // on the number of steps NS
!

  do j_p=0,n_p-1

!   rings statistics
    nbre_tranche_p(j_p)=TAILLD*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p(j_p)=TAILLD*(cd_p(j_p)-1)
    nbre_tranche_p14(j_p)=TAILLD*TAILLD*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p14(j_p)=TAILLD*TAILLD*(cd_p(j_p)-1)
!   g(r) evaluation
    nbre_tranche_p2(j_p)=(NUMBER_OF_DELTA_R+1)*NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p2(j_p)=(NUMBER_OF_DELTA_R+1)*NSP*NSP*(cd_p(j_p)-1)
    nbre_tranche_p3(j_p)=(NUMBER_OF_DELTA_R+1)*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p3(j_p)=(NUMBER_OF_DELTA_R+1)*(cd_p(j_p)-1)
!   Angles properties
    nbre_tranche_p5(j_p)=NUMBER_OF_DELTA_ANG*NSP*NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p5(j_p)=NUMBER_OF_DELTA_ANG*NSP*NSP*NSP*(cd_p(j_p)-1)
    nbre_tranche_p6(j_p)=NSP*NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p6(j_p)=NSP*NSP*NSP*(cd_p(j_p)-1)
!   Bonds properties
    nbre_tranche_p4(j_p)=NSP*NSP*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p4(j_p)=NSP*NSP*(cd_p(j_p)-1)
    nbre_tranche_p7(j_p)=NA*NSP*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p7(j_p)=NA*NSP*(cd_p(j_p)-1)
!   OpenDx input
    nbre_tranche_p8(j_p)=NA*3*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p8(j_p)=NA*3*(cd_p(j_p)-1)
!   Vacuum
    nbre_tranche_p9(j_p)=cf_p(j_p)-cd_p(j_p)+1
    displs_p9(j_p)=cd_p(j_p)-1
!   Tetrahedra
    nbre_tranche_p15(j_p)=NA*4*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p15(j_p)=NA*4*(cd_p(j_p)-1)
!   Chains statistics
    nbre_tranche_p16(j_p)=TAILLC*(cf_p(j_p)-cd_p(j_p)+1)
    displs_p16(j_p)=TAILLC*(cd_p(j_p)-1)
  enddo

!  write (6,*) t_p, cd_p(t_p), cf_p(t_p)
  NS=cf_p(t_p)-cd_p(t_p)+1
!  write (6,*) t_p, NS
else
!
!      Initialisation for the 'msd' calculation 
!      // on the number of atoms NA
!      the initialisation for the gatherv is needed only 
!      if msd is computed for single atoms
  if(MSDEA) then

    do j_p=0,n_p-1

      nbre_tranche_p(j_p)=NS*NSP*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p(j_p)=NS*NSP*(cd_p(j_p)-1)

    enddo
    if(PATHDX) then
      do j_p=0,n_p-1
!   OpenDx input for trajectories
        nbre_tranche_p8(j_p)=NS*3*(cf_p(j_p)-cd_p(j_p)+1)
        displs_p8(j_p)=NS*3*(cd_p(j_p)-1)
        nbre_tranche_p9(j_p)=(cf_p(j_p)-cd_p(j_p)+1)
        displs_p9(j_p)=(cd_p(j_p)-1)
      enddo
    endif

  endif

!  write (6,*) t_p, cd_p(t_p), cf_p(t_p)
  NA=cf_p(t_p)-cd_p(t_p)+1
!  write (6,*) t_p, NA


endif

END SUBROUTINE

#endif 
