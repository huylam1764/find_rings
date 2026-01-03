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

MODULE DCL

INCLUDE 'mpif.h'

!-----------------------------------      
!  ********    MPI-DCL    ********
!-----------------------------------

!     Nombre de processeurs maxi de la machine

  INTEGER, PARAMETER :: procs_max_p=1024
      
!     Nombre de noeud alloués

  INTEGER :: info_p
  INTEGER :: n_p
 
!     Numéro du noeud (de 0 a  n_p -1)

  INTEGER :: j_p
      
!     Découpage
!     cd_p(t_p)    début du morceau a traiter par le noeud t_p
!     cf_p(t_p)    fin   du morceau a traiter par le noeud t_p

  INTEGER :: cd_p(0:procs_max_p -1), cf_p (0:procs_max_p -1)
     
!     Nombre de message en attente de réception
!  INTEGER :: mpi_status_size de valeur 8 défini dans l'include  

  INTEGER, PARAMETER :: nombre_message_p=64
  INTEGER, DIMENSION (MPI_STATUS_SIZE,nombre_message_p) :: Status_Req_p

!     Req_p  Utilisé en mode non bloquant

  INTEGER, DIMENSION(nombre_message_p) :: Req_p

!     Nombre d'élements à répartir

  INTEGER :: nelem_p

!     Nombre d'élements par morceau

  INTEGER :: nchunck_p

!     Reste à affecter parmi les n_p noeuds

  INTEGER :: nreste_p            
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p, displs_p0, displs_p1
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p2, displs_p3, displs_p4 
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p5, displs_p6, displs_p7
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p8, displs_p9, displs_p10
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p11, displs_p12, displs_p13
  INTEGER, DIMENSION(0:procs_max_p -1) :: displs_p14, displs_p15, displs_p16
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p, nbre_tranche_p0, nbre_tranche_p1
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p2, nbre_tranche_p3, nbre_tranche_p4
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p5, nbre_tranche_p6, nbre_tranche_p7
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p9, nbre_tranche_p10, nbre_tranche_p8
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p11, nbre_tranche_p12, nbre_tranche_p13
  INTEGER, DIMENSION(0:procs_max_p -1) :: nbre_tranche_p14, nbre_tranche_p15, nbre_tranche_p16

!-----------------------------------
! ********   FIN-MPI-DCL   ********
!-----------------------------------

END MODULE DCL

#endif
