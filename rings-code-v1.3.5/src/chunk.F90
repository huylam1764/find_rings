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

SUBROUTINE CHUNK

!
! MPI setup
!

USE DCL

       nchunck_p = nelem_p / n_p
       nreste_p = nelem_p - nchunck_p * n_p
       cd_p(0) = 1
       if (nchunck_p .eq. 0) then
 
         nchunck_p = 1
         cf_p(0) = nchunck_p
         do j_p = 1 , nreste_p -1
           cd_p(j_p) = cf_p(j_p - 1) + 1
           cf_p(j_p) = cd_p(j_p) + nchunck_p - 1
         enddo
         do j_p = nreste_p, n_p
           cd_p(j_p) = 1
           cf_p(j_p) = 0
         enddo
 
       else

         cf_p(0) = nchunck_p
         do j_p = 1 , n_p - nreste_p - 1 
           cd_p(j_p) = cf_p(j_p-1) + 1
           cf_p(j_p) = cd_p(j_p) + nchunck_p - 1
         enddo
         do j_p = n_p - nreste_p , n_p - 1
           cd_p(j_p) = cf_p(j_p-1) + 1
           cf_p(j_p) = cd_p(j_p) + nchunck_p
         enddo

       endif

END SUBROUTINE

#endif
