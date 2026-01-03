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

SUBROUTINE INITCHAINS

!
! Initialization of the chains statistics
! The key variable is NUMA see in the following lines
! 

USE PARAMETERS

if (t_p .eq. 0) write (6, 015)

  if (CTLT .eq. 0) then
    TLT = NSP+1
  else
    TLT = CTLT
  endif
  NTLT=NBSPBS(TLT)

#ifdef MPI

! MPI gather initialisation which has to be done here
!  if (DOAMPAT) then
!    do j_p=0,n_p-1
!      nbre_tranche_p13(j_p)=NTLT*(cf_p(j_p)-cd_p(j_p)+1)
!      displs_p13(j_p)=NTLT*(cd_p(j_p)-1)
!    enddo
!  endif

!  In a // run configs are split on procs, 
!  during the evalution of the ring's properties 
!  the exact number of steps in which ring's of size x 
!  are found is needed. The 2 following tabs are used 
!  in the count of this exact number of steps in each ring's sub.

allocate(DRED(TAILLC), STAT=ERR) 
if (ERR .ne. 0) then
  write (6, 001) t_p, "DRED"
  STOP
endif

#endif

! Directory for temporary output
call SYSTEM('mkdir -p tmp')

! In the following lines the NUMA variable 
! gives the 'average' number of chains per size and per step
! this variable depends on the system studied as well 
! as of the search depth. 
! NUMA is used as a reference to allocate almost all tabs during chains
! search and analysis. NUMA is a key variable - tweak with caution !  

  NUMA=NA
  if (t_p .eq. 0) write (6, 020)
  call CHAINS

#ifdef MPI

deallocate(DRED)

#endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," INITCHAINS allocation of ",a15)
015 FORMAT (/,"**************************** Chains ****************************")
020 FORMAT (/,22x,"Chains statistics")

END SUBROUTINE
