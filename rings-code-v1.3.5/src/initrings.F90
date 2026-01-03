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

SUBROUTINE INITRINGS

!
! Initialization of the ring statistics
! The key variable is NUMA see in the following lines
! 

USE PARAMETERS

if (t_p .eq. 0) write (6, 015)

  if (LTLT .eq. 0) then
    TLT = NSP+1
  else
    TLT = LTLT
  endif
  NTLT=NBSPBS(TLT)

#ifdef MPI

! MPI gather initialisation which has to be done here
  if (FACTATRING .or. FACTATPNA) then
    do j_p=0,n_p-1
      nbre_tranche_p0(j_p)=TAILLD*NTLT*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p0(j_p)=TAILLD*NTLT*(cd_p(j_p)-1)
    enddo
  endif
  if (FACTATRMAX .or. FACTATRMIN) then
    do j_p=0,n_p-1
      nbre_tranche_p1(j_p)=NA*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p1(j_p)=NA*(cd_p(j_p)-1)
    enddo
  endif
  if (DOAMPAT) then
    do j_p=0,n_p-1
      nbre_tranche_p13(j_p)=NTLT*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p13(j_p)=NTLT*(cd_p(j_p)-1)
    enddo
  endif

!  In a // run configs are split on procs, 
!  during the evalution of the ring's properties 
!  the exact number of steps in which ring's of size x 
!  are found is needed. The 2 following tabs are used 
!  in the count of this exact number of steps in each ring's sub.

allocate(DRED(TAILLD), STAT=ERR) 
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(1), "DRED"
  STOP
endif
allocate(DIRR(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(1), "DIRR"
  STOP
endif

#endif

! Directory for temporary output
call SYSTEM('mkdir -p tmp')

! In the following lines the NUMA variable 
! gives the 'average' number of rings per size and per step
! this variable depends on the type of rings, of the system studied as well 
! as of the search depth. 
! NUMA is used as a reference to allocate almost all tabs during rings
! search and analysis. NUMA is a key variable - tweak with caution !  

  if (CALC_R0) then
! Here NUMA can be very big
    NUMA=10000
#ifdef MPI
!   Ring properties to store data for ring's barycenters
!   if system with 3 chemical species
    if (BARYCROUT) then
      do j_p=0,n_p-1
        nbre_tranche_p10(j_p)=NUMA*3*TAILLD*(cf_p(j_p)-cd_p(j_p)+1)
        displs_p10(j_p)=NUMA*3*TAILLD*(cd_p(j_p)-1)
      enddo
    endif
#endif
    if (t_p .eq. 0)  write (6, 019)
    call TRINGS
  endif

  NUMA=5000
#ifdef MPI
!   Ring properties to store data for ring's barycenters
!   if system with 3 chemical species
  if (BARYCROUT) then
    do j_p=0,n_p-1
      nbre_tranche_p10(j_p)=NUMA*3*TAILLD*(cf_p(j_p)-cd_p(j_p)+1)
      displs_p10(j_p)=NUMA*3*TAILLD*(cd_p(j_p)-1)
    enddo
  endif
#endif

  if (CALC_R1) then
    if (t_p .eq. 0) write (6, 020)
    call RINGS
  endif
  if (CALC_R2) then
    if (t_p .eq. 0) write (6, 021)
    call RINGS2
  endif
  if (CALC_R3) then
    if (t_p .eq. 0) write (6, 022)
    call RINGS3
  endif
  if (CALC_R4) then
    if (t_p .eq. 0) write (6, 023)
    call RINGS4
  endif

  DOAMPAT=.false.

  if (CALC_PRINGS .or. CALC_STRINGS) then

    deallocate(CONTJ)
    deallocate(VOISJ)
    if (t_p .eq. 0) write (6, 018)
    if (CALC_STRINGS) then
      if (t_p .eq. 0) write (6, 024)
    endif
    call PRIM_DIJKSTRA

  endif

  if (FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) deallocate(CMOY)
  if(CALC_RPROP .or. FACTATRING .or. FACTATPNA .or. FACTATRMAX .or. FACTATRMIN) deallocate(LA_COUNT)

#ifdef MPI

deallocate(DRED)
deallocate(DIRR)

#endif

015 FORMAT (/,"**************************** Rings ****************************")
001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ",a16," allocation of ",a15)
018 FORMAT (/,"*********************** Primitive Rings ***********************")
019 FORMAT (/,19x,"All rings in the unit cell")
020 FORMAT (/,22x,"King's rings")
021 FORMAT (/,22x,"Guttman's Rings")
022 FORMAT (/,20x,"King's rings + homopolar bonds")
023 FORMAT (/,20x,"Guttman's + homopolar bonds")
024 FORMAT (/,23x,"and Strong rings")

END SUBROUTINE
