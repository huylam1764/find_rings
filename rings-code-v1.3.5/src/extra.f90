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

MODULE EXTRA


!******************* Trajectories *******************
! Output the trajectories of atoms in OpenDX format
! Activate/Inactivate the option: PATHDX=.true./.false.
LOGICAL :: PATHDX=.false.         

!Do you want to print OpenDX data for all steps ?
! 0/1 = yes
! other "DELTA_S" value: print NS/DELTA_S steps
INTEGER :: DELTA_S=1
! DELTA_S is also used to output the positions of the
! barycenters of the rings using the same time scale.

! Print the trajectories for the NVALT"th" particles
! of highest Mean Square Displacement for each chemical species
INTEGER :: NVALT=5
! Note that if for one chemical species the number of particles
! by species NBSPBS for one or more chemical species (i) is < NVALT then
! for this chemical species NVALT for this species will be NBSPBS(i)
!****************************************************

!******************* Strong rings *******************
! Visualize the results of the strong rings analysis
! In OpenDX format
LOGICAL :: DEBUGST=.false.

! If DEBUGST=.true. choose an atom=DEBUGAT
! and a size for ring=2*DEBUGDIM / 2*DEBUGDIM+1

! The debug configuration for Fullerene C60
!INTEGER :: DEBUGAT=45
!INTEGER :: DEBUGDIM=4

! Fulerene C320
INTEGER :: DEBUGAT=265
INTEGER :: DEBUGDIM=9
! Fulerene C540
!INTEGER :: DEBUGAT=259
!INTEGER :: DEBUGDIM=5
!****************************************************

!******************* Barycenters ********************
! Visualize the positions of the barycenter of the
! rings also in the 26 contiguous cells
! Only applied if PBC are also applied
LOGICAL :: DPBC=.false.
!****************************************************

END MODULE EXTRA

