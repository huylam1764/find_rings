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

#include "version.h"
!
! Global output routine
!

SUBROUTINE WRITE_OUTPUT

USE PARAMETERS
USE EXTRA

IMPLICIT NONE

!  Writting of the global output file

  open (unit=11, file=NOM_OUT, action="write", status='unknown')

  write (6, 600) NOM_OUT
  write (11, 596)
  write (11, 597) VERSION
  write (11, 598)
  write (11, 599) SYSTLABEL
  write (11, *)
  write (11, 601) NS
  write (11, 602) NA
  write (11, *)
  write (11, 637) 
  write (11, 603) lvect(1,1), lvect(1,2), lvect(1,3)
  write (11, 603) lvect(2,1), lvect(2,2), lvect(2,3)
  write (11, 603) lvect(3,1), lvect(3,2), lvect(3,3)
  write (11, 615) ALPHA*180.d0/PI, BETA*180.d0/PI, GAMA*180.d0/PI
  write (11, *)
  write (11, 638) 
  write (11, 603) lrecp(1,1), lrecp(1,2), lrecp(1,3)
  write (11, 603) lrecp(2,1), lrecp(2,2), lrecp(2,3)
  write (11, 603) lrecp(3,1), lrecp(3,2), lrecp(3,3)
  write (11, *)
  if (PBC) write (11, '(/,"Periodic Boundary Conditions applied during the calculation")')
  write (11, *)
  write (11, 616) VOLUME, REAL_DENSITY
  write (11,608) NSP
  do i=1, NSP
    write (11, 609) i, TL(i), VOL_DENSITY(i), NBSPBS(i)
  enddo
  write (11, 611, ADVANCE='NO')
  do i=1, NSP
    if (INDEX_FORM(i) .eq. 1) then
      write (11, '(A2,2x)', ADVANCE='NO') TL(i)
    else
      call CHARINT(SPIND, INDEX_FORM(i))
      write (11, '(A2,A3,2x)', ADVANCE='NO') TL(i), SPIND(2:LEN_TRIM(SPIND))
    endif
  enddo
  write (11, *)
  write (11, *)
  write (11, 612)
  do i=1, NSP
    write (11, 635) TL(i), NSCATTL(i), XSCATTL(i), MASS(i), "COV", RVDW(i)
  enddo
  write (11, 613)
  if (CALC_GR) then 
    write (11, '("  =>  g(r) radial distribution functions have been computed")')
    write (11, 604) DELTA, NUMBER_OF_DELTA_R
    write (11, '(5x," including g(r), G(r), d(n), gij(r), Gij(r), and dnij(r)")')
    write (11, '(5x," including Bathia-Thornton gxx(r)")')
    write (11, 606)
    write (11, *)
  endif
  if (CALC_SQ) then 
    write (11, '("  =>  S(q) structure factors have been computed from FFT[g(r)]")')
    write (11, '("  =>  Both for neutrons and X-rays scattering")')
    write (11, 605) DELTA_Q, NUMBER_OF_Q_POINTS
    write (11, '(5x," including S(q), Sij(q), neutron-weighted functions g(r), G(r), D(r) and T(r)")')
    write (11, '(5x," and partial structure factors named fz/al/bt respectively for:")') 
    write (11, '(5x,"  the Faber-Ziman, Ahscroft-Langreth and Bathia-Thornton formalism")')
    write (11, 607)
    write (11, *)
  endif
  if (CALC_SK) then 
    write (11, '("  =>  S(q) structure factors have been computed from Debye equation")')
    write (11, '("  =>  Both for neutrons and X-rays scattering")')
    write (11, '(5x," including S(q), Sij(q) partial structure factors")')
    write (11, '(5x," partial structure factors are named fz/al/bt respectively for:")') 
    write (11, '(5x,"  the Faber-Ziman, Ahscroft-Langreth and Bathia-Thornton formalism")')
    write (11, '(10x," Mesh for the calculation: ",2(I3," x "),I3)') NKPTS(1), NKPTS(2), NKPTS(3)
    write (11, '(10x," Number of Q vectors: ",I10)') NUMBER_OF_QVECT
    write (11, 639)
    write (11, *)
  endif
  if (CALC_GK) then 
    write (11, '("  =>  g(r) radial distribution functions have been computed from FFT[S(q) Debye]")')
    write (11, 604) DELTA, NUMBER_OF_DELTA_R
    write (11, '(5x," including g(r), G(r), d(n), gij(r), Gij(r), and dnij(r)")')
    write (11, '(5x," including Bathia-Thornton gxx(r)")')
    write (11, 606)
    write (11, *)
  endif
  if (CALC_BONDS) then
    write (11, '("  =>  Bonding properties have been calculated")')
    write (11, '(5x," including edge/corner sharing statistics and tetrahedra ratio ")')
    write (11, 617)
    write (11, *)
  endif
  if (CALC_ANG) then
    write (11, '("  => Bond angles and dihedral angles distributions have been computed")')
    write (11, 618) DELTA_ANG, NUMBER_OF_DELTA_ANG
    write (11, 619)
    write (11, *)
  endif
  if (CALC_MSD) then
    write (11, '("  => The MSD Mean Square Displacement has been computed")')
    write (11, '(5x," including correlated and uncorrelated MSD for:")')
    write (11, '(10x," species MSD (with diffusion coefficient D)")')
    write (11, '(10x," directional MSD X, Y, Z, XY, XZ, YZ")')
    if (MSDEA) write (11, '(10x, "MSD for the single atoms")')
    write (11, 620)
    write (11, *)
  endif
  if (CALC_VAC) then 
    write (11, '("  => Void sizes and distributions have been computed")')
    write (11, '(5x," including RDF for number and size distribution")')
    write (11, 621)
    write (11, *)
  endif
  if (CALC_RINGS) then 
    write (11, '("  => Ring statistics have been computed")')
    if (LTLT .eq. 0) then 
      write (11, '(5x,"=>  Using all atoms as nodes")')
    else
      write (11, '(5x,"=>  Using the ",A2," atoms as nodes")') TL(TLT)
    endif
    if (ABAB) write (11, '(5x,"=>  Pure ABAB rings - useful in a 3=< chemical species system")')
    write(11, '(5x,"=>  The maximum search depth has been set to ",I2," nodes")') TAILLD
    if (CALC_R0) write (11, '(10x," Analysis of all ''closed-path'' in the simulation box (no particular properties)")')
    if (CALC_R1) write (11, '(10x," King''s shortest path rings analysis")')
    if (CALC_R2) write (11, '(10x," Guttman''s shortest path rings analysis")')
    if (CALC_R3) write (11, '(10x," King''s S.P. rings analysis + take into account homopolar bonds")')
    if (CALC_R4) write (11, '(10x," Guttman''s S.P. rings analysis + take into account homopolar bonds")')
    if (CALC_PRINGS) write (11, '(10x," Primitive rings analysis")')
    if (CALC_STRINGS) write (11, '(10x," Strong rings analysis")')
    if (BARYCROUT) write (11, '(10x," Compute and output rings barycenters positions in OpenDX format")')
    write (11, '(5x," including the irreducible rings analysis for the Shortest")')
    write (11, '(5x," and the King'' rings, the full ring list for the first MD step ... ")')
    if (CALC_RPROP) then 
      write (11, '(10x," Detailed ring properties have been computed")')
      if (RING_P1) then
        write (11, '(10x," including: - 1st and 2nd neighbors distances and coordination numbers")')
        write (11, '(22x,"- Direct and dihedral angles")')
        write (11, '(22x,"- Pseudo-diameters average value and deviation")')
        write (11, '(22x,"- Chemical composition of the rings")')
      endif
      if (RING_P2) then
        write (11, '(10x," including Rings[g(r)] and Rings[s(q)] for barycenters of n-membered rings")')
      endif
      if (RING_P3) then
        write (11, '(10x," including Rings[s(q)] for atoms at the origin of n-membered rings")')
      endif
      if (RING_P4) then
        write (11, '(10x," including Rings[s(q)] for atoms in n-membered rings")')
      endif
      if (RING_P5) then
        write (11, '(10x," including Rings[s(q)] for each size of ring - all rings taken separately")')
      endif
    endif
    write (11, 622) 
    write (11, *)
  endif
  if (DXOUT) then
    write (11, '("  => Construction of OpenDX input file for the visualization")')
    if (IDOUT) write (11, '(5x," => Using atomic species/mass as color map")')
    if (RNGOUT) write (11, '(5x," => Using ring factor as color map")')
    if (DRNGOUT) write (11, '(5x," => Using Delta ring factor as color map (DeltaQSR applied to Rings)")')
    if (RADOUT) write (11, '(5x," => Using atomic radius as color map")')
    if (VACOUT) write (11, '(5x," => Voids visualization")')
    if (DXTETRA) write (11, '(5x," => Tetrahedra visualization")')
    if (PATHDX) then
      call CHARINT(Nom1, NVALT)
      TEXT=''
      TEXT="     => Trajectory of the "//Nom1(2:LEN_TRIM(Nom1))//"th particles of highest MSD for each chemical species"
      write (11, *) TEXT(1:LEN_TRIM(TEXT))
    endif
    write (11, 623)
    write (11, *)
  endif

  write (11, *)
  write (11, 596)
  write (11, 636) VERSION
  write (11, 598)
  close(11)

  deallocate(RVDW)
  deallocate(MASS)
  deallocate(NSCATTL)
  deallocate(XSCATTL)

  write (6, 633) NOM_OUT
  write (6, 634)

596 FORMAT ("/**********************************************************************************************************")
597 FORMAT ("*",37x,"RINGS V",A3," GLOBAL OUTPUT FILE",39x,"*")
598 FORMAT ("**********************************************************************************************************/")
636 FORMAT ("*",33x,"RINGS V",A3," END OF GLOBAL OUTPUT FILE",36x,"*")
599 FORMAT ("System Name:",20x,A15)
600 FORMAT (/,"Writting of output file: ",A15)
601 FORMAT ("Number of MD steps:",10x,I5)
602 FORMAT ("Number of atoms: ",14x,I4)
603 FORMAT ("Lattice Vector: ",17x,3(2x,f10.7))
604 FORMAT ("with delta(r) = ",f10.6," Ang for the space discretization [",I4," delta(r)]")
605 FORMAT ("with delta(q) = ",f10.6," Ang^-1 for the reciprocal space discretization [",I4," delta(q)]")
606 FORMAT ("output files are located in the new 'gr' directory")
607 FORMAT ("output files are located in the new 'sq' directory")
608 FORMAT (/,"Number of Species =",i3,/)
609 FORMAT ("Number density of atom",I3,"/",A2," =",f10.6," At/Ang^3 with Number of atoms =",I4)
611 FORMAT (/,"Computed empirical formula :",10x)
612 FORMAT ("Atomic species parameters used in the calculation:")
613 FORMAT (/,"Computation options:",/)
615 FORMAT ("Lattice Angles:",10x,"Alpha= ",f7.3,", Beta= ",f7.3," and Gamma= ",f7.3)
616 FORMAT ("Volume= ",f10.4," Angstrom^3   and real density= ",f10.4," g/cm^3")
617 FORMAT ("output files are located in the new 'bonds' directory")
618 FORMAT ("with delta(°) = ",f10.6," degrees for the angular discretization [",I4," delta(°)]")
619 FORMAT ("output files are located in the new 'angles' directory")
620 FORMAT ("output files are located in the new 'msd' directory")
621 FORMAT ("output files are located in the new 'voids' directory")
622 FORMAT ("output files are located in the new 'rstat' directory")
623 FORMAT ("output files are located in the new 'dx' directory")
633 FORMAT (/,A15," succesfully written")
634 FORMAT (/,"All files have been succesfully written",/)
635 FORMAT ("For atom ",A2,": ",/,5x,"Neutron scattering length = ",f7.3," fm",/ &
            5x,"X-rays scattering length = ",f7.3," e.u.",/,5x,"Atomic mass       = ",f7.3, &
            " g/mol",/,5x"Radius (",A3,")      = ",f7.3," Angstrom ")
637 FORMAT ("Direct lattice parameters")
638 FORMAT ("Reciprocal lattice parameters")
639 FORMAT ("output files are located in the new 'sk' directory")

END SUBROUTINE WRITE_OUTPUT
