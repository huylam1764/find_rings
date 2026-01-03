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


!################################################################
!   This is the RINGS code include file which contains:		#
!           -  Variables					#
!           -  Structures					#
!       used all along the code and classified as follow:       #
!								#
!           - LOGICAL type variables				#
!           - LOGICAL (:) type variables			#
!           - LOGICAL (:,:) type variables			#
!								#
!           - INTEGER type variables				#
!           - INTEGER(:)  type variables			#
!           - INTEGER(:,:) type variables			#
!           - INTEGER(:,:,:) type variables			#
!           - INTEGER(:,:,:,:) type variables   		#
!           - INTEGER(:,:,:,:,:) type variables			#
!								#
!           - CHARACTER type variables				#
!           - CHARACTER(:) type variables			#
!           - CHARACTER(:,:) type variables			#
!           - CHARACTER(:,:,:) type variables			#
!								#
!           - REAL type variables				#
!								#
!           - DOUBLE PRECISION type variables			#
!           - DOUBLE PRECISION(:) type variables		#
!           - DOUBLE PRECISION(:,:) type variables		#
!           - DOUBLE PRECISION(:,:,:) type variables		#
!           - DOUBLE PRECISION(:,:,:,:) type variables		#
!								#
!           - STRUCTURES definitions				#
!								#
!           - MPI // Only variables                             #
!								#
!    furthermore inside this first selection variables		#
!   have been sorted by routines when necessary/possible	#
!################################################################

#include "header-mpi.h"

MODULE PARAMETERS

#ifdef MPI

! MPI Declarations
USE DCL

#endif

IMPLICIT NONE

!#################################### LOGICAL VARIABLES ####################################!

!************************************ Outputting ******************************************!

! To be read in the file named 'options' !

LOGICAL :: CALC_GR=.false.       ! 1/0 Compute radial distribution function					!
LOGICAL :: CALC_SQ=.false.       ! 1/0 Compute structure factor from radial distribution function		!
LOGICAL :: CALC_SK=.false.       ! 1/0 Compute structure factor from k-points sampling			        !
LOGICAL :: CALC_GK=.false.       ! 1/0 Compute RDFs from FFT[S(k) Debye]                                        !
LOGICAL :: CALC_BONDS=.false.    ! 1/0 Compute bond statistics							!
LOGICAL :: CALC_ANG=.false.      ! 1/0 Compute angle statistics							!
LOGICAL :: CALC_MSD=.false.      ! 1/0 Compute mean square displacement 				        !
LOGICAL :: MSDEA=.false.         ! 1/0 Compute single atom MSD							!
LOGICAL :: CALC_RINGS=.false.    ! 1/0 Compute rings statistics							!
LOGICAL :: CALC_R0=.false.       ! 1/0 Find all existing rings in the box					!
LOGICAL :: CALC_R1=.false.       ! 1/0 Shortest Path analysis						        !
LOGICAL :: CALC_R2=.false.       ! 1/0 King's analysis							        !
LOGICAL :: CALC_R3=.false.       ! 1/0 SP + Homo							        !
LOGICAL :: CALC_R4=.false.       ! 1/0 King's + Homo						                !
LOGICAL :: CALC_PRINGS=.false.   ! 1/0 Compute primitive rings statistics	                    		!
LOGICAL :: CALC_STRINGS=.false.  ! 1/0 Compute strongs rings statistics					        !
LOGICAL :: RING_P1=.false.       ! 1/0 Compute first part of detailed rings properties			        !
LOGICAL :: RING_P2=.false.       ! 1/0 Compute second part of detailed rings properties			        !
LOGICAL :: RING_P3=.false.       ! 1/0 Compute third part of detailed rings properties			        !
LOGICAL :: RING_P4=.false.       ! 1/0 Compute fourth part of detailed rings properties			        !
LOGICAL :: RING_P5=.false.       ! 1/0 Compute fifth part of detailed rings properties			        !
LOGICAL :: CALC_RPROP=.false.    ! 1/0 Compute detailed rings properties (global option)		        !
LOGICAL :: CALC_VAC=.false.      ! 1/0 Compute vacuum statistics						!
LOGICAL :: CALC_CHAINS=.false.   ! 1/0 Compute chains statistics						!
LOGICAL :: DXOUT=.false.         ! 1/0 write/not step.dx data out for OpenDX					!
LOGICAL :: IDOUT=.true.          ! 1/0 Atomic mass + atom label in OpenDX output "step.dx" defaut=.true.	!
LOGICAL :: RADOUT=.false.        ! 1/0 Covalent radius + atom label in OpenDX output "step.dx"		        !
LOGICAL :: RNGOUT=.false.        ! 1/0 Atmoic Ring's factor + atom label in OpenDX output "step.dx"		!
LOGICAL :: DRNGOUT=.false.       ! 1/0 Delta Atmoic Ring's factor + atom label in OpenDX output "step.dx"	!
LOGICAL :: VACOUT=.false.        ! 1/0 Add Vacuum in OpenDX ouptut "vac_step.dx"			        !
LOGICAL :: EVOLOUT=.false.       ! 1/0 Output/Compute Evol-files for g(r), s(q), angles and bonds properties	!
LOGICAL :: HASBOX=.false.        ! 1/0 There is a simulation box or not	                                        !
LOGICAL :: PBC=.true.            ! 1/0 Enable or disable periodic boundary conditions                           !
LOGICAL :: FRAC=.false.          ! 1/0 Lattice relatives or reals positions for atoms                           !
LOGICAL :: ABAB=.false.          ! 1/0 Enable or disable only ABAB rings if more than 3 chemical species        !
LOGICAL :: AAAA=.false.          ! 1/0 Enable or disable only AAAA chains                                       !
LOGICAL :: ACAC=.false.          ! 1/0 Enable or disable only ABAB chains                                       !
LOGICAL :: ISOLATED=.false.      ! 1/0 1-2-2-1 chains or N-2-2-N N=1,3 ... chains                               !
LOGICAL :: BARYCROUT=.false.     ! 1/0 Enable or disable opendx ring's barycenters positions along the MD run   !
LOGICAL :: DXTETRA=.false.       ! 1/0 Enable or disable the ouput of tetrahedra in opendx format               !
LOGICAL :: ATOMIC_UNITS=.false.  ! 1/0 Atomic coordinates in atomic units                                       !

! Only in the parameters.f90 module file !

LOGICAL :: FULLANI=.false.       ! 1/0 Enable or disable saving 'full.ani' positions files default=.false.      !
LOGICAL :: CONSOUT=.false.       ! 1/0 Enable or disable the output of each ring / chains in .xyz format        !
LOGICAL :: OUTRINGS=.true.       ! 1/0 Same as CONSOUT but only for the first MD step                           !

! utils.f90 !

LOGICAL :: GLASS=.true.          ! 1/0 if the structure is 'cubic' (90/90/90) or not (if crystal 60/60/60)      !

! *rings*.f90 !

LOGICAL :: FACTATRING=.false.    ! 1/0 Calculate atomic ring factor using the RN variable (thesis S. LE ROUX)   !
LOGICAL :: FACTATPNA=.false.     ! 1/0 Calculate atomic ring factor using the PN  variable (thesis S. LE ROUX)  !
LOGICAL :: FACTATRMAX=.false.    ! 1/0 Calculate atomic ring factor using the Pmax var (thesis S. LE ROUX)      !
LOGICAL :: FACTATRMIN=.false.    ! 1/0 Calculate atomic ring factor using the Pmin var (thesis S. LE ROUX)      !
LOGICAL :: CALC_DQSR=.false.     ! 1/0 Compare Dqsr (file named 'dqsr.dat' in the 'data' dir) and ring factor   !
LOGICAL :: CALC_LOWD=.false.     ! 1/0 Compare Charge (file named 'lowd.dat' in the 'data' dir) and ring factor !
LOGICAL :: RUNSEARCH             ! 1/0 Run ring statistics in the case of 3 or more species                     !
LOGICAL :: ADDSPEC               ! 1/0 Add to chain in the ring case of 3 or more species                       !
LOGICAL :: DOAMPAT=.false.       ! 1/0 if CALC_R1,R2,R3 or R4 to known if there is paths > TAILLD               !
LOGICAL :: SAUT, SSAUT
LOGICAL :: FOUND
LOGICAL :: PATHOUT
LOGICAL :: FIRR, PIRR
LOGICAL :: HOMO
LOGICAL :: DOSEARCH
LOGICAL :: DEBUG=.false.         ! Debug option for primitive rings search see primrings.F90 to set up details  !

! bonds.F90 / escs.F90 !

LOGICAL :: OUTGEO=.false.        ! Output the exact local structural environment for each atom in the box       !

! input.f90 !

LOGICAL :: DEBUGINP=.false.      ! Debug input reading by printing variable as soon as they have been read      !

! *rings.F90 !

LOGICAL :: TBR=.false.
LOGICAL :: ALC=.false.

! sk.F90 !

LOGICAL :: XCOR=.false.          ! If true then approximate the X-rays structure factor using the atomic number !
                                 ! Otherwise, and default, we do the exact k point dependent calculation !

!##########################################################################################!

!#################################### LOGICAL (:) VARIABLES ####################################!

! allocprims.f90 / primrings.F90 !

LOGICAL, DIMENSION(:), ALLOCATABLE :: CHK, CHK2

!##########################################################################################!

!################################### LOGICAL (:,:) VARIABLES ###################################!

! rings2.f90 / rings4.f90 !

LOGICAL, DIMENSION(:,:), ALLOCATABLE :: STMP

!##########################################################################################!


!###################################### INTEGER VARIABLES #####################################!

!***************************************** Misc *******************************************!

INTEGER :: h=0, i=0, j=0, k=0, l=0, m=0, n=0, o=0, p=0, r=0, t=0, u=0, v=0
INTEGER :: NOA, NOB, NOC, NOD, NOE
INTEGER :: COUNTER, RATE_COUNT, MAX_COUNT
INTEGER :: NSUB, NTSUB, TSUB, ERR
INTEGER :: NL, NC, NSI, NSJ
INTEGER :: NUMBER_OF_I
INTEGER :: DTV, PROBE, NARG
INTEGER :: NBONDS, NDX, NBX, IDR
INTEGER :: GR_INDEX
INTEGER :: SUM_INDEX
INTEGER :: ANG_I
INTEGER :: FINISH, INDEXMSF
INTEGER :: Id1, Id2, Id, GtBsize
INTEGER :: SPIRR
INTEGER :: L_TOT, LA_TOT
INTEGER :: NUMA, SC
INTEGER :: PATH, NNP, NNA
INTEGER :: LOA, LOB, LOC
INTEGER :: MAXAT, MINAT
INTEGER :: MAXST, MINST
INTEGER :: VASP ! For the type of the XDATCAR file

!*************************************** Defined ******************************************!

INTEGER :: NA, NUMBER_OF_A              ! Number of atom in the box					!
INTEGER :: NSP, NSP_BY_STEP             ! Number of species						!
INTEGER :: NS, NOS, NSTP                ! Number of DM steps = Number of configurations			!
INTEGER :: NUMBER_OF_DELTA_R            ! Number of Delta(r) for the evaluation of g(r) 		!
INTEGER :: NUMBER_OF_DELTA_Q            ! Number of Delta(q) for the evaluation of s(k)                 !
INTEGER :: NUMBER_OF_Q_POINTS, NQP      ! Number of q-points for the evaluation of s(k)                 !
INTEGER :: NUMBER_OF_DELTA_ANG          ! Number of Delta(teta) for the angle distribution		!
INTEGER :: NSBG                         ! Number of step between each geomerty				!
INTEGER :: TAILLE_REF, TAILLD           ! Depth for rings hunt						!
INTEGER :: TAILLE, TAILLH, TAILLT       ! Depth for rings hunt						!
INTEGER :: TAILLC                       ! Depth for chains hunt                                         !
INTEGER :: NDV, DDV                     ! Discretisation for vacuum eval				!
INTEGER :: FIRST_INDEX, LAST_INDEX      ! Index of MSF files						!
INTEGER :: TLT, NTLT
INTEGER :: NUMBER_OF_QMOD               ! Number of Qvect modulus                                       !
INTEGER :: NUMBER_OF_QVECT              ! Number of Qvectors                                            !
INTEGER :: LTLT                         ! Ring's hunt species (0=all)                                   !
INTEGER :: CTLT                         ! Chain's hunt species (0=all)                                  !
INTEGER :: LATTYPE                      ! Lattice parameters type                                       !
INTEGER :: FRACTYPE=0                   ! Fractional coordinates:                                       !
                                        ! 0 : box corner has coordinate (0,0,0)                         !
                                        ! 1 : box center has coordinate (0,0,0)                         !
INTEGER :: t_p                          ! Node number in MPI / 0 otherwise                              !

INTEGER :: MAXN=20                      ! The maximun number of neighbors an atom can have              !

!##########################################################################################!


!#################################### INTEGER(:) VARIABLES #####################################!

!************************************* defined ********************************************!

INTEGER, DIMENSION(200) :: TIME_PANEL                      ! Subroutine timing				!
INTEGER, DIMENSION(:), ALLOCATABLE :: LOT
INTEGER, DIMENSION(:), ALLOCATABLE :: NBSPBS               ! Number of atom of species=index_1 		!
INTEGER, DIMENSION(:), ALLOCATABLE :: INDEX_FORM, REFP     ! Formula index				!

! bonds.F90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: TOT_GS, TOT_GSA, TGS, TGSA
INTEGER, DIMENSION(:), ALLOCATABLE :: SA_COUNT
INTEGER, DIMENSION(:), ALLOCATABLE :: NTETRA

! pathdx.F90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: PNAT, NVAL

! dx.F90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: Cloned
INTEGER, DIMENSION(:), ALLOCATABLE :: Clonedwith

! voids.F90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: NVAC, DAC, NPVAC, PIDVA

! alloc*rings.F90 - rings.F90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: RPAT, CPAT
INTEGER, DIMENSION(:), ALLOCATABLE :: RES_LIST
INTEGER, DIMENSION(:), ALLOCATABLE :: APNA, SPNA
INTEGER, DIMENSION(:), ALLOCATABLE :: VALID

! r-prop.f90 / pr-prop.f90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: NUMFULL

! barycr.f90 / r-prop?.f90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: SPOS

! sk.f90 !

INTEGER, DIMENSION(:), ALLOCATABLE :: degeneracy,  hkl_to_qvmod
INTEGER, DIMENSION(3) :: NKPTS

! primrings.F90 !

INTEGER, DIMENSION(2) :: PRIMSTAT
INTEGER, DIMENSION(:), ALLOCATABLE :: QUEUE, RINGSTAT, STRRNG
INTEGER, DIMENSION(:), ALLOCATABLE :: NPRING, MATDIST, TOTEST, TOTEST2

!#################################### INTEGER (:,:) VARIABLES ###################################!

! sk.f90 - utils.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: NFLOT, NFBSP

! alloc*rings.F90 - rings.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE, TARGET :: INDR, INDSR
INTEGER, DIMENSION(:,:), ALLOCATABLE, TARGET :: NRING
INTEGER, DIMENSION(:,:), ALLOCATABLE :: VPAT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: INDRAT, NIRRAT, NIRR
INTEGER, DIMENSION(:,:), ALLOCATABLE :: ATRMSX, ATRMSN
INTEGER, DIMENSION(:,:), ALLOCATABLE :: AMPAT, ATRMAX, ATRMIN
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MAXPNA, MINPNA, MAXSNA, MINSNA

! primrings.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: PRING, SRING, SNIRR
INTEGER, DIMENSION(:,:), ALLOCATABLE :: QUERNG, VREF, TABNUR2
INTEGER, DIMENSION(:,:), ALLOCATABLE :: PRINGORD, PRINGSAV
INTEGER, DIMENSION(:,:), ALLOCATABLE, TARGET :: SNRING
INTEGER, DIMENSION(:,:), POINTER :: TABNUR, TABID
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MATDIST2

! rfact.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: NBATRING

! r-prop.f90 / r-prop2.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: BNUMFULL
INTEGER, DIMENSION(:,:), ALLOCATABLE :: DIEDRALFULL

! barycr.f90 / r-prop?.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: NPOS

! dx.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: IndexR

! pathdx.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: NAT


! bonds.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: TOT_GEOMS
INTEGER, DIMENSION(:,:), ALLOCATABLE :: NUM_GS
INTEGER, DIMENSION(:,:), ALLOCATABLE :: NUM_GSA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MA_COUNT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: ST_COUNT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: TETRA

! dmtx.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: CONTJ, CONTC

! rfact.f90 - cdqsr.f90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: CONTX

! escs.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: CORT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: EDGET
INTEGER, DIMENSION(:,:), ALLOCATABLE :: DEFT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: CORTA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: EDGETA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: DEFTA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: TDA

! voids.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: DDVAC

! write.F90 !

INTEGER, DIMENSION(:,:), ALLOCATABLE :: PPNAMIN, PPNAMAX

!##########################################################################################!


!#################################### INTEGER VARIABLES #################################!

! dx.F90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: ClStatIJ

! bonds.F90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MT_COUNT
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MAT_COUNT
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: LA_COUNT
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: VOISK
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: TOT_GEOMSA

! escs.F90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: CORNER
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: EDGE
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: DEF
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: CORNERA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: EDGEA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: DEFA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: TDSA

! dmtx.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: VOISJ

! rfact.f90 - cdqsr.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: VOISX

! angles.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: SUM_ANGA

! allocrings.F90 - rings.F90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: INDRING, INDSRING, LIRR
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: ATRING, ATPNA, MATPNA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: ATRING2, STPNA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: PNA, SNA

! primrings.F90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: SRINGSAVED
INTEGER, DIMENSION(:,:,:), POINTER :: TABSAVR
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: TABSAVR2

! r_prop.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: RINGSAVED
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: CNUMFULL, IDBAR
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: ANGULARFULL

! barycr.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: PPOS

! write.f90 !

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: PPNA

!##########################################################################################!


!################################## INTEGER(:,:,:,:) VARIABLES #################################!

! angles.f90 !

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: ANGLEA
INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: SSUM_ANGA
INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: SUM_ANGD

! allocrings.F90 - rings.F90 !

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE, TARGET :: RINGORD

! allocprims.f90 - primrings.F90 !

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE, TARGET :: SRINGORD
INTEGER, DIMENSION(:,:,:,:), POINTER :: TABORDR
INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: TABORDR2

! r_prop.f90 / pr-prop.f90 !

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: COORDINGFULL

! voids.F90 !

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: IDVAC

!##########################################################################################!


!################################### INTEGER(:,:,:,:,:) VARIABLES ##############################!

! angles.f90 !

INTEGER, DIMENSION(:,:,:,:,:), ALLOCATABLE :: SANGLEA
INTEGER, DIMENSION(:,:,:,:,:), ALLOCATABLE :: ANGLED
INTEGER, DIMENSION(:,:,:,:,:), ALLOCATABLE :: SSUM_ANGD


!##########################################################################################!


!################################# INTEGER(:,:,:,:,:,:) VARIABLES ##############################!

! angles.f90 !

INTEGER, DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: SANGLED


!##########################################################################################!


!###################################### CHARACTER VARIABLES ####################################!

! Misc !

CHARACTER (LEN=50) :: SYSTLABEL                          ! System name for information   		!
CHARACTER (LEN=5) :: NOM_INPUT="input"
CHARACTER (LEN=3) :: DATA_FORM                           ! Format of data file				!
CHARACTER (LEN=50) :: NOM_FILE                           ! Name of the configuration(s) data file(s)	!
CHARACTER (LEN=13) :: MSF_ROOT
CHARACTER (LEN=50) :: NOM_OUT
CHARACTER (LEN=15) :: MSF_F
CHARACTER (LEN=17) :: NOM_MSF
CHARACTER (LEN=8) :: NOM_TIME="Walltime"
CHARACTER (LEN=15) :: sdate, stime, szone                ! Starting date and time                       !
CHARACTER (LEN=15) :: edate, etime, ezone                ! Ending date and time                         !

! write.f90 !

CHARACTER (LEN=5) :: xaxis="xaxis", yaxis="yaxis"
CHARACTER (LEN=11) :: D2DAT="msd/msd.dat"
CHARACTER (LEN=11) :: D2AGR="msd/msd.agr"
CHARACTER (LEN=15) :: D2nacDAT="msd/msd-nac.dat"
CHARACTER (LEN=15) :: D2nacAGR="msd/msd-nac.agr"
CHARACTER (LEN=21) :: D2dirnacDAT="msd/dir/msd-nac-d.dat"
CHARACTER (LEN=21) :: D2dirnacAGR="msd/dir/msd-nac-d.agr"
CHARACTER (LEN=17) :: D2dirDAT="msd/dir/msd-d.dat"
CHARACTER (LEN=17) :: D2dirAGR="msd/dir/msd-d.agr"
CHARACTER (LEN=19) :: BONDS="bonds/bond-prop.dat"
CHARACTER (LEN=8) :: DIST="dist.dat"
CHARACTER (LEN=12) :: NDGR  ! Name of the ".dat" file for the plot of all the partials g(r) / G(r) !
CHARACTER (LEN=12) :: NAGR  ! Name of the grace file for the plot of all the partials g(r) / G(r) !
CHARACTER (LEN=21) :: NDGR_TOT, NAGR_TOT
CHARACTER (LEN=21) :: NDGGR_TOT, NAGGR_TOT
CHARACTER (LEN=21) :: TRAGR, TRDAT
CHARACTER (LEN=21) :: DRAGR, DRDAT
CHARACTER (LEN=15) :: NDGRTOT, NAGRTOT
CHARACTER (LEN=10) :: NDSsp="sq/ssp.dat" ! Name of the ".dat" file for the plot of "Ss" S(q)=f(Gab(r))    !
CHARACTER (LEN=10) :: NASsp="sq/ssp.agr"
CHARACTER (LEN=12) :: SPS="sq/sumsp.dat" ! File for the averaged sum of partials "S" structure factors    !
CHARACTER (LEN=12) :: SAS="sq/sumsp.agr"
CHARACTER (LEN=13) :: SPSS="sq/sumsps.dat" ! File for the averaged sum of partials "Ss" strc factors      !
CHARACTER (LEN=13) :: SASS="sq/sumsps.agr"
CHARACTER (LEN=50) :: FILE0
CHARACTER (LEN=18) :: FILE1, FILE2, FILE3, FILE4

! dx.f90 !

CHARACTER (LEN=7) :: OBJ="Object "
CHARACTER (LEN=13) :: DATAF=" data follows"
CHARACTER (LEN=38) :: CLASS0=""" class array type float rank 0 items "
CHARACTER (LEN=48) :: CLASS7=""" class array type string rank 1 shape 15 items "
CHARACTER (LEN=48) :: CLASS9=""" class array type string rank 1 shape 15 items "
CHARACTER (LEN=46) :: CLASS3=""" class array type float rank 1 shape 3 items "
CHARACTER (LEN=4) :: DLABEL
CHARACTER (LEN=48) :: CLASS8=""" class array type string rank 1 shape 15 items "
CHARACTER (LEN=48) :: CLASS10=""" class array type string rank 1 shape 15 items "
CHARACTER (LEN=44) :: CLASSC=""" class constantarray type int rank 0 items "
CHARACTER (LEN=44) :: CLASS2=""" class array type int rank 1 shape 2 items "
CHARACTER (LEN=44) :: CLASST=""" class array type int rank 1 shape 3 items "
CHARACTER (LEN=36) :: CLASSI=""" class array type int rank 0 items "
CHARACTER (LEN=21) :: ITEM1=" items 1 data follows"
CHARACTER (LEN=200) :: TEXT

! misc !

CHARACTER (LEN=2) :: CHOOSE
CHARACTER (LEN=2) :: A1, A2
CHARACTER (LEN=2) :: ATOT
CHARACTER (LEN=20) :: NOM_TMP
CHARACTER (LEN=15) :: NTMP, NTMP2, NTMP3, Nstep, Nomx, Nomy
CHARACTER (LEN=15) :: Nom, Nom1, Nom2, Nom3, Nom4, Nom5
CHARACTER (LEN=40) :: NomSys, NomS
CHARACTER (LEN=100) :: TGES
CHARACTER (LEN=100) :: TGESA
CHARACTER (LEN=16) :: SPIND
CHARACTER (LEN=15) :: NDGRij_Dnij
CHARACTER (LEN=3) :: writegr
CHARACTER (LEN=16) :: DISTGR
CHARACTER (LEN=50) :: DATANG, AGRANG, ANGFILE

! pathdx.f90 !

CHARACTER (LEN=70) :: PATHFILE

! debugdx.f90 !

CHARACTER (LEN=40) :: GLABEL

! *rings.F90 !

CHARACTER (LEN=50) :: FILETOOPEN
CHARACTER (LEN=40) :: NOM_BARYC, IRR_BARYC

!##########################################################################################!


!##################################### CHAR VARIABLES ###################################!

! Misc !

CHARACTER (LEN=2), DIMENSION(:), ALLOCATABLE :: TL, FTAB          ! Label of species=index_1	    				!
CHARACTER (LEN=2), DIMENSION(:), ALLOCATABLE :: TAB_OF_TYPE       ! List of atom by name(species)=indx_1, by DM step=indx_2	!
CHARACTER (LEN=2), DIMENSION(:), ALLOCATABLE :: LABEL             ! Label of species=index in input				!
CHARACTER (LEN=22), DIMENSION(:), ALLOCATABLE :: LMSF             ! List of Fireball .msf data files 				!
CHARACTER (LEN=30), DIMENSION(200) :: NAME_SUB

! write.f90 !

CHARACTER (LEN=18), DIMENSION(4) :: NDS=(/"sq/sq-neutrons.dat", "sq/sq-xrays.dat   ", "sk/sk-neutrons.dat", "sk/sk-xrays.dat   "/)
CHARACTER (LEN=18), DIMENSION(4) :: NAS=(/"sq/sq-neutrons.agr", "sq/sq-xrays.agr   ", "sk/sk-neutrons.agr", "sk/sk-xrays.agr   "/)
CHARACTER (LEN=19), DIMENSION(2) :: NSS=(/"sk/skl-neutrons.dat", "sk/skl-xrays.dat   "/)
CHARACTER (LEN=19), DIMENSION(2) :: NSD=(/"sk/skl-neutrons.agr", "sk/skl-xrays.agr   "/)
CHARACTER (LEN=6), DIMENSION(0:6) :: RIF=(/"-0.dat", "-1.dat", "-2.dat", "-3.dat", "-4.dat", "-5.dat", "-6.dat"/)
CHARACTER (LEN=6), DIMENSION(0:6) :: RIFA=(/"-0.agr", "-1.agr", "-2.agr", "-3.agr", "-4.agr", "-5.agr", "-6.agr"/)
CHARACTER (LEN=6), DIMENSION(0:6) :: RIFX=(/"-0.xyz", "-1.xyz", "-2.xyz", "-3.xyz", "-4.xyz", "-5.xyz", "-6.xyz"/)
CHARACTER (LEN=2), DIMENSION(5) :: BT=(/"NN", "NC", "CC", "ZZ", "NZ"/)
CHARACTER (LEN=27), DIMENSION(5) :: BTPS, BTAGR
CHARACTER (LEN=30), DIMENSION(:), ALLOCATABLE :: LDG                ! List of output gr+dn ".dat" files				!
CHARACTER (LEN=30), DIMENSION(:), ALLOCATABLE :: LAGR               ! List of xmgrace gr+dn ".agr" files			!
CHARACTER (LEN=25), DIMENSION(:), ALLOCATABLE :: LDSP               ! ".dat" files for the plot of parials "S" strc factors	!
CHARACTER (LEN=25), DIMENSION(:), ALLOCATABLE :: LAGR_S_FILE
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: LPSS               ! ".dat" files for the plot of parials "Ss" strc factors	!
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: LAGR_Ss_FILE
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: LPS                ! ".dat" files of parials ponderated "Sp" strc factors	!
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: LAGR_Sp_FILE
CHARACTER (LEN=15), DIMENSION(:), ALLOCATABLE :: LDGR, LDGRT
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: FZPS
CHARACTER (LEN=27), DIMENSION(:), ALLOCATABLE :: FZAGR
CHARACTER (LEN=23), DIMENSION(:), ALLOCATABLE :: E_GR, E_DN
CHARACTER (LEN=23), DIMENSION(:), ALLOCATABLE :: EvolCS, EvolES
CHARACTER (LEN=20), DIMENSION(:), ALLOCATABLE :: MSDFILE
CHARACTER (LEN=20), DIMENSION(:), ALLOCATABLE :: MSDFAGR
CHARACTER (LEN=24), DIMENSION(:), ALLOCATABLE :: MSDnacFILE
CHARACTER (LEN=24), DIMENSION(:), ALLOCATABLE :: MSDnacFAGR
CHARACTER (LEN=26), DIMENSION(:), ALLOCATABLE :: RINGDFILE
CHARACTER (LEN=26), DIMENSION(:), ALLOCATABLE :: CHAINFILE
CHARACTER (LEN=26), DIMENSION(:), ALLOCATABLE :: IRRFILE


!##########################################################################################!

!#################################### CHARACTER (:,:) VARIABLES ##################################!

CHARACTER (LEN=100), DIMENSION(:,:), ALLOCATABLE :: LISTE_GEOMS
CHARACTER (LEN=100), DIMENSION(:,:), ALLOCATABLE :: LISTE_GEOMSA

!##########################################################################################!

!################################### CHARACTER (:,:,:) VARIABLES #################################!

! CHARACTER (LEN=12), DIMENSION(:,:,:), ALLOCATABLE :: LGEO
CHARACTER (LEN=100), DIMENSION(:,:,:), ALLOCATABLE :: LGEO

!##########################################################################################!



!###################################### REAL VARIABLES ####################################!

DOUBLE PRECISION :: ALPHA, BETA, GAMA                 ! Lattice Angles				   !
DOUBLE PRECISION :: SALPHA, SBETA, SGAMA
DOUBLE PRECISION :: CALPHA, CBETA, CGAMA
REAL :: LTEMP

!##########################################################################################!



!###################################### DOUBLE VARIABLES ##################################!

! Misc !

DOUBLE PRECISION :: w=0.0d0, x=0.0d0, y=0.0d0, z=0.0d0
DOUBLE PRECISION, PARAMETER :: PI=acos(-1.0d0)
DOUBLE PRECISION, PARAMETER :: AVOGADRO=6.02214179d0
DOUBLE PRECISION, PARAMETER :: AU_TO_ANG=0.52917721d0
DOUBLE PRECISION :: p1, p2, p3
DOUBLE PRECISION :: TIME_TOT, tstat
DOUBLE PRECISION :: BOX, BOXS2
DOUBLE PRECISION :: BASE
DOUBLE PRECISION :: TETA
DOUBLE PRECISION :: DC
DOUBLE PRECISION :: DELTA_ANG
DOUBLE PRECISION :: DELTA_T                             ! Pas de temps du calcul de DM, pour output		!
DOUBLE PRECISION :: DELTA                               ! Discretisation for the computation of g(r)		!
DOUBLE PRECISION :: DELTA_Q                             ! Discretisation for the computation of S(k)		!
DOUBLE PRECISION :: TOTAL_DENSITY, REAL_DENSITY
DOUBLE PRECISION :: SUML, XSUML
DOUBLE PRECISION :: DMAX                                ! Max interactomic distance                             !
DOUBLE PRECISION :: QMIN                                ! Minimum module of reciprocal lattice vectors          !

! gr.F90 !

DOUBLE PRECISION :: Dij, Dil, Din, D1ij, Vij
DOUBLE PRECISION :: VOLUME
DOUBLE PRECISION :: SHELL_VOLUME
DOUBLE PRECISION :: Gr_cutoff

! sq.f90 !

DOUBLE PRECISION :: Phi, Sinus_phi

! sk.f90 !

DOUBLE PRECISION :: MOY, PROD_OF_X
DOUBLE PRECISION :: NORM_FACT
DOUBLE PRECISION :: NORM_TOT
DOUBLE PRECISION :: Rmax, Sinus_Fact_Rmax, Fact_Rmax
DOUBLE PRECISION :: SIGMA_LISS
DOUBLE PRECISION :: qvmod, qvmax, qvmin
DOUBLE PRECISION :: QMAX

! skrings.F90 !

DOUBLE PRECISION :: SCATT_L

! dx.f90 !

DOUBLE PRECISION :: minspec, maxspec

! vacuum.f90 !

DOUBLE PRECISION :: Dcut, RMOY, MVAC, MAXVAC, MINVAC, DELV, MNVAC, DELTV

!##########################################################################################!


!#################################### DOUBLE VARIABLES ##################################!

! Misc !

DOUBLE PRECISION, DIMENSION(3) :: BOX_SIZE, BOX_S,fact
DOUBLE PRECISION, DIMENSION(3) :: Rij, Ril, Rim, Dab, VAR                       ! Position vector				   !
DOUBLE PRECISION, DIMENSION(3) :: R2ij, R2Cor, RCm, RCm2
DOUBLE PRECISION, DIMENSION(3) :: modv, maxv                                    ! Lattice parameters	    			   !
DOUBLE PRECISION, DIMENSION(3) :: modr                                          ! Reciprocal lattice parameters 		   !
DOUBLE PRECISION, DIMENSION(27) :: pDij
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: S_LENGTH
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: VOL_DENSITY                      ! Volumic densities for each type of atom=index_1  !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: MASS, M_SS
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: RVDW, R_DW
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Dcte                             ! Diffusion Cte					   !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: DIST_IJ, DIST_JI
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: CMOY

! sq.f90 !

DOUBLE PRECISION, DIMENSION(2) :: C_Box
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: NSCATTL          ! Neutron scattering Length and scattering cross section of species=index !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: XSCATTL          ! X-rays scattering Length and scattering cross section of species=index  !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: S, XS            ! Neutron / X-rays total structure factor \\ Go=f(G(r))			  !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Ss, XSs          ! Neutrons / X-rays total structure factor \\ Go=f(G(r))	          !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: SUM_OF_S         ! Sum of the partial structure factor \\ Goij                             !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: SUM_OF_Ss        ! Sum of the partial strc fact \\ (sin(piqr/Rmax)/(piqr/Rmax))            !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Xi               ! Number fraction of species=index                                        !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: GrTOT            ! Total RDF from b(i) average of Gij(r) used to compare with Neutron exp  !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: XGrTOT           ! Total RDF from b(i) average of Gij(r) used to compare with X-rays exp   !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: GgrTOT           ! Total RDF from b(i) average of Gij(r) used to compare with Neutron exp  !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: XGgrTOT          ! Total RDF from b(i) average of Gij(r) used to compare with X-rays exp   !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Gr_T
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Trn, Trx
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Drn, Drx
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Q_POINT

! ttable.f90 !

DOUBLE PRECISION, DIMENSION(200) :: REAL_TIME
DOUBLE PRECISION, DIMENSION(200) :: PERCENT

! gr.F90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Gr_TOT, Ggr_TOT  ! Total RDF from DM coord can be used to compare with exp 		    !
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: SHELL_VOL        ! Shell volume as a function of d=(index-0.5)DELTA		    !

! sk.f90 - utils.f90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: FNBSPBS
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: modq
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: qvectx, qvecty, qvectz

! vacuum.f90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: GRVAC, DNVAC
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: DVAC

! rfact.f90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: TOTRING
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: FCTRTOT

! *rings.F90 !

DOUBLE PRECISION, DIMENSION(3) :: CBARY

! r-prop.f90 / pr-prop.f90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: MTABL
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: DISTL
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ETDISTL
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: DIEDRAL
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ETDIEDRAL

! skrings.F90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: MBARY, NUMBYC
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: RSTOTR, STOTR
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: TSR, STSR

! write.f90 !

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: MOYPUR, MOYRED
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: MOYPAT, MOYRAT
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ECTYPE, ECTYP, ECTYPAT, ECTAT
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: IRRED, RED
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: REDAT, IRRAT
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: TOTPSTEP
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: RNAMAX, RNAMIN
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: EVMAX, EVMIN

!##########################################################################################!


!################################## DOUBLE VARIABLES ##################################!

! Misc !

DOUBLE PRECISION, DIMENSION(3,3) :: lvect                                      ! Lattice vectors			    !
DOUBLE PRECISION, DIMENSION(3,3) :: ftodc, lrecp                               ! Reciprocal lattice vectors                 !
DOUBLE PRECISION, DIMENSION(27,3) :: pRij, pvect

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: POS_OF_ATOMS, POA, POA2       ! Atm=indx_1, coord=indx_2(1=x, 2=y, 3=z)    !

! gr.F90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: GCUT, Gr_CUT                  ! g(r) cutoff for first neighbors.	    !
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: TOT_Gr
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: GrTOTtn, GrTOTtx

! sq.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Stx, Stn

! fzbt.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: BTij                         ! Bathia-Thornton Partial g(r)/s(q)          !

! bonds.F90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ECT_GEOMSA

! escs.F90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ETYPE
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: CTYPE
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: DETYPE
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ETYPEA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: CTYPEA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: DETYPEA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ETDA

! voids.F90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VVAC, PIDVAC
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: GREVAC, DNEVAC

! msd.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: DRIFT, MDRIFT, COR
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: D2i, D2iNAC

! rfact.f90 !

!DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: FCTRTOT
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: CMRING
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: MATRING

! r_prop.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: DISTLFULL
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ANGULAR
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: ETANGULAR


! r-prop?.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: SPPOS


! sk.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: qvect

! skrings.F90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: RS, RSs, RSs_ij
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: SsR, SsTOTR

! skr.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: FULLSQ

! dx.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Clone

! write.f90 !

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VPNA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: EPNA
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: DXTAB

!##########################################################################################!


!################################# DOUBLE PRECISION (:,:,:) VARIABLES #################################!

! Misc !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: FULLPOS, FULLVEL
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: NFULLPOS, NFPOS
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: ECART_TYPE

! r_prop.f90 / pr-prop.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: COORDING, ETCOORDING
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: DISTIJ, ETDISTIJ
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: RINGNSP

! gr.F90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Gr_ij, Ggr_ij        ! Average of the RDF on all the MD run				    !
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Dn_ij                ! Average of the Dn on all the MD run				    !

! sq.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Sij, Spij            ! Partial structure factor 	    		    !
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Ss_ij, Ssij          ! Partial structure factor

! fzbt.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: FZSij

! msd.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: D2ij, D2ijNAC, D2dir, D2dirNAC

! vacuum.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: GVAC, PVAC

! rfact.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: DRATRING, VATRING, RATRING

! skr.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: BTRSij, FULLBTQ

!##########################################################################################!


!################################ DOUBLE PRECISION (:,:,:,:) VARIABLES ################################!

! gr.F90 !

DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: Gij ! RDF distance=index_1, atom_a=index_2, atom_b=index_3, step=index_4  !
DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: Dn  ! Dn distance=index_1, atom_a=index_2, atom_b=index_3, step=index_4   !

! *rings.F90

DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: BARYC, IBARYC


! r_prop.f90 / pr-prop.f90 !

DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: DISTIJFULL
DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: BARYFULL

! skrings.F90 !

DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: SsR_ij, SsRij, FZRSij
DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: FULLSQP, FULLFZQ

!##########################################################################################!


!################################ Ring Structure Definition ###############################!
                                                                   !
TYPE RING                                                          !
  INTEGER :: INDICE                                                !
  INTEGER :: ELEMENT                                               !
  INTEGER :: NEIGHBOR                                              !      Ring structure definition
  TYPE (RING), POINTER :: PAST                                     ! used in the ring hunt subroutine
  TYPE (RING), POINTER :: NEXT                                     !
END TYPE RING                                                      !
                                                                   !
TYPE (RING), POINTER :: FIRST                                      !
TYPE (RING), POINTER :: ANNEAUX                                    !
TYPE (RING), POINTER :: LINK_A, LINK_B                             !
TYPE (RING), POINTER :: TMP, TMP_SAVE                              !
                                                                   !
!##########################################################################################!


!################################  MPI Variables Definition ###############################!

#ifdef MPI

! All the following tables are mainly used in the rings satistics properties analysis

INTEGER :: NTP

INTEGER, DIMENSION(:), ALLOCATABLE :: DRED, DIRR
INTEGER, DIMENSION(:), ALLOCATABLE :: MPI_SA_COUNT
INTEGER, DIMENSION(:), ALLOCATABLE :: MPI_NVAC
INTEGER, DIMENSION(:), ALLOCATABLE :: MPI_NTETRA

INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_MAXPNA, MPI_MINPNA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_NRING, MPI_NIRR
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_CONTJ
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_INDRAT, MPI_NIRRAT
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_MA_COUNT, MPI_CORTA, MPI_EDGETA, MPI_DEFTA, MPI_TDA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_AMPAT, MPI_ATRMAX, MPI_ATRMIN
INTEGER, DIMENSION(:,:), ALLOCATABLE :: MPI_TETRA

INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MPI_PNA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MPI_MAT_COUNT, MPI_LA_COUNT, MPI_INDRING
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MPI_CORNERA, MPI_EDGEA, MPI_DEFA, MPI_TDSA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MPI_ATRING, MPI_ATPNA
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MPI_VOISJ

INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: MPI_ANGLEA, MPI_SSUM_ANGA
INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: MPI_RINGORD
INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE :: MPI_IDVAC

INTEGER, DIMENSION(:,:,:,:,:), ALLOCATABLE :: MPI_SANGLEA
INTEGER, DIMENSION(:,:,:,:,:), ALLOCATABLE :: MPI_ANGLED, MPI_SSUM_ANGD

INTEGER, DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: MPI_SANGLED

DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: MPI_TOT_Gr
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: MPI_VVAC

DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: MPI_FULLPOS
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: MPI_Ss_ij
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: MPI_D2ij, MPI_D2ijNAC
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: MPI_GVAC

DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: MPI_Gij, MPI_Dn
DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: MPI_BARYC, MPI_IBARYC

#endif

!##########################################################################################!

END MODULE PARAMETERS

! ########################################  EOF ###########################################!

