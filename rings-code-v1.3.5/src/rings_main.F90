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
#include "version.h"

PROGRAM RINGS_CODE

! Rigorous Investigation of Networks Generated Using Simulations - Main routine

USE PARAMETERS

LOGICAL :: isok

#ifdef MPI

! MPI environement initialisation

  call MPI_INIT(info_p)
  call MPI_COMM_RANK(mpi_comm_world, t_p, info_p)
  call MPI_COMM_SIZE(mpi_comm_world, n_p, info_p)

#else

 t_p=0

#endif

!****************** Prog Start ******************

if (t_p .eq. 0) then
  NARG=IARGC()
  if (NARG .eq. 0) then
    write (6, 028) 
    write (6, 029)
#ifdef MPI
    call MPI_FINALIZE(info_p)
#endif
    STOP
  endif
#ifndef MPI
  if (NARG .ge. 2) then
    write (6, 040) 
    write (6, 029)
    STOP
  endif
#endif
  call GetArg(1, NOM_FILE)
endif

select case(NOM_FILE)

case ("-h", "--h", "-help", "--help")

  if (t_p .eq. 0) then
    write (6, 031)
    write (6, 032)
    write (6, 033)
    write (6, 030)
    write (6, 038) PACKAGE_BUGREPORT
  endif
#ifdef MPI
  call MPI_FINALIZE(info_p)
#endif

case ("-v", "--v", "-version", "--version")

  if (t_p .eq. 0) then
    write (6, 032)
#ifdef MPI
    write (6, 039) PACKAGE, VERSION
    write (6, *) "MPI library: ", MPILIBS
#else
    write (6, 041) PACKAGE, VERSION
#endif
    write (6, *) "Compiled using: ", FC
    write (6, *) "Compiler flags: ", FCFLAGS
    write (6, 038) PACKAGE_BUGREPORT
  endif
#ifdef MPI
  call MPI_FINALIZE(info_p)
#endif

case default

  if (t_p .eq. 0) then

    call DATE_AND_TIME(sdate, stime, szone)
    write (6, 001)
    write (6, 002) VERSION
    write (6, 025) sdate(7:8), sdate(5:6), sdate(1:4), stime(1:2), stime(3:4), stime(5:6), szone(1:3), szone(4:5)
    write (6, 001)

  endif

  NSUB=1
  NAME_SUB(NSUB) = "Main"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB)=COUNTER

#ifdef MPI

  call MPI_BCAST(NOM_FILE,50,MPI_CHARACTER,0,mpi_comm_world,info_p)
  call MPI_BARRIER (mpi_comm_world, info_p)
  if (t_p .ne. 0 .and. DEBUGINP) DEBUGINP=.false.

#endif

  call READ_INPUT

#ifdef MPI

!  MPI initialisation, 1= first // on the number of steps NS
  call INITMPI(1, NS)

#endif


  allocate(TAB_OF_TYPE(NA), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 016) t_p, "TAB_OF_TYPE"
    STOP
  endif

!
! Calcul of the lattice
! Angles/Parameters/Volume
!

  call LATTICE

  select case (DATA_FORM)

    case ("ANI")

      NSBG=1
      NOM_FILE='data/'//NOM_FILE

    case ("MSF")

      allocate(FULLVEL(NA,3,NS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 016) t_p, "FULLVEL"
        STOP
      endif

      NOM_FILE="data/full.ani"
#ifdef MPI
      if (t_p .eq. 0) then
         NS=nelem_p
         call TO_READ_MSF
         NS=cf_p(t_p)-cd_p(t_p)+1
      endif
      call MPI_BARRIER (mpi_comm_world, info_p)
#else
      call TO_READ_MSF
#endif

    case ("TRJ")

      allocate(FULLVEL(NA,3,NS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 016) t_p, "FULLVEL"
        STOP
      endif
      NSBG=1
      NOM_FILE='data/'//NOM_FILE

    case ("VAS")

      NSBG=1
      NOM_FILE='data/'//NOM_FILE

    case ("PDB")

      NSBG=1
      NOM_FILE='data/'//NOM_FILE

    case default

      write (6, 003)
      STOP

  end select

  inquire (file=NOM_FILE, exist=isok)
  if (.not.isok) then
    write (6, '("Error, data file does not exist: ",a50)') NOM_FILE
    write (6, '("Exit ...")')
    STOP
  endif

  allocate(FULLPOS(NA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 016) t_p, "FULLPOS"
    STOP
  endif

!
! Calcul of Volumic Density / Mass Density
! Molar Fraction and Formula
!

  call CHEMISTRY

  if (DATA_FORM .eq. 'ANI' .or. DATA_FORM .eq. 'MSF') then
    call READ_FULL_ANI
  elseif (DATA_FORM .eq. 'TRJ') then
    call READ_FULL_TRJ
  elseif (DATA_FORM .eq. 'VAS') then
    call READ_FULL_VAS
  elseif (DATA_FORM .eq. 'PDB') then
    call READ_FULL_PDB
  endif

  if (CALC_GR) then

    if (t_p .eq. 0) write (6, 005)
    call G_OF_R

    if (CALC_SQ) then
#ifdef MPI
      NS=nelem_p
#endif
      if (t_p .eq. 0) then 
        write (6, 006)
        call S_OF_Q
      endif
#ifdef MPI
      NS=cf_p(t_p)-cd_p(t_p)+1
#endif
    endif

  endif

  if (CALC_SK) then

    if (t_p .eq. 0) write (6, 010)
    call S_QK

    if (CALC_GK) then

      if (t_p .eq. 0) then 
        write (6, 011)
        call G_OF_R_FFT
      endif

    endif


  endif

  if (CALC_BONDS .or. CALC_RINGS .or. CALC_CHAINS .or. DXOUT .or. CALC_VAC) then

    if (t_p .eq. 0) write (6, 009)
    call BONDING

  endif

  if (CALC_RINGS .or. CALC_CHAINS .or. CALC_ANG) then

    call DISTMTX(NA, LOT, 0)
    if (CALC_ANG) then

      if (t_p .eq. 0) write (6, 012)
      call ANGLES

    endif

    if (CALC_CHAINS) call INITCHAINS
    if (CALC_RINGS) call INITRINGS

    if (allocated(CONTJ)) deallocate(CONTJ)
    if (allocated(VOISJ)) deallocate(VOISJ)

  endif

  if (CALC_VAC) then

    if (t_p .eq. 0) write (6, 017)
    call VOIDS

  endif

  if (DXOUT) then

    if (t_p .eq. 0) write (6, 013)
    call OPENDX
    if (t_p .eq. 0) then
      deallocate(MAT_COUNT)
      if (RNGOUT) then
        deallocate(RATRING)
        if(DOAMPAT) deallocate(AMPAT)
      endif
      if (DRNGOUT) then
        deallocate(DRATRING)
        if(DOAMPAT) deallocate(AMPAT)
      endif
    endif

  endif

#ifdef MPI
  if (CALC_MSD .and. nelem_p .gt. 1) then
#else
  if (CALC_MSD .and. NS .gt. 1) then
#endif

#ifdef MPI

    if (allocated(FULLPOS)) deallocate(FULLPOS)
    if (allocated(FULLVEL)) deallocate(FULLVEL)
    NS=nelem_p
!  MPI initialisation, 2= second // on the number of atoms NA
    call INITMPI(2, NA)
!  After that we need to re-read data on each node but this time 
!  according to each atoms separetely
    if (DATA_FORM .eq. 'MSF' .or. DATA_FORM .eq. 'TRJ') then
      allocate(FULLVEL(NA,3,NS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 016) t_p, "FULLVEL"
        STOP
      endif
      if (DATA_FORM .eq. 'MSF') then
        NOM_FILE='data/msd.msf'
        call TO_READ_MSF2
      endif
    endif

    allocate(FULLPOS(NA,3,NS), STAT=ERR)
    if (ERR .ne. 0) then
      write (6, 016) t_p, "FULLPOS"
      STOP
    endif

    if (DATA_FORM .eq. 'ANI' .or. DATA_FORM .eq. 'MSF') then
      call READ_FULL_ANI2
    elseif (DATA_FORM .eq. 'TRJ') then
      call READ_FULL_TRJ2
    elseif (DATA_FORM .eq. 'VAS') then
      call READ_FULL_VAS2
    elseif (DATA_FORM .eq. 'PDB') then
      call READ_FULL_PDB2
    endif

#else

    if (DXOUT .and. GLASS) then
      if (allocated(FULLPOS)) deallocate(FULLPOS)
      if (allocated(FULLVEL)) deallocate(FULLVEL)
      if (DATA_FORM .eq. 'MSF' .or. DATA_FORM .eq. 'TRJ') then
        allocate(FULLVEL(NA,3,NS), STAT=ERR)
        if (ERR .ne. 0) then
          write (6, 016) t_p, "FULLVEL 2"
          STOP
        endif
        if (DATA_FORM .eq. 'MSF') call TO_READ_MSF
      endif
      allocate(FULLPOS(NA,3,NS), STAT=ERR)
      if (ERR .ne. 0) then
        write (6, 016) t_p, "FULLPOS 2"
        STOP
      endif

      if (DATA_FORM .eq. 'ANI' .or. DATA_FORM .eq. 'MSF') then
        call READ_FULL_ANI
      elseif (DATA_FORM .eq. 'TRJ') then
        call READ_FULL_TRJ
      elseif (DATA_FORM .eq. 'VAS') then
        call READ_FULL_VAS
      elseif (DATA_FORM .eq. 'PDB') then
        call READ_FULL_PDB
      endif
    endif

#endif

    if (t_p .eq. 0) write (6, 014)
    call MSD

  else
#ifdef MPI
    if (t_p .eq. 0) NS=nelem_p
#endif
  endif

  if (allocated(FULLPOS)) deallocate(FULLPOS)
  if (allocated(FULLVEL)) deallocate(FULLVEL)

  if (t_p .eq. 0) then
    write (6, 007)
    call WRITE_OUTPUT
    if (.not.(FULLANI)) then 
      call SYSTEM('rm -f data/full.ani*')
    else
      write (6,027) 
    endif
  endif

! Tabs to deallocate only here because
! they can be used in dx input construction

  deallocate(TAB_OF_TYPE)
  deallocate(LOT)
  deallocate(TL)
  deallocate(NBSPBS)
  deallocate(VOL_DENSITY)
  deallocate(Xi)
  deallocate(INDEX_FORM)
  deallocate(LABEL)
  deallocate(Gr_CUT)
  deallocate(GCUT)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(1) = COUNTER - TIME_PANEL(1)

#ifdef MPI

  NOA=0
  call MPI_REDUCE(TIME_PANEL(1),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
  if (t_p .eq. 0) then
    TIME_PANEL(1)=NOA
    do i=0, NSUB-1
      TIME_PANEL(1) = TIME_PANEL(1) - TIME_PANEL(NSUB-i)
   enddo
  endif

  call MPI_FINALIZE(info_p)

#else

  do i=0, NSUB-1
    TIME_PANEL(1) = TIME_PANEL(1) - TIME_PANEL(NSUB-i)
  enddo

#endif

  if (t_p .eq. 0) then

    call DATE_AND_TIME(edate, etime, ezone)

    call TIME_TABLE
    write (6, 001)
    write (6, 008) VERSION
    write (6, 026) edate(7:8), edate(5:6), edate(1:4), etime(1:2), etime(3:4), etime(5:6), ezone(1:3), ezone(4:5)
    write (6, 001)

  endif

end select

STOP

001 FORMAT (/,"***************************************************************",/)
002 FORMAT (22x,"RINGS v",A3," Start",/)
003 FORMAT (/,"Wrong Data format in input file: nor ANI, MSF, VAS, TRJ or PDB",/)
005 FORMAT ("********************** g(r) Evaluation ************************")
006 FORMAT (/,"*********************** S(q) Evaluation ***********************")
007 FORMAT (/,"*********************** Global output *************************") 
008 FORMAT (22x,"RINGS v",A3," Stopped",/)
009 FORMAT (/,"********************* Bonding Properties **********************")
010 FORMAT (/,"************************ S(q)/kpoints *************************")
011 FORMAT (/,"**************** g(r) by FFT[S(q)/kpoints] ********************")
012 FORMAT (/,"******************** Angles Distribution **********************")
013 FORMAT (/,"*************** Writting OpenDX input file(s) *****************")
014 FORMAT (/,"***************************** MSD *****************************")
016 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," RINGS_MAIN allocation of ",a15)
017 FORMAT (/,"*************************** Voids *****************************")
025 FORMAT (5X,"Started on ",2(A2,"/"),A4," at ",2(A2,":"),A2," MET ",A3,":",A2," from GMT")
026 FORMAT (5X,"Stopped on ",2(A2,"/"),A4," at ",2(A2,":"),A2," MET ",A3,":",A2," from GMT")
027 FORMAT (/,"*** Warning - the file 'data/full.ani' has not been deleted ***")
028 FORMAT (/,"No input file was specified ... ")
029 FORMAT ("rings -h or rings --help for information",/,/,"Exiting",/)
030 FORMAT ("options:",/, &
            "  -v, --version             version information",/, &
            "  -h, --help                display this help message",/, &
            /,"files:", &
            /,"  R.I.N.G.S. input file see <http://rings-code.sourceforge.net> for details", &
            /,"  R.I.N.G.S. options file see <http://rings-code.sourceforge.net> for details")
031 FORMAT (/,"Usage: rings [OPTION]",/,"       rings [FILE]")
032 FORMAT (/,"Rigorous Investigation of Networks Generated using Simulations R.I.N.G.S.",/)
033 FORMAT ("R.I.N.G.S. is a scientific code developed in Fortran90/MPI",/, &
            " to analyze the results of molecular dynamics simulations.",/, &
            "Its main feature is the analysis of the connectivity using ring statistics.",/)
038 FORMAT (/, "Report a bug to <",A13">",/) 
039 FORMAT (A5," 'MPI parallel' version ",A6,":")
040 FORMAT (/,"Too much arguments on the command line")
041 FORMAT (A5," 'serial' version ",A6,":")

END PROGRAM RINGS_CODE
