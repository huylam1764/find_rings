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

SUBROUTINE ALLOCRINGS

!
! Memory allocation for ring statistics
!

USE PARAMETERS

if (allocated(RPAT)) deallocate(RPAT)
allocate(RPAT(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "RPAT"
  STOP
endif
if (allocated(CPAT)) deallocate(CPAT)
allocate(CPAT(NA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "CPAT"
  STOP
endif
if (allocated(VPAT)) deallocate(VPAT)
allocate(VPAT(NA,MAXN), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "VPAT"
  STOP
endif
if (allocated(RES_LIST)) deallocate(RES_LIST)
allocate(RES_LIST(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "RES_LIST"
  STOP
endif
if (allocated(APNA)) deallocate(APNA)
allocate(APNA(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "APNA"
  STOP
endif
if (allocated(NRING)) deallocate(NRING)
allocate(NRING(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "NRING"
  STOP
endif
if (allocated(NIRR)) deallocate(NIRR)
allocate(NIRR(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "NIRR"
  STOP
endif
if (allocated(INDR)) deallocate(INDR)
allocate(INDR(TAILLD,NUMA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "INDR"
  STOP
endif
if (allocated(NIRRAT)) deallocate(NIRRAT)
allocate(NIRRAT(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "NIRRAT"
  STOP
endif
if (allocated(PNA)) deallocate(PNA)
allocate(PNA(TAILLD,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "PNA"
  STOP
endif
if (allocated(MAXPNA)) deallocate(MAXPNA)
allocate(MAXPNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MAXPNA"
  STOP
endif
if (allocated(MINPNA)) deallocate(MINPNA)
allocate(MINPNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "MINPNA"
  STOP
endif
if (allocated(INDRAT)) deallocate(INDRAT)
allocate(INDRAT(TAILLD,NUMA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "INDRAT"
  STOP
endif
if (allocated(INDRING)) deallocate(INDRING)
allocate(INDRING(TAILLD,NUMA,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "INDRING"
  STOP
endif
if (allocated(LIRR)) deallocate(LIRR)
allocate(LIRR(TAILLD,NUMA,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "LIRR"
  STOP
endif
if (allocated(RINGSAVED)) deallocate(RINGSAVED)
allocate(RINGSAVED(TAILLD,NUMA,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "RINGSAVED"
  STOP
endif
if (allocated(RINGORD)) deallocate(RINGORD)
allocate(RINGORD(TAILLD,NUMA,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, NAME_SUB(NSUB), "RINGORD"
  STOP
endif

if (FACTATRING) then
  if (allocated(ATRING)) deallocate(ATRING)
  allocate(ATRING(TAILLD,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "ATRING"
    STOP
  endif
  ATRING(:,:,:)=0
endif

if (DOAMPAT) then
  if (allocated(AMPAT)) deallocate(AMPAT)
  allocate(AMPAT(NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "AMPAT"
    STOP
  endif
  AMPAT(:,:)=0
endif

if (FACTATPNA .or. RING_P3) then
  if (allocated(ATPNA)) deallocate(ATPNA)
  allocate(ATPNA(TAILLD,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "APNAT"
    STOP
  endif
  ATPNA(:,:,:)=0
endif

if (FACTATRMAX) then
  if (allocated(ATRMAX)) deallocate(ATRMAX)
  allocate(ATRMAX(NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "ATRMAX"
    STOP
  endif
  ATRMAX(:,:)=0
endif

if (FACTATRMIN) then
  if (allocated(ATRMIN)) deallocate(ATRMIN)
  allocate(ATRMIN(NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "ATRMIN"
    STOP
  endif
  ATRMIN(:,:)=0
endif

if (BARYCROUT) then
  if (allocated(BARYC)) deallocate(BARYC)
  allocate(BARYC(TAILLD,NUMA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "BARYC"
    STOP
  endif
  if (allocated(IBARYC)) deallocate(IBARYC)
  allocate(IBARYC(TAILLD,NUMA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "IBARYC"
    STOP
  endif
  BARYC(:,:,:,:)=0.0d0
  IBARYC(:,:,:,:)=0.0d0
endif
if (CONSOUT) then
  if (allocated(POA)) deallocate(POA)
  allocate(POA(TAILLD,3), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, NAME_SUB(NSUB), "POA"
    STOP
  endif
endif

! End of allocation / Initialisation

MAXPNA(:,:)=0
MINPNA(:,:)=0
PNA(:,:,:)=0
NRING(:,:)=0
NIRR(:,:)=0
INDRAT(:,:)=0
NIRRAT(:,:)=0
INDRING(:,:,:)=0
RINGORD(:,:,:,:)=0

if (t_p .eq. 0) write (6, '(/,13x," => Allocation of memory complete <= ")')

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ALLOCRINGS from ",a15," allocation of ",a15)

END SUBROUTINE
