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

SUBROUTINE ALLOCPRIMS

!
! Memory allocation for primitive and strong ring statistics
!

USE PARAMETERS

if (allocated(CPAT)) deallocate(CPAT)
allocate(CPAT(NNA), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "CPAT"
  STOP
endif
if (allocated(VPAT)) deallocate(VPAT)
allocate(VPAT(NNA,MAXN), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "VPAT"
  STOP
endif
if (allocated(APNA)) deallocate(APNA)
allocate(APNA(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "APNA"
  STOP
endif
if (allocated(PNA)) deallocate(PNA)
allocate(PNA(TAILLD,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "PNA"
  STOP
endif
if (allocated(MAXPNA)) deallocate(MAXPNA)
allocate(MAXPNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MAXPNA"
  STOP
endif
if (allocated(MINPNA)) deallocate(MINPNA)
allocate(MINPNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MINPNA"
  STOP
endif
if (allocated(MATDIST)) deallocate(MATDIST)
allocate(MATDIST(NNA), STAT=ERR)
if (ERR .ne. 0)then
   write (6, 001) t_p, "MATDIST"
  STOP
endif
if (allocated(CHK)) deallocate(CHK)
allocate(CHK(NNA), STAT=ERR)
if (ERR .ne. 0)then
   write (6, 001) t_p, "CHK"
  STOP
endif
if (allocated(PRINGORD)) deallocate(PRINGORD)
allocate(PRINGORD(NUMA*10,TAILLE_REF), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "PRINGORD"
  STOP
endif
if (allocated(RINGORD)) deallocate(RINGORD)
allocate(RINGORD(TAILLD,NUMA,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "RINGORD 1"
  STOP
endif
if (allocated(RINGSAVED)) deallocate(RINGSAVED)
allocate(RINGSAVED(TAILLD,NUMA,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "RINGSAVED"
  STOP
endif
if (allocated(PRINGSAV)) deallocate(PRINGSAV)
allocate(PRINGSAV(NUMA*10,TAILLE_REF), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "PRINGSAV"
  STOP
endif
if (allocated(NPRING)) deallocate(NPRING)
allocate(NPRING(NNA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NPRING"
  STOP
endif
if (allocated(NRING)) deallocate(NRING)
allocate(NRING(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NRING"
  STOP
endif
if (allocated(NIRR)) deallocate(NIRR)
allocate(NIRR(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "NIRR"
  STOP
endif
allocate(INDRING(TAILLD,NUMA,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDRING"
  STOP
endif
if (allocated(INDR)) deallocate(INDR)
allocate(INDR(2,NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDR"
  STOP
endif
if (allocated(PRING)) deallocate(PRING)
allocate(PRING(TAILLD,NTLT), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "PRING"
  STOP
endif
if (allocated(QUEUE)) deallocate(QUEUE)
allocate(QUEUE(NNA), STAT=ERR)
if (ERR .ne. 0)then
   write (6, 001) t_p, "QUEUE"
  STOP
endif
if (allocated(TOTEST)) deallocate(TOTEST)
allocate(TOTEST(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
         write (6, 001) t_p, "TOTEST"
  STOP
endif
if (allocated(TOTEST2)) deallocate(TOTEST2)
allocate(TOTEST2(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "TOTEST2"
  STOP
endif

! End of allocation / Initialisation

MAXPNA(:,:)=0
MINPNA(:,:)=0
PNA(:,:,:)=0
NRING(:,:)=0
NIRR(:,:)=0
PRING(:,:)=0
RINGORD(:,:,:,:)=0
INDRING(:,:,:)=0

if (CALC_STRINGS) then

if (allocated(CHK2)) deallocate(CHK2)
allocate(CHK2(NNA), STAT=ERR)
if (ERR .ne. 0)then
   write (6, 001) t_p, "CHK2"
  STOP
endif
if (allocated(SPNA)) deallocate(SPNA)
allocate(SPNA(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SPNA"
  STOP
endif
if (allocated(SNA)) deallocate(SNA)
allocate(SNA(TAILLD,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SNA"
  STOP
endif
if (allocated(MAXSNA)) deallocate(MAXSNA)
allocate(MAXSNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MAXSNA"
  STOP
endif
if (allocated(MINSNA)) deallocate(MINSNA)
allocate(MINSNA(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "MINSNA"
  STOP
endif
if (allocated(SRINGORD)) deallocate(SRINGORD)
allocate(SRINGORD(TAILLD,NUMA,TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SRINGORD"
  STOP
endif
if (allocated(SRINGSAVED)) deallocate(SRINGSAVED)
allocate(SRINGSAVED(TAILLD,NUMA,TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SRINGSAVED"
  STOP
endif
if (allocated(SRING)) deallocate(SRING)
allocate(SRING(TAILLD,NTLT), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SRING"
  STOP
endif
 if (allocated(SNRING)) deallocate(SNRING)
allocate(SNRING(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SNRING"
  STOP
endif
if (allocated(SNIRR)) deallocate(SNIRR)
allocate(SNIRR(TAILLD,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "SNIRR"
  STOP
endif
if (allocated(STRRNG)) deallocate(STRRNG)
allocate(STRRNG(TAILLD), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "STRRNG"
  STOP
endif
if (allocated(INDSRING)) deallocate(INDSRING)
allocate(INDSRING(TAILLD,NUMA,NS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDSRING"
  STOP
endif
if (allocated(INDSR)) deallocate(INDSR)
allocate(INDSR(TAILLD,NUMA), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "INDSR"
  STOP
endif

MAXSNA(:,:)=0
MINSNA(:,:)=0
SNA(:,:,:)=0
SNRING(:,:)=0
SNIRR(:,:)=0
SRING(:,:)=0
SRINGORD(:,:,:,:)=0
INDSRING(:,:,:)=0

endif

if (FACTATRING) then
  if (allocated(ATRING)) deallocate(ATRING)
  allocate(ATRING(TAILLD,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "ATRING"
    STOP
  endif
  ATRING(:,:,:)=0
  if (CALC_STRINGS) then
    if (allocated(ATRING2)) deallocate(ATRING2)
    allocate(ATRING2(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRING2"
      STOP
    endif
    ATRING2(:,:,:)=0
  endif
endif

if (FACTATPNA .or. RING_P3) then
  if (allocated(ATPNA)) deallocate(ATPNA)
  allocate(ATPNA(TAILLD,NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "ATPNA"
    STOP
  endif
  ATPNA(:,:,:)=0
  if (CALC_STRINGS) then
    if (allocated(STPNA)) deallocate(STPNA)
    allocate(STPNA(TAILLD,NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "STPNA"
      STOP
    endif
    STPNA(:,:,:)=0
  endif
endif

if (FACTATRMAX) then
  if (allocated(ATRMAX)) deallocate(ATRMAX)
  allocate(ATRMAX(NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "ATRMAX"
    STOP
  endif
  ATRMAX(:,:)=0
  if (CALC_STRINGS) then
    if (allocated(ATRMSX)) deallocate(ATRMSX)
    allocate(ATRMSX(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRMSX"
      STOP
    endif
    ATRMSX(:,:)=0
  endif
endif

if (FACTATRMIN) then
  if (allocated(ATRMIN)) deallocate(ATRMIN)
  allocate(ATRMIN(NTLT,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "ATRMIN"
    STOP
  endif
  ATRMIN(:,:)=0
  if (CALC_STRINGS) then
    if (allocated(ATRMSN)) deallocate(ATRMSN)
    allocate(ATRMSN(NTLT,NS), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, "ATRMSN"
      STOP
    endif
    ATRMSN(:,:)=0
  endif
endif

if (BARYCROUT) then
  if (allocated(BARYC)) deallocate(BARYC)
  allocate(BARYC(TAILLD,NUMA,3,NS), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "BARYC"
    STOP
  endif
  BARYC(:,:,:,:)=0.0d0
endif
if (CONSOUT) then
  if (allocated(POA)) deallocate(POA)
  allocate(POA(TAILLD,3), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "POA"
    STOP
  endif
endif


if (t_p .eq. 0) write (6, '(/,13x," => Allocation of memory complete <= ")')

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," ALLOCPRIMS allocation of ",a15)

END SUBROUTINE
