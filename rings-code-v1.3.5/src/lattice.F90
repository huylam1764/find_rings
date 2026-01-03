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

DOUBLE PRECISION FUNCTION f_dot_product (a, b)

DOUBLE PRECISION, DIMENSION(3), INTENT(IN) :: a, b
INTEGER :: DIM
f_dot_product = 0.0d0

do  DIM=1, 3
  f_dot_product = f_dot_product + a(DIM)*b(DIM)
enddo

END FUNCTION

SUBROUTINE f_cross_product (a, b, c)

DOUBLE PRECISION, DIMENSION(3), INTENT(IN) :: a, b
DOUBLE PRECISION, DIMENSION(3), INTENT(INOUT) :: c

c(:)=0.0d0

c(1) = a(2)*b(3) - a(3)*b(2)
c(2) = a(3)*b(1) - a(1)*b(3)
c(3) = a(1)*b(2) - a(2)*b(1)

END SUBROUTINE

SUBROUTINE LATTICE

!
! Compute lattice angles from lattice vectors
! Lattice vector modules
! Lattice volume
! Reciprocal lattice parameters
!

USE PARAMETERS

IMPLICIT NONE

DOUBLE PRECISION, DIMENSION(3) :: TMPLA
INTERFACE
  DOUBLE PRECISION FUNCTION f_dot_product (a, b)
    DOUBLE PRECISION, DIMENSION(3), INTENT(IN) :: a, b
  END FUNCTION
  SUBROUTINE f_cross_product (a, b, c)
    DOUBLE PRECISION, DIMENSION(3), INTENT(IN) :: a, b
    DOUBLE PRECISION, DIMENSION(3), INTENT(INOUT) :: c
  END SUBROUTINE
END INTERFACE

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "Lattice"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB)=COUNTER

if (LATTYPE .eq. 1) then

  modv(1)=sqrt(lvect(1,1)**2+lvect(1,2)**2+lvect(1,3)**2)
  modv(2)=sqrt(lvect(2,1)**2+lvect(2,2)**2+lvect(2,3)**2)
  modv(3)=sqrt(lvect(3,1)**2+lvect(3,2)**2+lvect(3,3)**2)

  ALPHA= (lvect(3,1)*lvect(2,1)+lvect(3,2)*lvect(2,2)+lvect(3,3)*lvect(2,3))/(modv(2)*modv(3))
  BETA = (lvect(1,1)*lvect(3,1)+lvect(1,2)*lvect(3,2)+lvect(1,3)*lvect(3,3))/(modv(1)*modv(3))
  GAMA = (lvect(1,1)*lvect(2,1)+lvect(1,2)*lvect(2,2)+lvect(1,3)*lvect(2,3))/(modv(1)*modv(2))

  if (ALPHA.eq.0.0d0) then
    ALPHA = PI/2.0d0
    SALPHA = 1.0d0
    CALPHA = 0.0d0
  else
    ALPHA = acos(ALPHA)
    SALPHA = sin(ALPHA)
    CALPHA = cos(ALPHA)
  endif
  if (BETA.eq.0.0d0) then
    BETA = PI/2.0
    SBETA = 1.0d0
    CBETA = 0.0d0
  else
    BETA = acos(BETA)
    SBETA = sin(BETA)
    CBETA = cos(BETA)
  endif
  if (GAMA.eq.0.0d0) then
    GAMA = PI/2.0d0
    SGAMA = 1.0d0
    CGAMA = 0.0d0
  else
    GAMA = acos(GAMA)
    SGAMA = sin(GAMA)
    CGAMA = cos(GAMA)
  endif

  if (ALPHA.eq.0.0d0 .and. BETA.eq.0.0d0 .and. GAMA.eq.0.0d0) then
    if (t_p .eq. 0) then
      write (6, 002)
      write (6, 003)
      write (6, 004) PACKAGE_BUGREPORT
    endif
#ifdef MPI
    call MPI_FINALIZE(info_p)
#endif
    STOP
  endif

else

  if (ALPHA.eq.0.0d0 .and. BETA.eq.0.0d0 .and. GAMA.eq.0.0d0) then
    if (t_p .eq. 0) then
      write (6, 002)
      write (6, 003)
      write (6, 004) PACKAGE_BUGREPORT
    endif
#ifdef MPI
    call MPI_FINALIZE(info_p)
#endif
    STOP
  endif

  if (ALPHA.eq.90.0) then
    ALPHA = PI/2.0d0
    SALPHA = 1.0d0
    CALPHA = 0.0d0
  else
    ALPHA = ALPHA*PI/180.0d0
    SALPHA = sin(ALPHA)
    CALPHA = cos(ALPHA)
  endif
  if (BETA.eq.90.0) then
    BETA = PI/2.0d0
    SBETA = 1.0d0
    CBETA = 0.0d0
  else
    BETA = BETA*PI/180.0d0
    SBETA = sin(BETA)
    CBETA = cos(BETA)
  endif
  if (GAMA.eq.90.0) then
    GAMA = PI/2.0d0
    SGAMA = 1.0d0
    CGAMA = 0.0d0
  else
    GAMA = GAMA*PI/180.0d0
    SGAMA = sin(GAMA)
    CGAMA = cos(GAMA)
  endif

  lvect(1,1) = modv(1)
  lvect(1,2) = 0.0d0
  lvect(1,3) = 0.0d0
  lvect(2,1) = modv(2)*CGAMA
  lvect(2,2) = modv(2)*SGAMA
  lvect(2,3) = 0.d0
  lvect(3,1) = modv(3)*CBETA
  LTEMP = (CALPHA - CBETA*CGAMA)/SGAMA
  lvect(3,2) = modv(3)*LTEMP
  lvect(3,3) = modv(3)*sqrt(SBETA*SBETA - LTEMP*LTEMP)

endif

VOLUME=(lvect(1,2)*lvect(2,3)-lvect(1,3)*lvect(2,2))*lvect(3,1)
VOLUME=VOLUME+(lvect(1,3)*lvect(2,1)-lvect(1,1)*lvect(2,3))*lvect(3,2)
VOLUME=VOLUME+(lvect(1,1)*lvect(2,2)-lvect(1,2)*lvect(2,1))*lvect(3,3)
VOLUME=abs(VOLUME)

do i=1,3
  maxv(i)=max(lvect(1,i),lvect(2,i))
  maxv(i)=max(maxv(i),lvect(3,i))
enddo

! Reciprocal lattice parameters !

  call f_cross_product (lvect(2,:), lvect(3,:), TMPLA)
  lrecp(1,:) = TMPLA / f_dot_product(lvect(1,:), TMPLA)
  call f_cross_product (lvect(3,:), lvect(1,:), TMPLA)
  lrecp(2,:) = TMPLA / f_dot_product(lvect(2,:), TMPLA)
  call f_cross_product (lvect(1,:), lvect(2,:), TMPLA)
  lrecp(3,:) = TMPLA / f_dot_product(lvect(3,:), TMPLA)

! modules of the reciprocal lattice vectors

modr(1)=sqrt(lrecp(1,1)**2+lrecp(1,2)**2+lrecp(1,3)**2)
modr(2)=sqrt(lrecp(2,1)**2+lrecp(2,2)**2+lrecp(2,3)**2)
modr(3)=sqrt(lrecp(3,1)**2+lrecp(3,2)**2+lrecp(3,3)**2)

modr(:) = 2.0*PI*modr(:)

QMIN=min(modr(1),modr(2))
QMIN=min(QMIN,modr(3))

! Creation of the matrix to convert fractional to cartesian coordinates

z=sqrt(abs(1 - CALPHA*CALPHA-CBETA*CBETA-CGAMA*CGAMA + 2*CALPHA*CBETA*CGAMA))
z=z/SGAMA
ftodc(1,1)=modv(1)/(2**FRACTYPE)
ftodc(1,2)=0.0d0
ftodc(1,3)=0.0d0
ftodc(2,1)=modv(2)*CGAMA/(2**FRACTYPE)
ftodc(2,2)=modv(2)*SGAMA/(2**FRACTYPE)
ftodc(2,3)=0.0d0
ftodc(3,1)=modv(3)*CBETA/(2**FRACTYPE)
ftodc(3,2)=modv(3)*((CALPHA-CBETA*CGAMA)/SGAMA)/(2**FRACTYPE)
ftodc(3,3)=modv(3)*z/(2**FRACTYPE)

! If the box is non-cubic symetric the smallest modulus of the
! lattice vector is choosed as minimum radius for the eval of g(r)

if (HASBOX) then
  BOX=min(modv(1),modv(2))
  BOX= min(BOX,modv(3))
  if (GLASS) then
    DMAX=modv(1)*sqrt(2.0)/2.0
  else
    DMAX=BOX/2.0
  endif
  DELTA=DMAX/(dble(NUMBER_OF_DELTA_R))
else
  BOX=0.0d0
  DMAX=0.0d0
  DELTA=0.0d0
endif

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

#ifdef MPI

NOA=0
call MPI_REDUCE(TIME_PANEL(NSUB),NOA,1,MPI_INTEGER,MPI_SUM,0,mpi_comm_world,info_p)
if (t_p .eq. 0) then
TIME_PANEL(NSUB)=NOA
NS=cf_p(t_p)-cd_p(t_p)+1
endif

#endif

002 FORMAT ("Problem with the lattice parameters\nPlease check input file")
003 FORMAT (/,"Exiting",/)
004 FORMAT (/, "Report a bug to <",A13">",/)

END SUBROUTINE
