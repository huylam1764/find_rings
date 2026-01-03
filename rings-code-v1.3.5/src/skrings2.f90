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


SUBROUTINE SQKRNG(SNR)

! Total structure factor
! Partials structure factors
! Applicated to the atoms of 'SNR' ring size

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: SNR                            ! Size of ring

DOUBLE PRECISION :: fact_norm

if (allocated(Sij)) deallocate(Sij)
allocate(Sij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Ss_ij"
  STOP
endif
Sij(:,:,:)=0.0d0

do k=1, NS
  if (NPOS(k,SNR) .ne. 0) call FOURIER_TRANS3
enddo

if (allocated(S)) deallocate(S)
allocate(S(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "S"
  STOP
endif
S(:)=0.0d0

fact_norm=0.0d0
do i=1, NSP
  fact_norm=fact_norm + SPPOS(SNR,i)*NSCATTL(i)**2
enddo
fact_norm=fact_norm*NS

do i=1,  NUMBER_OF_Q_POINTS

  do k=1, NSP
  do j=1, NSP

    S(i)=S(i)+Sij(i,k,j)*NSCATTL(k)*NSCATTL(j)

  enddo
  enddo

  S(i)=S(i)/(fact_norm*degeneracy(i))

  do j=1, NSP
  do k=1, NSP

    Sij(i,j,k)=Sij(i,j,k)/(degeneracy(i)*sqrt(SPPOS(SNR,j)*SPPOS(SNR,k))*NS)

  enddo
  enddo

enddo

! To smooth total S(k)
call SMOOTH(S, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)

! To smooth partials Sij(k)
if (allocated(Ss)) deallocate(Ss)
allocate(Ss(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "Ss"
  STOP
endif

! To smooth partials Sij(k)
do i=1, NSP
do j=1, NSP
do k=1, NUMBER_OF_Q_POINTS
  Ss(k)=Sij(k,i,j)
enddo
call SMOOTH(Ss, Q_POINT, NUMBER_OF_Q_POINTS, SIGMA_LISS)
do k=1, NUMBER_OF_Q_POINTS
  Sij(k,i,j)=Ss(k)
enddo
enddo
enddo

deallocate(Ss)

! Compute FZ and BT partials
call FZBT(3)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," SQKRNG allocation of ",a15)

CONTAINS

!************************************************************
!
! this subroutine computes the sine and cosine sums from the
! configuration for all q-vectors needed
!
SUBROUTINE FOURIER_TRANS3

  USE PARAMETERS

  IMPLICIT NONE

  INTEGER :: IDsk

  DOUBLE PRECISION :: qx, qy, qz, qtr, sini, cosi
  DOUBLE PRECISION, DIMENSION (:), ALLOCATABLE :: cij, sik

  allocate(cij(NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "cij" 
    STOP
  endif
  allocate(sik(NSP), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, "sik"
    STOP
  endif

!
! now compute the various fourier transforms
!

  do j=1, NUMBER_OF_QVECT

    l=AnINT((modq(j)-qvmin)/DELTA_Q)+1

    if (l .le. NUMBER_OF_Q_POINTS) then

      do i=1, NSP
        cij(i)=0.d0
        sik(i)=0.d0
      enddo

      qx=qvectx(j)
      qy=qvecty(j)
      qz=qvectz(j)

      do i=1, NPOS(k,SNR)

        IDsk=PPOS(k,SNR,i)
        p1=FULLPOS(IDsk,1,k)
        p2=FULLPOS(IDsk,2,k)
        p3=FULLPOS(IDsk,3,k)
        qtr=qx*p1+qy*p2+qz*p3
        sini=sin(qtr)
        cosi=cos(qtr)
        sik(LOT(IDsk))=sik(LOT(IDsk))+sini
        cij(LOT(IDsk))=cij(LOT(IDsk))+cosi

      enddo

      do i=1, NSP
      do m=1, NSP

        Sij(l,i,m)=Sij(l,i,m) + cij(i)*cij(m) + sik(i)*sik(m)

      enddo
      enddo

    endif

  enddo

  deallocate(cij)
  deallocate(sik)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FOURIER_TRANS3 allocation of ",a15)

END SUBROUTINE

END SUBROUTINE SQKRNG


