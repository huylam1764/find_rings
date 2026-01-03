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


SUBROUTINE SKRNGISO(SNR, SPR, TPR)

! Total structure factor
! Partials structure factors
! Applicated to the atoms of 'SNR' ring size

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: SNR                            ! Size of ring
INTEGER, INTENT(IN) :: SPR                            ! MD Step

CHARACTER (LEN=3), INTENT(IN) :: TPR                  ! 'red' or irr'

if (TPR .eq. 'red') then

! Do loop reducible rings

  do u=1, NRING(SNR,SPR)

    do m=1, SNR
    IDR=RINGORD(SNR,u,m,SPR)
    do l=1, 3
      POA(m,l)=FULLPOS(IDR,l,SPR)
    enddo
    enddo
    call FBARY(SNR, u, CBARY, SPR)
    call BUILDR(SNR, CBARY)
    call FOURIER_TRANS4

  enddo

elseif (TPR .eq. 'irr') then
! Do loop irreducible rings
! Variable SPIRR= to know if there at least on irr ring
! in the list
  do k=1, NIRR(SNR,SPR)

    u=LIRR(SNR,k,SPR)
    do m=1, SNR
    IDR=RINGORD(SNR,u,m,SPR)
    do l=1, 3
      POA(m,l)=FULLPOS(IDR,l,SPR)
    enddo
    enddo
    call FBARY(SNR, u, CBARY, SPR)
    call BUILDR(SNR, CBARY)
    call FOURIER_TRANS4

  enddo

endif

CONTAINS

!************************************************************
!
! this subroutine computes the sine and cosine sums from the
! configuration for all q-vectors needed
!
SUBROUTINE FOURIER_TRANS4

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
!

  do m=1, NUMBER_OF_QVECT

    l=AnINT((modq(m)-qvmin)/DELTA_Q)+1

    if (l .le. NUMBER_OF_Q_POINTS) then

      qx=qvectx(m)
      qy=qvecty(m)
      qz=qvectz(m)

      do i=1,NSP
        cij(i)=0.0d0
        sik(i)=0.0d0
      enddo

      do i=1, SNR

        IDsk=RINGORD(SNR,u,i,SPR)
        qtr=qx*POA(i,1)+qy*POA(i,2)+qz*POA(i,3)
        sini=sin(qtr)
        cosi=cos(qtr)
        sik(LOT(IDsk))=sik(LOT(IDsk))+sini
        cij(LOT(IDsk))=cij(LOT(IDsk))+cosi

      enddo

      do i=1, NSP
      do j=1, NSP
        FULLSQP(SNR,l,i,j)= FULLSQP(SNR,l,i,j) + cij(i)*cij(j)+sik(i)*sik(j)
      enddo
      enddo

    endif

  enddo

  deallocate(cij)
  deallocate(sik)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FOURIER_TRANS4 allocation of ",a15)

END SUBROUTINE

END SUBROUTINE SKRNGISO


