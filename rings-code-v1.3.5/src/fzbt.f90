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


SUBROUTINE FZBT(FBVAL)

!
! Compute Faber-Ziman and Bathia-Thornton S(q) from Ashcroft S(q)
!

USE PARAMETERS

INTEGER, INTENT(IN) :: FBVAL

DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Xr


if (NSP .eq. 2) then
  allocate(BTij(NUMBER_OF_Q_POINTS,4), STAT=ERR)
  if (ERR .ne. 0) then
     write (6, 001) t_p, NAME_SUB(NSUB), "BTij"
    STOP
  endif
  BTij(:,:)=0.0d0
endif

allocate(FZSij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB), "FZSij"
  STOP
endif
FZSij(:,:,:)=0.0d0

allocate(Xr(NSP), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB), "Xr"
  STOP
endif

if (FBVAL .le. 2) then
  do l=1, NSP
    Xr(l)=Xi(l)
  enddo
elseif (FBVAL .eq. 3) then
  do l=1, NSP
    Xr(l)=SPPOS(o,l)/SPOS(o) 
! ~ 1.0/NSP, o is define in r-prop3.f90
! and is the size of the ring
  enddo
else
! The value 1.0/NSP is an approximation of the 'ideal' value 
! which can change with homopolar bonds in the ring
  do l=1, NSP
    Xr(l)=1.0/NSP
  enddo
endif

do m=1, NUMBER_OF_Q_POINTS

  do n=1, NSP

    do l=1, NSP

      if (l .eq. n) then

        FZSij(m,n,l) = 1 + (Sij(m,n,l)-1)/Xr(n)

        if (NSP .eq. 2) then
          BTij(m,1) = BTij(m,1) + Xr(l)*Xr(l)*FZSij(m,n,l)
          BTij(m,3) = BTij(m,3) + FZSij(m,n,l)
        endif

      else

        FZSij(m,n,l) = Sij(m,n,l)/sqrt(Xr(n)*Xr(l)) + 1
        if (NSP .eq. 2) then
          BTij(m,1) = BTij(m,1) + Xr(l)*Xr(n)*FZSij(m,n,l)
          BTij(m,3) = BTij(m,3) - FZSij(m,n,l)
        endif

      endif

    enddo

  enddo

  if (NSP .eq. 2) then

    if (NBSPBS(1) .le. NBSPBS(2)) then
      l=1
      n=2
    else
      l=2
      n=1
    endif

    BTij(m,2) = Xr(l)*FZSij(m,l,l) - Xr(n)*FZSij(m,n,n)
    BTij(m,2) = BTij(m,2)+FZSij(m,l,n)*(Xr(n)-Xr(l))
    BTij(m,2) = BTij(m,2)*Xr(n)*Xr(l)
    BTij(m,3) = (BTij(m,3)*Xr(1)*Xr(2) +1)*Xr(1)*Xr(2)
    BTij(m,4) = BTij(m,3)/(Xr(1)*Xr(2))
!    BTij(m,5) = BTij(m,2)/(Xr(n)/ )

  endif

enddo

deallocate(Xr)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," FZBT from ",a15," allocation of ",a15)

END SUBROUTINE

SUBROUTINE GRBT

!
! Compute Bathia-Thornton g(r)
!

USE PARAMETERS

allocate(BTij(NUMBER_OF_DELTA_R,3), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, "BTij"
  STOP
endif
BTij(:,:)=0.0d0

do m=1, NUMBER_OF_DELTA_R

  do n=1, NSP

    do l=1, NSP

      if (l .eq. n) then

        BTij(m,1) = BTij(m,1) + Xi(l)*Xi(l)*Gr_ij(m,n,l)
        BTij(m,3) = BTij(m,3) + Gr_ij(m,n,l)

      else

        BTij(m,1) = BTij(m,1) + Xi(l)*Xi(n)*Gr_ij(m,n,l)
        BTij(m,3) = BTij(m,3) - Gr_ij(m,n,l)

      endif

    enddo

  enddo

  if (NBSPBS(1) .le. NBSPBS(2)) then
    l=1
    n=2
  else
    l=2
    n=1
  endif

  BTij(m,2) = Xi(l)*Gr_ij(m,l,l) - Xi(n)*Gr_ij(m,n,n)
  BTij(m,2) = BTij(m,2)+Gr_ij(m,l,n)*(Xi(n)-Xi(l))
  BTij(m,3) = BTij(m,3)*Xi(1)*Xi(2)
!  BTij(m,4) = BTij(m,3)/(Xi(1)*Xi(2))
!  BTij(m,5) = BTij(m,2)/(Xi(n)/ )

enddo

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," GRBT allocation of ",a15)

END SUBROUTINE
