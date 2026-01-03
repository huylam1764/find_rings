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


SUBROUTINE COMP_Q_VAL_FULL

!
! Determines the q-vectors for which the q-dependent
! correlation functions are computed - general cell
!

  USE PARAMETERS

  IMPLICIT NONE

  LOGICAL :: KPTS, KEEPKPTS

  INTEGER :: hkl, q_index, seed
  INTEGER :: klow, llow

  DOUBLE PRECISION :: QMIN2, QMAX2, LIMQ, LIMQ2
  DOUBLE PRECISION :: kpx, kpy, kpz, keep
  DOUBLE PRECISION :: PROBA

  hkl=0
  do i=1, 3
    NKPTS(i)=AnINT(QMAX/modr(i))+1
  enddo
! To simply the case of the calculation in the case of a simple
! cubic box => a glass [modv(1)=modv(2)=modv(3)]
  LIMQ=8.0                           ! Modulus limit to keep all qvectors in A-1
  if (GLASS) then
    QMAX2=(QMAX/QMIN)**2
    QMIN2=1.0d0
    LIMQ2=(LIMQ/QMIN)**2
  else
    QMAX2=QMAX**2                      ! mod(q_max)**2
    LIMQ2=LIMQ**2
    QMIN2=QMIN**2                      ! min module of the reciprocal lattice vectors - lattice.f90
  endif
  q_index=0
  qvmax=0.0d0
  qvmin=50.0d0
  PROBA=1.0                         ! Probability to keep qvector with qmod > LIMQ

do i=1, 2

! The firt iteration to evaluate the number of k-points
! to be saved for the analysis, and the second to store them.

  if (i .eq. 2) then

    NUMBER_OF_QMOD=q_index
    allocate(qvectx(NUMBER_OF_QMOD), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, NAME_SUB(NSUB), "qvectx"
      STOP
    endif
    allocate(qvecty(NUMBER_OF_QMOD), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, NAME_SUB(NSUB), "qvecty"
      STOP
    endif
    allocate(qvectz(NUMBER_OF_QMOD), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, NAME_SUB(NSUB), "qvectz"
      STOP
    endif
    allocate(modq(NUMBER_OF_QMOD), STAT=ERR)
    if (ERR .ne. 0) then
       write (6, 001) t_p, NAME_SUB(NSUB), "modq"
      STOP
    endif
    q_index=0

  endif

  do h=0, NKPTS(1)

    if (h .eq. 0) then
      klow=0
    else
      klow=-NKPTS(2)
    endif

    do k=klow, NKPTS(2)

      if(k.eq.0 .and. h.eq.0) then
        llow=0
      else
        llow=-NKPTS(3)
      endif

      do l=llow, NKPTS(3)

        if (GLASS) then
          kpx= h
          kpy= k
          kpz= l
        else
          kpx= 2.0d0*PI*(h*lrecp(1,1) + k*lrecp(2,1) + l*lrecp(3,1))
          kpy= 2.0d0*PI*(h*lrecp(1,2) + k*lrecp(2,2) + l*lrecp(3,2))
          kpz= 2.0d0*PI*(h*lrecp(1,3) + k*lrecp(2,3) + l*lrecp(3,3))
        endif
        qvmod= kpx**2 + kpy**2 + kpz**2

!       we want the maximum number of k-points in the FSDP part of the spectra
!       therefore we choose to keep all qvectors with qmod in:
!                   QMIN < qmod < LIMQ
!       where 'QMIN' is minimum q modulus accessible considering the analyzed
!       lattice ie. the minimum modulus of the reciprocal cell vectors,
!       LIMQ is the limit to be fixed for the FSDP part of the spectra
!       Thereafter: QMIN=QMIN**2 and LIMQ2=LIMQ**2.
!       The qvectors with a qmod > LIMQ are accepted with a probability of PROBA

        if (qvmod.le.QMAX2 .and. qvmod.ge.QMIN2) then
          KPTS=.true.
        else
          KPTS=.false.
        endif
        if (i .eq. 1 .and. KPTS) then
          q_index=q_index+2
        elseif (i .eq. 2 .and. KPTS) then
          if (qvmod .le. LIMQ2) then
            KEEPKPTS=.true.
          else
            seed=173932
            call RAN3(seed+h**3+k**2+l**5, keep)
            if (keep .le. PROBA) then
              KEEPKPTS=.true.
            else
              KEEPKPTS=.false.
            endif
          endif
          if (KEEPKPTS) then
            q_index=q_index+1
            qvectx(q_index)=kpx
            qvecty(q_index)=kpy
            qvectz(q_index)=kpz
            modq(q_index)=sqrt(qvmod)
            qvmax=max(qvmax,modq(q_index))
            qvmin=min(qvmin,modq(q_index))
            if (k.ne.0 .or. h.ne.0 .or. l.ne.0) then
              q_index=q_index+1
              qvectx(q_index)=-kpx
              qvecty(q_index)=-kpy
              qvectz(q_index)=-kpz
              modq(q_index)=sqrt(qvmod)
            endif
          endif
        endif

      enddo ! l

    enddo ! k

  enddo ! h

enddo

NUMBER_OF_QVECT=q_index

! NUMBER_OF_Q_POINTS is given in input
! the value of each Q_POINT is find in the
! interval |qvmax - qvmin| and then we compute
! the degeneracy of each Q_POINT in q modulus.

allocate(degeneracy(NUMBER_OF_Q_POINTS+1), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB), "degeneracy"
  STOP
endif
degeneracy(:)=0

! We do not sort the Q vectors by modulus,
! to save CPU time we discretize the distribution
! of the modulus, this approximation is perfect
! if the variable NUMBER_OF_Q_POINTS given by the user
! in the input file is big enough (>= 1000).

DELTA_Q=(qvmax-qvmin)/NUMBER_OF_Q_POINTS
do i=1, NUMBER_OF_QVECT
  hkl=AnINT((modq(i)-qvmin)/DELTA_Q)+1
  degeneracy(hkl)=degeneracy(hkl)+1
enddo

if (allocated(Q_POINT)) deallocate(Q_POINT)
allocate(Q_POINT(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
   write (6, 001) t_p, NAME_SUB(NSUB), "Q_POINT"
  STOP
endif

do i=1, NUMBER_OF_Q_POINTS
! The next line to avoid NAN error when computing the normalisation factor of the S(q)
  if (degeneracy(i) .eq. 0) degeneracy(i)=1
  Q_POINT(i)=(i-1)*DELTA_Q+qvmin
enddo

if (GLASS) then
  do i=1, NUMBER_OF_QVECT
    qvectx(i)=qvectx(i)*QMIN
    qvecty(i)=qvecty(i)*QMIN
    qvectz(i)=qvectz(i)*QMIN
  enddo
  do i=1, NUMBER_OF_Q_POINTS
    Q_POINT(i)=Q_POINT(i)*QMIN
  enddo
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," COMP_Q_VAL_FULL from ",a15," allocation of ",a15)

END SUBROUTINE
