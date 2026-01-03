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

SUBROUTINE G_OF_R

! Radial Pair Distribution function

!
!             -2                             V
!    g(r)= rho    < Sum Sum d(ri)d(rj-r) > = -- < Sum Sum d(r-rij) >
!                    i  j!i                  N²    i  j!i
!
!
!
!
!                1                    rho(b)                 rho(b)
!    g  (r)= ------------  Sum Sum  ----------  = Sum Sum ------------------
!     ab     4*PI*Delat(r)  a  b!a  d(ab)²*N(a)    a  b!a  Vshell(d(ab))*N(a)
!

!
! Evaluation of G(r) for each couple of chemical species
! Calcul de G(r) pour chaque couple d'espèces chimiques
!

USE PARAMETERS

DOUBLE PRECISION :: Hcap1, Hcap2, Vcap

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "g(r) evaluation"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(SHELL_VOL(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "SHELL_VOL"
  STOP
endif
allocate(Gij(NUMBER_OF_DELTA_R+1,NSP,NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Gij"
  STOP
endif
allocate(Dn(NUMBER_OF_DELTA_R+1,NSP,NSP,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Dn"
  STOP
endif
allocate(TOT_Gr(NUMBER_OF_DELTA_R+1,NS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "TOT_Gr"
  STOP
endif

  Gij(:,:,:,:)=0.0d0
  Dn(:,:,:,:)=0.0d0
  TOT_Gr(:,:)=0.0d0

  do i=1, NUMBER_OF_DELTA_R
    SHELL_VOL(i) = 0.0d0
    SHELL_VOL(i) = 4.0d0*PI*(((i-1)*DELTA+DELTA)**3 - ((i-1)*DELTA)**3)/3
! To take into account the atoms between a/2 and a srqt(3)/2
! We need the small volume they can be found in.
    if (GLASS .and. i*DELTA.gt.BOX/2.0) then
      Hcap1=i*DELTA-BOX/2.0
      if ((i-1)*DELTA .le. BOX/2.0) then
        Hcap2=0.0d0
      else
        Hcap2=(i-1)*DELTA-BOX/2.0
      endif
      Vcap=Hcap1**2*(3*i*DELTA - Hcap1) - Hcap2**2*(3*(i-1)*DELTA - Hcap2)
      Vcap=Vcap*PI*2
      SHELL_VOL(i)=SHELL_VOL(i)-Vcap
    endif
  enddo

  do k=1, NS
    do i=1, NA-1
      do j=i+1, NA

        call CALCRIJ(i,j,k,k)
        if (Dij <= DMAX) then

          if (LOT(i) == LOT(j)) then
            NUMBER_OF_I = NBSPBS(LOT(i)) -1
          else
            NUMBER_OF_I = NBSPBS(LOT(i))
          endif

          GR_INDEX=int(Dij/DELTA)+1
          NORM_FACT = 1.0d0/(SHELL_VOL(GR_INDEX)*dble(NUMBER_OF_I))
          Gij(GR_INDEX,LOT(i),LOT(j),k) = Gij(GR_INDEX,LOT(i),LOT(j),k) + NORM_FACT/VOL_DENSITY(LOT(j))
          Dn(GR_INDEX,LOT(i),LOT(j),k) = Dn(GR_INDEX,LOT(i),LOT(j),k) + 1.0d0
          NORM_TOT = 1.0d0/(SHELL_VOL(GR_INDEX)*dble(NA-1))
          TOT_Gr(GR_INDEX,k) = TOT_Gr(GR_INDEX,k) + NORM_TOT/TOTAL_DENSITY

        endif

      enddo
    enddo
  enddo

#ifdef MPI

call MPIRGR

if(t_p .ne. 0) goto 002

#endif

  allocate(Gr_ij(NUMBER_OF_DELTA_R+1,NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Gr_ij"
    STOP
  endif
  allocate(Ggr_ij(NUMBER_OF_DELTA_R+1,NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Ggr_ij"
    STOP
  endif
  allocate(Dn_ij(NUMBER_OF_DELTA_R+1,NSP,NSP), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Dn_ij"
    STOP
  endif
  allocate(Gr_TOT(NUMBER_OF_DELTA_R+1), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Gr_TOT"
    STOP
  endif
  allocate(Ggr_TOT(NUMBER_OF_DELTA_R+1), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Ggr_TOT"
    STOP
  endif

  Gr_ij(:,:,:)=0.0d0
  Dn_ij(:,:,:)=0.0d0
  Gr_TOT(:)=0.0d0
  Ggr_TOT(:)=0.0d0

  do i=1, NUMBER_OF_DELTA_R
    do l=1, NS
      do j=1, NSP
        Dn(i,j,j,l) = 2.0d0*Dn(i,j,j,l)/dble(NBSPBS(j)-1)
      enddo

      do j=1, NSP-1
        do k=j+1, NSP
          Dn(i,j,k,l) = Dn(i,j,k,l)+Dn(i,k,j,l)
          Dn(i,k,j,l) = Dn(i,j,k,l)
          Dn(i,j,k,l) = Dn(i,j,k,l)/dble(NBSPBS(j))
          Dn(i,k,j,l) = Dn(i,k,j,l)/dble(NBSPBS(k))
        enddo
      enddo
    enddo
  enddo

  do i=2, NUMBER_OF_DELTA_R
    do l=1, NS
      do j=1, NSP
        do k=1, NSP
          Dn(i,j,k,l) = Dn(i-1,j,k,l) + Dn(i,j,k,l)
        enddo
      enddo
    enddo
  enddo

  !do k=1, NUMBER_OF_DELTA_R
  !  do l=1, NS
  !    Gr_TOT(k) = Gr_TOT(k) + 2.0d0*TOT_Gr(k,l)
  !  enddo
  !  Gr_TOT(k) = Gr_TOT(k)/dble(NS)
  !  Ggr_TOT(k) = Gr_TOT(k)*4*PI*(NA/VOLUME)*(k-0.5)*DELTA
  !enddo

  do i=1, NSP
    do j=1, NSP
      do k=1, NUMBER_OF_DELTA_R
        do l=1, NS
          Dn_ij(k,i,j) = Dn_ij(k,i,j) + Dn(k,i,j,l)
          Gr_ij(k,i,j) = Gr_ij(k,i,j) + Gij(k,i,j,l)
        enddo
        Gr_ij(k,i,j) = Gr_ij(k,i,j)/dble(NS)
        Dn_ij(k,i,j) = Dn_ij(k,i,j)/dble(NS)
      enddo
    enddo
  enddo

  do k=1, NUMBER_OF_DELTA_R
    do l=1, NSP

      Gr_ij(k,l,l) = 2.0d0*Gr_ij(k,l,l)
      if (NS.gt.1 .and. EVOLOUT) then
        do j=1, NS
          Gij(k,l,l,j)= 2.0d0*Gij(k,l,l,j)
        enddo
      endif

    enddo

    do j=1, NSP-1
      do i=j+1, NSP

        Gr_ij(k,i,j) = Gr_ij(k,i,j) + Gr_ij(k,j,i)
        Gr_ij(k,j,i) = Gr_ij(k,i,j)

        if (NS.gt.1 .and. EVOLOUT) then
          do l=1, NS
            Gij(k,i,j,l) = Gij(k,i,j,l) + Gij(k,j,i,l)
            Gij(k,j,i,l) = Gij(k,i,j,l)
          enddo
        endif

      enddo
    enddo

  enddo

  do i=1, NSP
    do j=1, NSP
      do k=1, NUMBER_OF_DELTA_R
         Ggr_ij(k,i,j) = (Gr_ij(k,i,j)-1.0)*4.0*PI*(NA/VOLUME)*(k-0.5)*DELTA
      enddo
    enddo
  enddo

  if (NSP .eq. 2) call GRBT

call GRSCATT(1)

call FITCUTOFFS

#ifdef MPI

call MPI_BCAST(Gr_CUT,NSP*NSP,MPI_REAL8,0,mpi_comm_world,info_p)
call MPI_BCAST(Gr_cutoff,1,MPI_REAL8,0,mpi_comm_world,info_p)

#endif

call WRITE_GR(1)

#ifdef MPI

002 continue

call MPI_BARRIER(mpi_comm_world, info_p)

#endif

if (t_p .eq. 0) then
  deallocate (Ggr_ij)
  deallocate (Gij)
  if (.not.CALC_SQ) then
    deallocate (Gr_ij)
    deallocate (GrTOT)
    deallocate (XGrTOT)
    deallocate (SHELL_VOL)
  endif
else
  deallocate (SHELL_VOL)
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

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," G_OF_R allocation of ",a15)

CONTAINS

SUBROUTINE FITCUTOFFS

do l=1, NSP
  do j=1, NSP
    if (Gr_CUT(l,j) .eq. 0.0) then
      k = 1
      m = 0
      do while (m .eq. 0)
        n=INT(k+1+ANint(5.0*dble(NUMBER_OF_DELTA_R)/dble(100*NS)))
        if (k.eq.NUMBER_OF_DELTA_R .or. n.gt.NUMBER_OF_DELTA_R) exit
        if (Gr_ij(k,l,j) .le. Gr_ij(k+1,l,j)) then
          k=k+1
        else if (Gr_ij(k,l,j) .le. Gr_ij(n,l,j)) then
          k=k+1
        else if (Gr_ij(k,l,j) .le. 0.05) then
          k=k+1
        else
          m=1
        endif
      enddo
      m = 0
      do while (m .eq. 0)
        n=INT(k+1+ANint(5.0*dble(NUMBER_OF_DELTA_R)/dble(100*NS)))
        if (k.eq.NUMBER_OF_DELTA_R .or. n.gt.NUMBER_OF_DELTA_R) exit
        if (Gr_ij(k,l,j) .ge. Gr_ij(k+1,l,j)) then
          k=k+1
        else if (Gr_ij(k,l,j) .ge. Gr_ij(n,l,j)) then
          k=k+1
        else
          m=1
        endif
      enddo
      Gr_CUT(l,j)=(k-0.5)*DELTA
      write (6, '("Automatic cutoff from Gij(",A2,",",A2,")=",f15.10)') TL(l), TL(j), Gr_CUT(l,j)
      write (6, '("Keep value [y/n]: ")', advance='no')
      read (5, *) CHOOSE
      if (CHOOSE .eq. 'n' .or. CHOOSE .eq. 'no') then
        write (6, '("Give new value for cutoff from Gij(",A2,",",A2,"): ")', advance='no') TL(l), TL(j)
        read (5, *) Gr_CUT(l,j)
      endif
    endif
  enddo
enddo

if (Gr_cutoff .eq. 0.0) then
  k=1
  m=0
  do while (m .eq. 0)
    n=INT(k+1+ANint(5.0*dble(NUMBER_OF_DELTA_R)/dble(100*NS)))
    if (k.eq.NUMBER_OF_DELTA_R .or. n.gt.NUMBER_OF_DELTA_R) exit
    if (GrTOT(k) .le. GrTOT(k+1)) then
      k=k+1
    else if (GrTOT(k) .le. GrTOT(n)) then
      k=k+1
    else if (GrTOT(k) .le. 0.05) then
      k=k+1
    else
      m=1
    endif
  enddo
  m = 0
  do while (m .eq. 0)
    n=INT(k+1+ANint(5.0*dble(NUMBER_OF_DELTA_R)/dble(100*NS)))
    if (k.eq.NUMBER_OF_DELTA_R .or. n.gt.NUMBER_OF_DELTA_R) exit
    if (GrTOT(k) .ge. GrTOT(k+1)) then
      k=k+1
    else if (GrTOT(k) .ge. GrTOT(n)) then
      k=k+1
    else
      m=1
    endif
  enddo
  Gr_cutoff=(k-0.5)*DELTA
  write (6,*)
  write (6, '("Automatic cutoff from total G(r)= ",f15.10)') Gr_cutoff
  write (6, '("Keep value [y/n]: ")', advance='no')
  read (5, *) CHOOSE
  if (CHOOSE .eq. 'n' .or. CHOOSE .eq. 'no') then
    write (6, '("Give new value for cutoff from total G(r): ")', advance='no')
    read (5, *) Gr_cutoff
  endif
endif

END SUBROUTINE

END SUBROUTINE G_OF_R

SUBROUTINE GRSCATT(IGR)

USE PARAMETERS

IMPLICIT NONE

INTEGER, INTENT(IN) :: IGR

allocate(Trn(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Trn"
  STOP
endif
allocate(Drn(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Drn"
  STOP
endif
allocate(Trx(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Trx"
  STOP
endif
allocate(Drx(NUMBER_OF_DELTA_R), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Drx"
  STOP
endif
if (IGR .eq. 1) then
  allocate(GrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "GrTOT"
    STOP
  endif
  allocate(GgrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "GgrTOT"
    STOP
  endif
  allocate(XGrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "XGrTOT"
    STOP
  endif
  allocate(XGgrTOT(NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "XGgrTOT"
    STOP
  endif
  GrTOT(:)=0.0d0
  GgrTOT(:)=0.0d0
  XGrTOT(:)=0.0d0
  XGgrTOT(:)=0.0d0
endif

SUML=0.0d0
XSUML=0.0d0
!  SUMO=0.0d0
do k=1, NSP
!    SUMO=SUMO+NSCATTL(k)*Xi(k)*NSCATTL(k)
  SUML=SUML+NSCATTL(k)*Xi(k)
  XSUML=XSUML+XSCATTL(k)*Xi(k)
enddo

SUML=SUML*SUML
XSUML=XSUML*XSUML

! Weighting factors used in RMC calculations
!write (6, *)
!z=0.0d0
!y=0.0d0
!do k=1, NSP
!do l=1, NSP
!  z=z+NSCATTL(k)*Xi(k)*NSCATTL(l)*Xi(l)/SUML
!  y=y+XSCATTL(k)*Xi(k)*XSCATTL(l)*Xi(l)/XSUML
!  write (6, '("Neutrons: ",A2,"-",A2,f15.10)') TL(k), TL(l), NSCATTL(k)*Xi(k)*NSCATTL(l)*Xi(l)/SUML
!  write (6, '("X-rays: ",A2,"-",A2,f15.10)') TL(k), TL(l), XSCATTL(k)*Xi(k)*XSCATTL(l)*Xi(l)/XSUML
!enddo
!enddo
!write (6, *)
!write (6, '("Total weight neutron: ",f15.10)') z
!write (6, '("Total weight X-rays: ",f15.10)') y
!write (6, *)

! Attention bi(NSCATTL(i) dans le code) en fm et bi² en barn = fm*fm*1e-2 = 1e-24cm²

if (IGR .eq. 1) then
  do i=1, NUMBER_OF_DELTA_R
    do j=1, NSP
      do k=1, NSP
        GrTOT(i) = GrTOT(i) + Xi(j)*Xi(k)*NSCATTL(j)*NSCATTL(k)*Gr_ij(i,j,k)
        GgrTOT(i) = GgrTOT(i) + Xi(j)*Xi(k)*NSCATTL(j)*NSCATTL(k)*Ggr_ij(i,j,k)
        XGrTOT(i) = XGrTOT(i) + Xi(j)*Xi(k)*XSCATTL(j)*XSCATTL(k)*Gr_ij(i,j,k)
        XGgrTOT(i) = XGgrTOT(i) + Xi(j)*Xi(k)*XSCATTL(j)*XSCATTL(k)*Ggr_ij(i,j,k)
      enddo
    enddo
    GrTOT(i) = GrTOT(i)/SUML
    Drn(i) = GgrTOT(i)
    Trn(i) =  Drn(i) + 4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA*SUML
    GgrTOT(i) = GgrTOT(i)/SUML

    XGrTOT(i) = XGrTOT(i)/XSUML
    Drx(i) = XGgrTOT(i)
    Trx(i) =  Drx(i) + 4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA*XSUML
    XGgrTOT(i) = XGgrTOT(i)/XSUML
  enddo
else
  do i=1, NUMBER_OF_DELTA_R
    Drn(i) = GgrTOT(i)*SUML
    Trn(i) =  Drn(i) + 4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA*SUML
    Drx(i) = XGgrTOT(i)*XSUML
    Trx(i) =  Drx(i) + 4.0*PI*(NA/VOLUME)*(i-0.5)*DELTA*XSUML
  enddo
endif

if (IGR.eq.1 .and. NS.gt.1 .and. EVOLOUT) then
  allocate(GrTOTtn(NS,NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "GrTOTtn"
    STOP
  endif
  allocate(GrTOTtx(NS,NUMBER_OF_DELTA_R), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "GrTOTtx"
    STOP
  endif
  do l=1, NS
  do i=1, NUMBER_OF_DELTA_R
    GrTOTtn(l,i)=0.0d0
    GrTOTtx(l,i)=0.0d0
  enddo
  enddo
  do i=1, NUMBER_OF_DELTA_R
    do j=1, NSP
      do k=1, NSP
        do l=1, NS
          GrTOTtn(l,i) = GrTOTtn(l,i) + Xi(j)*Xi(k)*NSCATTL(j)*NSCATTL(k)*Gij(i,j,k,l)
          GrTOTtx(l,i) = GrTOTtx(l,i) + Xi(j)*Xi(k)*XSCATTL(j)*XSCATTL(k)*Gij(i,j,k,l)
        enddo
      enddo
    enddo
    do l=1, NS
      GrTOTtn(l,i) = GrTOTtn(l,i)/SUML
      GrTOTtx(l,i) = GrTOTtx(l,i)/XSUML
    enddo
  enddo
endif

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," GRSCATT allocation of ",a15)

END SUBROUTINE
