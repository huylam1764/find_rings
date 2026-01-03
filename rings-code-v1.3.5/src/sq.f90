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

SUBROUTINE S_OF_Q

! Total Radial Pair Distribution function
! Total structure factor
! Partials structure factors

! Total Radial Pair Distribution function:

!
!             -2                             V
!    g(r)= rho    < Sum Sum d(ri)d(rj-r) > = -- < Sum Sum d(r-rij) >
!                    i  j!i                  N²    i  j!i
!

! Total structure factor:

!
!                         00        sin (q*r)    
!    S(q)= 1 + 4*PI*rho* /   dr r² ------------ (g(r) - 1)
!                       0              (q*r) 
!

!                     	 Rmax        sin (q*r)    
!    S(q)= 1 + 4*PI*rho* /   dr r² ------------ (g(r) - go)
!                       0              (q*r) 
!

!                                          -1
!             Sum ri²*g(ri) + 4*PI*d(r)*rho
!              i   
! with:   go = -------------------------------
!
!                        Sum ri²
!                         i

! or:

!             1          Rmax                 sin (q*r)    sin (PI*r/Rmax)
!    S(q)= 1 + 4*PI*rho* /   dr r² (g(r) -1) ----------- * ---------------
!                       0                       (q*r)         PI*r/Rmax
!

! Partials structure factors:

!
!                                                       Rmax            - 1
!    S  (q)=     delta(a,b) + sqrt(x * x ) *4*PI*rho* /   dr r² (g  (r) - go  )
!     ab                            a   b            0            ab        ab
!
!

!                                              -1
!                Sum ri²*g  (ri) + 4*PI*d(r)*rho
!                 i       ab
! with:   go   = -------------------------------
!           ab
!                          Sum ri²
!                           i

! or:

!                                                    Rmax                      sin (q*r)    sin (PI*r/Rmax)
!    S  (q)=  delta(a,b) + sqrt(x * x ) *4*PI*rho*  /   dr r² (g  (r) - go  ) ----------- * ---------------
!     ab                         a   b             0             ab       ab     (q*r)         PI*r/Rmax
!

! with x = Nbre(a)/Nbre(tot)
!       a


USE PARAMETERS

IMPLICIT NONE

  NSUB = NSUB+1
  NAME_SUB(NSUB) = "S(q) from FFT[g(r)]"
  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER

allocate(Q_POINT(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Q_POINT"
  STOP
endif
allocate(S(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "S"
  STOP
endif
allocate(XS(NUMBER_OF_Q_POINTS), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "XS"
  STOP
endif
if (NS.gt.1 .and. EVOLOUT) then
  allocate(Stx(NS,NUMBER_OF_Q_POINTS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Stx"
    STOP
  endif
  allocate(Stn(NS,NUMBER_OF_Q_POINTS), STAT=ERR)
  if (ERR .ne. 0) then
    write (6, 001) t_p, "Stn"
    STOP
  endif
endif
!allocate(SUM_OF_S(NUMBER_OF_Q_POINTS), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "SUM_OF_S"
!  STOP
!endif
!allocate(SUM_OF_Ss(NUMBER_OF_Q_POINTS), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "SUM_OF_Ss"
!  STOP
!endif
allocate(Sij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
if (ERR .ne. 0) then
  write (6, 001) t_p, "Sij"
  STOP
endif
!allocate(Spij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "Spij"
!  STOP
!endif
!allocate(Ss_ij(NUMBER_OF_Q_POINTS,NSP,NSP), STAT=ERR)
!if (ERR .ne. 0) then
!  write (6, 001) t_p, "Ss_ij"
!  STOP
!endif

  S(:)=0.0d0
  XS(:)=0.0d0
!  SUM_OF_S(:)=0.0d0
!  SUM_OF_Ss(:)=0.0d0

  if (NS.gt.1  .and. EVOLOUT) then
    Stx(:,:)=0.0d0
    Stn(:,:)=0.0d0
  endif

  Sij(:,:,:)=0.0d0

! 'QMIN' is minimum q modulus accessible considering the analysed
! lattice ie. the minimum modulus of the reciprocal cell vectors,
  DELTA_Q=((QMAX-QMIN)/dble(NUMBER_OF_Q_POINTS))
  do i=1, NUMBER_OF_Q_POINTS
    Q_POINT(i)= dble(i-1)*DELTA_Q+QMIN
    do j=1, NUMBER_OF_DELTA_R
      Phi = Q_POINT(i)*j*DELTA
      Fact_Rmax = PI*j*DELTA/DMAX
      Sinus_Fact_Rmax = sin(Fact_Rmax)/Fact_Rmax
      Sinus_phi = sin(Phi)/Phi
      S(i) = S(i) + SHELL_VOL(j)*(GrTOT(j) - 1)*Sinus_phi!*Sinus_Fact_Rmax
      XS(i) = XS(i) + SHELL_VOL(j)*(XGrTOT(j) - 1)*Sinus_phi
      if (NS.gt.1 .and. EVOLOUT) then
        do k=1, NS
          Stn(k,i) = Stn(k,i) + SHELL_VOL(j)*(GrTOTtn(k,j) - 1)*Sinus_phi!*Sinus_Fact_Rmax
          Stx(k,i) = Stx(k,i) + SHELL_VOL(j)*(GrTOTtx(k,j) - 1)*Sinus_phi!*Sinus_Fact_Rmax
        enddo
      endif
      do k=1, NSP
        do l=1, NSP
           Sij(i,k,l) = Sij(i,k,l) + SHELL_VOL(j)*(Gr_ij(j,k,l) - 1)*Sinus_phi!*Sinus_Fact_Rmax
        enddo
      enddo
    enddo
    if (NS.gt.1 .and. EVOLOUT) then
      do k=1, NS
        Stn(k,i) = 1.0d0 + Stn(k,i)*TOTAL_DENSITY
        Stx(k,i) = 1.0d0 + Stx(k,i)*TOTAL_DENSITY
      enddo
    endif
    S(i) = 1.0d0 + S(i)*TOTAL_DENSITY
    XS(i) = 1.0d0 + XS(i)*TOTAL_DENSITY
    do k=1, NSP
      do l=1, NSP
        if (l .eq. k) then
!          Ss_ij(i,k,l) = Xi(k)*Xi(l) + Xi(k)*Xi(l)*Sij(i,k,l)*TOTAL_DENSITY
          Sij(i,k,l) = 1.0d0 + Xi(l)*Sij(i,k,l)*TOTAL_DENSITY
!          Spij(i,k,l) = NSCATT(k)*NSCATT(l)*Xi(k)*(Sij(i,k,l)-1.0d0+Xi(k))/SUML2
        else
!          Ss_ij(i,k,l) = Xi(k)*Xi(l)*Sij(i,k,l)*TOTAL_DENSITY
          Sij(i,k,l) = sqrt(Xi(k)*Xi(l))*Sij(i,k,l)*TOTAL_DENSITY
!          Spij(i,k,l) = NSCATTL(k)*NSCATTL(l)*sqrt(Xi(k)*Xi(l))*(Sij(i,k,l)+sqrt(Xi(k)*Xi(l)))/SUML2
        endif
      enddo
    enddo
  enddo

  deallocate(SHELL_VOL)
  deallocate(Gr_ij)
  deallocate(GrTOT)
  deallocate(XGrTOT)
  if (NS.gt.1 .and. EVOLOUT) then
    deallocate(GrTOTtn)
    deallocate(GrTOTtx)
  endif
  call FZBT(1)

!  do i=1, NUMBER_OF_Q_POINTS
!    do k=1, NSP
!      do l=1, NSP

!        SUM_OF_Ss(i) = SUM_OF_Ss(i) + NSCATTL(k)*NSCATTL(l)*Xi(k)*Xi(l)*(FZSij(i,k,l)-1.0d0)
!        SUM_OF_S(i) = SUM_OF_S(i) + Spij(i,k,l)

!      enddo
!    enddo

!    if (NSP .eq. 2) then
!      if (NBSPBS(1) .le. NBSPBS(2)) then
!        m=1
!        n=2
!      else
!        m=2
!        n=1
!      endif
!      SUM_OF_Ss(i)=SUML**2*BTij(i,1)
!      SUM_OF_Ss(i)=SUM_OF_Ss(i)+2.0*SUML*(NSCATTL(m)-NSCATTL(n))*BTij(i,2)
!      SUM_OF_Ss(i)=SUM_OF_Ss(i)+(NSCATTL(m)-NSCATTL(n))**2*BTij(i,3)
!      SUM_OF_Ss(i)=(SUM_OF_Ss(i)-SUMO)/SUML**2+1.0
!    endif
!  enddo

  NQP=NUMBER_OF_Q_POINTS

  call WRITE_SQ(1)

  call SYSTEM_CLOCK(COUNTER, RATE_COUNT, MAX_COUNT)
  TIME_PANEL(NSUB) = COUNTER - TIME_PANEL(NSUB)

001 FORMAT (/," Allocation Problem -> No space left ?! :: node ",i3," S_OF_Q allocation of ",a15)

END SUBROUTINE S_OF_Q
