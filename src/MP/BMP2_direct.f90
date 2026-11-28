subroutine BMP2_direct(nOrb2,eQP_sw,Omega40d,Omega04d,EcMP2_all,dEcMP2,xEcMP2)

! Direct (ring) and exchange parts of the second-order Bogoliubov MP2 energy
!
! Omega40d(k1,k2,k3,k4) = sum_l <l1 l2|l3 l4> Ua(l1,k1) Ua(l2,k2) Va(l4,k3) Va(l3,k4)   (first term of ERI_MO2QP_H40, fact_asym=0)
! Omega04d(k1,k2,k3,k4) = sum_l <l1 l2|l3 l4> U(l3,k1)  U(l4,k2)  V(l2,k3)  V(l1,k4)    (first term of ERI_MO2QP_H04, fact_asym=0)
!
! Both are NOT antisymmetrized. The antisymmetrized Omega40 = (1/2) sum_P sgn(P) Omega40d(P k), and then
!
!   EcMP2 = -(1/4) sum_P sgn(P) sum_k Omega40d(k1,k2,k3,k4) Omega04d(P(k1,k2,k3,k4)) / E_k
!
! The 24 permutations P are the 24 ways of connecting the 4 quasi-particle lines between the two interaction vertices.
! The 8 permutations that preserve the density pairs {1,4},{2,3} (the two Coulomb lines of each vertex) give the
! direct (ring) part, i.e. two bubbles joined by two Coulomb lines; the remaining 16 give the exchange part.
!
! See BMP2/bmp2.tex for the derivation.

  implicit none

! Input variables

  integer,intent(in)            :: nOrb2
  double precision,intent(in)   :: eQP_sw(nOrb2)
  double precision,intent(in)   :: Omega40d(nOrb2,nOrb2,nOrb2,nOrb2)
  double precision,intent(in)   :: Omega04d(nOrb2,nOrb2,nOrb2,nOrb2)

! Local variables

  integer                       :: k(4),kp(4)
  integer                       :: ip,jp
  integer                       :: ia,ib,ic,id
  integer                       :: iperm,nperm
  integer                       :: perm(4,24),sgn(24)
  integer                       :: p(4)
  logical                       :: direct(24)
  double precision              :: Ek,Dk,acc_d,acc_x
  integer                       :: k1,k2,k3,k4

! Output variables

  double precision,intent(out)  :: EcMP2_all   ! sum over the 24 permutations (must reproduce EcMP2)
  double precision,intent(out)  :: dEcMP2      ! direct (ring) part
  double precision,intent(out)  :: xEcMP2      ! rest (exchange part)

! Build the 24 permutations, their signs and whether they preserve the pairs {1,4},{2,3}

  nperm=0
  do ia=1,4
   do ib=1,4
    if(ib==ia) cycle
    do ic=1,4
     if(ic==ia .or. ic==ib) cycle
     do id=1,4
      if(id==ia .or. id==ib .or. id==ic) cycle
      nperm=nperm+1
      p=(/ia,ib,ic,id/)
      perm(:,nperm)=p(:)
      sgn(nperm)=1
      do ip=1,3
       do jp=ip+1,4
        if(p(ip)>p(jp)) sgn(nperm)=-sgn(nperm)
       enddo
      enddo
      ! The pair {1,4} must be sent to {1,4} or to {2,3}
      direct(nperm) = ( (p(1)+p(4)==5) .and. (p(2)+p(3)==5) )
     enddo
    enddo
   enddo
  enddo

! Sum over k for each permutation

  dEcMP2=0d0
  xEcMP2=0d0
  do iperm=1,nperm
   acc_d=0d0
   do k4=1,nOrb2
    do k3=1,nOrb2
     do k2=1,nOrb2
      do k1=1,nOrb2
       k=(/k1,k2,k3,k4/)
       kp=k(perm(:,iperm))
       Ek=-(eQP_sw(k1)+eQP_sw(k2)+eQP_sw(k3)+eQP_sw(k4))     ! Using negative energies as positive with a minus
       Dk=Omega40d(k1,k2,k3,k4)*Omega04d(kp(1),kp(2),kp(3),kp(4))
       acc_d=acc_d+Dk/Ek
      enddo
     enddo
    enddo
   enddo
   acc_x=-0.25d0*dble(sgn(iperm))*acc_d
   if(direct(iperm)) then
    dEcMP2=dEcMP2+acc_x
   else
    xEcMP2=xEcMP2+acc_x
   endif
  enddo
  EcMP2_all=dEcMP2+xEcMP2

end subroutine
