subroutine R_STEOM_jojo(n,no,m,cap,nb,eps,om,v,eri,target,wantS,wantT,fullSize,trip,singShift,couplings)
! Finite Fock-space evaluation of the normal-ordered STEOM exponential.
! The occupied rows multiply boson annihilation and the virtual rows multiply creation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer,intent(in) :: n,no,m,cap,nb,fullSize
  logical,intent(in) :: wantS,wantT
  double precision,intent(in) :: eps(n),om(m),v(n,n,m),eri(n,n,n,n),target(n*m,n)
  double precision,intent(out) :: trip(m,m),singShift(merge(m,0,wantS),merge(m,0,wantS))
  double precision,intent(out) :: couplings(fullSize,fullSize,2,2)
  integer :: neighbor(m),ne,dim,ref,mu,k,info,i,a,ia,spin,d1,z
  integer,allocatable :: occ(:,:),up(:,:),last(:),piv(:)
  double precision,allocatable :: U(:,:),lu(:,:),ham(:,:),gcols(:,:),states(:,:)
  double precision :: energy0,sign1

  ne=4**n
  dim=ne*nb
  allocate(occ(m,nb),up(m,nb),last(nb))
  occ=0
  last=1
  up=0
  z=1
  do i=1,nb
    if(sum(occ(:,i))==cap) cycle
    do mu=last(i),m
      z=z+1
      occ(:,z)=occ(:,i)
      occ(mu,z)=occ(mu,z)+1
      last(z)=mu
    end do
  end do
  do i=1,nb
    if(sum(occ(:,i))==cap) cycle
    do mu=1,m
      neighbor=occ(:,i)
      neighbor(mu)=neighbor(mu)+1
      do k=1,nb
        if(all(occ(:,k)==neighbor)) then
          up(mu,i)=k
          exit
        end if
      end do
      if(up(mu,i)==0) error stop 'Incomplete STEOM-eB boson basis'
    end do
  end do
  ref=2**(2*no)-1
  allocate(U(dim,dim),lu(dim,dim),piv(dim))
  write(*,'(A)') '  jojo neutral parent includes the normal-ordered bare interaction W_N'
  write(*,'(A,I0,A,I0)') '  jojo Fock dimension = ',dim,', total boson cutoff = ',cap
  call normal_U(target)
  lu=U
  if(.not.factor(lu,piv)) error stop 'Singular jojo normal-ordered exponential'
  allocate(ham(dim,dim))
  call build_hamiltonian()
  allocate(states(dim,1+m*(merge(1,0,wantS)+merge(1,0,wantT))))
  states=0d0
  states(ref+1,1)=1d0
  do i=1,no
    do a=no+1,n
      ia=(i-1)*(n-no)+a-no
      do spin=0,1
        d1=ref
        sign1=1d0
        call field(d1,2*(i-1)+spin,.false.,sign1)
        call field(d1,2*(a-1)+spin,.true.,sign1)
        if(wantT) states(d1+1,1+ia)=sign1*(-1)**spin/sqrt(2d0)
        if(wantS) states(d1+1,1+ia+merge(m,0,wantT))=sign1/sqrt(2d0)
      end do
    end do
  end do
  ham=matmul(ham,U)
  call dgetrs('N',dim,dim,lu,dim,piv,ham,dim,info)
  if(info/=0 .or. .not.all(ieee_is_finite(ham))) error stop 'STEOM-eB Hamiltonian transformation failed'
  call print_charged_residual()
  gcols=matmul(ham,states)
  energy0=gcols(ref+1,1)
  gcols=gcols-energy0*states
  write(*,'(A,ES12.4)') '  jojo reference residual (Eh) = ',norm2(gcols(:,1))
  trip=0d0
  if(wantT) trip=matmul(transpose(states(:,2:1+m)),gcols(:,2:1+m))
  if(wantS) then
    k=2+merge(m,0,wantT)
    singShift=matmul(transpose(states(:,k:)),gcols(:,k:))-trip
  end if
  couplings=0d0
  if(fullSize>0) then
    if(wantS) call pair_blocks(1)
    if(wantT) call pair_blocks(2)
  end if
contains
  subroutine pair_blocks(manifold)
    integer,intent(in) :: manifold
    integer :: u,w,s1,s2,det,first
    double precision :: phase,firstPhase
    ! Contract both the reference column and the reference row of G with
    ! normalized spin-adapted double excitations Q_u^dag Q_w^dag |HF>.
    do w=1,m
      do u=1,w
        do s2=0,1
          first=ref
          firstPhase=0.5d0
          call excite(first,w,s2,firstPhase)
          do s1=0,1
            det=first
            phase=firstPhase
            if(manifold==2) phase=phase*(-1)**(s1+s2)
            call excite(det,u,s1,phase)
            couplings(u,w,1,manifold)=couplings(u,w,1,manifold)+phase*ham(det+1,ref+1)
            couplings(u,w,2,manifold)=couplings(u,w,2,manifold)+phase*ham(ref+1,det+1)
          end do
        end do
        couplings(w,u,:,manifold)=couplings(u,w,:,manifold)
      end do
    end do
  end subroutine

  subroutine excite(det,pair,s,phase)
    integer,intent(inout) :: det
    integer,intent(in) :: pair,s
    double precision,intent(inout) :: phase
    call field(det,2*((pair-1)/(n-no))+s,.false.,phase)
    call field(det,2*(no+mod(pair-1,n-no))+s,.true.,phase)
  end subroutine

  subroutine field(det,orb,create,sgn)
    integer,intent(inout) :: det
    integer,intent(in) :: orb
    logical,intent(in) :: create
    double precision,intent(inout) :: sgn
    if(sgn==0d0) return
    if(btest(det,orb).eqv.create) then
      sgn=0d0
      return
    end if
    if(mod(popcnt(iand(det,2**orb-1)),2)==1) sgn=-sgn
    det=ieor(det,2**orb)
  end subroutine

  subroutine print_charged_residual()
    ! Project [G,c_j^dagger] for the transformed H_eB + W_N.
    integer :: orb,j,b,det,row,col
    double precision :: phase,sgn,element,weight
    weight=0d0
    do b=1,m
      do orb=1,n
        det=ref
        phase=1d0
        call field(det,2*(orb-1),orb>no,phase)
        row=ref+1
        col=(up(b,1)-1)*ne+det+1
        if(orb>no) then
          row=col
          col=ref+1
        end if
        do j=1,n
          det=mod(col-1,ne)
          sgn=phase
          call field(det,2*(j-1),.true.,sgn)
          element=sgn*ham(row,col-mod(col-1,ne)+det)
          det=mod(row-1,ne)
          sgn=phase
          call field(det,2*(j-1),.false.,sgn)
          element=element-sgn*ham(row-mod(row-1,ne)+det,col)
          weight=weight+element**2
        end do
      end do
    end do
    write(*,'(A,ES12.4)') '  jojo projected charged QP residual with W_N (Eh) = ',sqrt(weight)
  end subroutine

  subroutine normal_U(coeff)
    double precision,intent(in) :: coeff(n*m,n)
    double precision,allocatable :: term(:,:),acc(:,:)
    double precision :: Acoef,Bcoef,h,sl,sr,factor,value
    integer :: degree,mode,row,col,s,l,r,dl,dr,bl,br,il,ir,jl,jr,j
    allocate(term(dim,dim),acc(dim,dim))
    U=0d0
    do j=1,dim
      U(j,j)=1d0
    end do
    term=U
    ! Insert quasiparticle creators on the left of each normal product and
    ! annihilators on the right. Bosons commute with the electronic strings.
    ! A degree-d term needs d boson operators split between the bra and ket.
    do degree=1,2*min(n,cap)
      acc=0d0
      do mode=1,m
        do col=1,n
          do row=1,n
            Acoef=0d0
            Bcoef=0d0
            h=coeff((row-1)*m+mode,col)
            if(row>no) Acoef=h
            if(row<=no) Bcoef=h
            if(Acoef==0d0 .and. Bcoef==0d0) cycle
            do s=0,1
              do r=0,ne-1
                dr=r
                sr=1d0
                if(row<=no) call field(dr,2*(row-1)+s,.false.,sr)
                if(col>no) call field(dr,2*(col-1)+s,.true.,sr)
                if(sr==0d0) cycle
                do l=0,ne-1
                  dl=l
                  sl=1d0
                  if(col<=no) call field(dl,2*(col-1)+s,.false.,sl)
                  if(row>no) call field(dl,2*(row-1)+s,.true.,sl)
                  if(sl==0d0) cycle
                  factor=sl*sr/degree
                  if(max(row,col)<=no) factor=-factor
                  do br=1,nb
                    ir=(br-1)*ne+r+1
                    jr=(br-1)*ne+dr+1
                    do bl=1,nb
                      il=(bl-1)*ne+l+1
                      value=factor*term(il,ir)
                      if(value==0d0) cycle
                      jl=(bl-1)*ne+dl+1
                      if(up(mode,bl)>0) then
                        j=(up(mode,bl)-1)*ne+dl+1
                        acc(j,jr)=acc(j,jr)+Acoef*sqrt(dble(occ(mode,bl)+1))*value
                      end if
                      if(up(mode,br)>0) then
                        j=(up(mode,br)-1)*ne+dr+1
                        acc(jl,j)=acc(jl,j)+Bcoef*sqrt(dble(occ(mode,br)+1))*value
                      end if
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      U=U+acc
      term=acc
    end do
  end subroutine

  logical function factor(matrix,ipiv)
    double precision,intent(inout) :: matrix(:,:)
    integer,intent(out) :: ipiv(:)
    integer :: order,status,iwork(size(ipiv))
    double precision :: anorm,rcond,work(4*size(ipiv))
    order=size(ipiv)
    anorm=maxval(sum(abs(matrix),dim=1))
    call dgetrf(order,order,matrix,order,ipiv,status)
    factor=.false.
    if(status/=0) return
    call dgecon('1',order,matrix,order,anorm,rcond,work,iwork,status)
    factor=status==0 .and. rcond>epsilon(1d0)*order
  end function

  subroutine build_hamiltonian()
    double precision :: one(n,n),el(ne,ne),couple(ne,ne,m),sgn,refEnergy
    integer :: p,q,r,s,sp,sq,det,out,b,l,j,k,mode

    ! Convert W_N to determinant matrix elements. The Fock term already
    ! contains the Hartree-exchange potential. Subtract the active reference
    ! contractions of the two-body integrals (stored in physicists' order).
    one=0d0
    do p=1,n
      one(p,p)=eps(p)
      do q=1,n
        do j=1,no
          one(p,q)=one(p,q)-2d0*eri(p,j,q,j)+eri(p,j,j,q)
        end do
      end do
    end do
    el=0d0
    couple=0d0
    do det=0,ne-1
      do p=1,n
        do q=1,n
          do sp=0,1
            out=det
            sgn=1d0
            call field(out,2*(q-1)+sp,.false.,sgn)
            call field(out,2*(p-1)+sp,.true.,sgn)
            el(out+1,det+1)=el(out+1,det+1)+sgn*one(p,q)
            couple(out+1,det+1,:)=couple(out+1,det+1,:)+sgn*v(p,q,:)
            do r=1,n
              do s=1,n
                do sq=0,1
                  out=det
                  sgn=1d0
                  call field(out,2*(q-1)+sp,.false.,sgn)
                  call field(out,2*(s-1)+sq,.false.,sgn)
                  call field(out,2*(r-1)+sq,.true.,sgn)
                  call field(out,2*(p-1)+sp,.true.,sgn)
                  el(out+1,det+1)=el(out+1,det+1)+0.5d0*sgn*eri(p,r,q,s)
                end do
              end do
            end do
          end do
        end do
      end do
      do j=1,no
        couple(det+1,det+1,:)=couple(det+1,det+1,:)-2*v(j,j,:)
      end do
    end do
    refEnergy=el(ref+1,ref+1)
    do k=1,ne
      el(k,k)=el(k,k)-refEnergy
    end do
    ham=0d0
    do b=1,nb
      j=(b-1)*ne
      ham(j+1:j+ne,j+1:j+ne)=el
      do k=1,ne
        ham(j+k,j+k)=ham(j+k,j+k)+dot_product(om,dble(occ(:,b)))
      end do
      do mode=1,m
        if(up(mode,b)==0) cycle
        l=(up(mode,b)-1)*ne
        ham(l+1:l+ne,j+1:j+ne)=sqrt(dble(occ(mode,b)+1))*couple(:,:,mode)
        ham(j+1:j+ne,l+1:l+ne)=transpose(ham(l+1:l+ne,j+1:j+ne))
      end do
    end do
  end subroutine
end subroutine R_STEOM_jojo

integer function STEOM_jojo_boson_dimension(n,m,cap) result(nb)
  implicit none
  integer,intent(in) :: n,m,cap
  integer,parameter :: maxDim=2048
  integer :: k,ne
  ! Four spin occupations per spatial orbital and binomial(m+cap,cap) boson states.
  ! Six spatial orbitals already exceed the limit before adding bosons.
  if(n<=5) then
    ne=4**n
    nb=1
    do k=1,cap
      if(dble(nb)*(dble(m)+k)/k > maxDim/ne) exit
      nb=nb*(m+k)/k
    end do
    if(k>cap) return
  end if
  write(*,'(A,I0,A,I0,A,I0,A,I0,A)') '  jojo needs more than ',maxDim,' Fock states for ',n, &
                                    ' spatial orbitals, ',m,' modes and boson_cap = ',cap,'.'
  write(*,'(A)') '  Set jojo_nocc and jojo_nvir after boson_cap on the STEOM-eB options row.'
  write(*,'(A)') '  For example, the fields "jojo 0.0 3 2 1" retain two occupied orbitals and one virtual.'
  error stop 'jojo Fock-space capacity exceeded'
end function
