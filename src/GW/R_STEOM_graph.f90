subroutine R_STEOM_graph(model,n,no,m,cap,nb,tol,eps,om,v,eri,target,wantS,wantT,trip,singShift)
! Finite Fock-space evaluation of the normal-ordered STEOM exponential.
! Orbitals in this routine are local to the active space. ERIs use physicists' order.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  character(*),intent(in) :: model
  integer,intent(in) :: n,no,m,cap,nb
  logical,intent(in) :: wantS,wantT
  double precision,intent(in) :: tol,eps(n),om(m),v(n,n,m),eri(n,n,n,n),target(n*m,n)
  double precision,intent(out) :: trip(m,m),singShift(merge(m,0,wantS),merge(m,0,wantS))
  integer :: neighbor(m),ne,dim,ref,mu,k,stage,it,info,i,a,ia,spin,d1,z
  integer,allocatable :: occ(:,:),up(:,:),last(:),piv(:)
  double precision,allocatable :: U(:,:),lu(:,:),ham(:,:),gcols(:,:),states(:,:),probes(:,:)
  double precision,allocatable :: x(:,:),trial(:,:),res(:,:),nextRes(:,:)
  double precision :: alpha,err,energy0,sign1
  logical :: directGW,ok

  directGW=model=='Johannes'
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
  write(*,'(3A,I0,A,I0)') '  ',trim(model),' Fock dimension = ',dim,', total boson cutoff = ',cap
  if(directGW) then
    ! Equations (16), (26)-(27): use the charged graph as the coefficients of S.
    call normal_U(target)
    lu=U
    if(.not.factor(lu,piv)) error stop 'Singular Johannes normal-ordered exponential'
  else
    call match_graph()
  end if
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
  write(*,'(A,ES12.4)') '  '//trim(model)//' reference residual (Eh) = ',norm2(gcols(:,1))
  trip=0d0
  if(wantT) trip=matmul(transpose(states(:,2:1+m)),gcols(:,2:1+m))
  if(wantS) then
    k=2+merge(m,0,wantT)
    singShift=matmul(transpose(states(:,k:)),gcols(:,k:))-trip
  end if
contains
  subroutine match_graph()
    allocate(x(n*m,n),trial(n*m,n),res(n*m,n),nextRes(n*m,n))
    x=0d0
    ! The derivative of Y X^{-1} at the origin is the identity. Track that
    ! local branch with damped defect correction, enforcing the actual graph error.
    do stage=1,4
      call graph_residual(x,stage,res,ok)
      if(.not.ok) error stop 'Singular graphGW transformation on continuation branch'
      do it=1,120
        err=norm2(res)
        if(err<=tol) exit
        alpha=1d0
        do
          trial=x-alpha*res
          call graph_residual(trial,stage,nextRes,ok)
          if(ok) then
            if(norm2(nextRes)<err) exit
          end if
          alpha=alpha/2
          if(alpha<1d-6) error stop 'graphGW matching stalled on continuation branch'
        end do
        x=trial
        res=nextRes
      end do
      if(norm2(res)>tol) error stop 'graphGW graph tolerance not reached'
    end do
    write(*,'(A,ES12.4)') '  graphGW norm of Y X^{-1} - C = ',norm2(res)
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
    ! Project [G,c_j^dagger] onto hole/particle plus one boson.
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
    write(*,'(A,ES12.4)') '  '//trim(model)//' projected charged QP residual (Eh) = ',sqrt(weight)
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
    do degree=1,2*n
      acc=0d0
      do mode=1,m
        do col=1,n
          do row=1,n
            Acoef=0d0
            Bcoef=0d0
            h=coeff((row-1)*m+mode,col)
            if(row>no) Acoef=h
            if(row<=no) Bcoef=h
            if(.not.directGW) then
              if(max(row,col)<=no) Acoef=-coeff((col-1)*m+mode,row)
              if(min(row,col)>no) Bcoef=-coeff((col-1)*m+mode,row)
            end if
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

  subroutine graph_residual(coeff,step,error,valid)
    double precision,intent(in) :: coeff(n*m,n)
    integer,intent(in) :: step
    double precision,intent(out) :: error(n*m,n)
    logical,intent(out) :: valid
    integer :: j,b,orb,mode,k,row,level,det,dest,status,physPiv(n)
    double precision :: phase,spec,physical(n,n),aux(n,n*m),applied(dim)
    valid=.false.
    call normal_U(coeff)
    lu=U
    if(.not.factor(lu,piv)) return
    if(.not.allocated(probes)) allocate(probes(dim,1+no*(m+1)))
    probes=0d0
    probes(ref+1,1)=1d0
    do orb=1,no
      det=ref
      phase=1d0
      call field(det,2*(orb-1),.false.,phase)
      do mode=0,m
        level=1
        if(mode>0) level=up(mode,1)
        k=1+(orb-1)*(m+1)+mode+1
        probes((level-1)*ne+det+1,k)=phase
      end do
    end do
    call dgetrs('N',dim,size(probes,2),lu,dim,piv,probes,dim,status)
    if(status/=0) return
    do j=1,n
      do orb=1,n
        do mode=0,m
          level=1
          if(mode>0) level=up(mode,1)
          if(orb<=no) then
            row=ref+1
            k=1+(orb-1)*(m+1)+mode+1
            phase=1d0
          else
            det=ref
            phase=1d0
            call field(det,2*(orb-1),.true.,phase)
            row=(level-1)*ne+det+1
            k=1
          end if
          applied=0d0
          do b=0,nb-1
            do det=0,ne-1
              dest=det
              spec=phase
              call field(dest,2*(j-1),.true.,spec)
              if(spec/=0d0) applied(b*ne+dest+1)=spec*probes(b*ne+det+1,k)
            end do
          end do
          if(mode==0) then
            physical(j,orb)=dot_product(U(row,:),applied)
          else
            aux(j,(orb-1)*m+mode)=dot_product(U(row,:),applied)
          end if
        end do
      end do
    end do
    ! physical = X^T, aux = Y^T. Solve X^T Z^T = Y^T.
    if(.not.factor(physical,physPiv)) return
    call dgetrs('N',n,n*m,physical,n,physPiv,aux,n,status)
    if(status/=0) return
    error=transpose(aux)-(step/4d0)*target
    valid=all(ieee_is_finite(error))
  end subroutine

  subroutine build_hamiltonian()
    double precision :: one(n,n),el(ne,ne),couple(ne,ne,m),sgn
    integer :: p,q,r,s,sp,sq,det,out,b,l,j,k,mode
    one=0d0
    do p=1,n
      one(p,p)=eps(p)
      if(directGW) cycle
      do q=1,n
        do j=1,no
          one(p,q)=one(p,q)-2*eri(p,j,q,j)+eri(p,j,j,q)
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
            if(directGW) cycle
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
end subroutine R_STEOM_graph

integer function STEOM_graph_boson_dimension(n,m,cap) result(nb)
  implicit none
  integer,intent(in) :: n,m,cap
  integer,parameter :: maxDim=2048
  integer :: k,ne
  ! Four spin occupations per spatial orbital and binomial(m+cap,cap) boson states.
  if(n>5) error stop 'Finite STEOM-eB exceeds dense Fock-space capacity; reduce the active space'
  ne=4**n
  nb=1
  do k=1,cap
    if(dble(nb)*(dble(m)+k)/k > maxDim/ne) error stop 'Finite STEOM-eB exceeds 2048 Fock states; reduce active space or boson cap'
    nb=nb*(m+k)/k
  end do
end function
