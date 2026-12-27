subroutine STEOM_eB_spectrum(spin,TDA,Davidson,n,requested,tol,A,bc)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  include 'parameters.h'
  integer,intent(in) :: spin,n,requested
  logical,intent(in) :: TDA,Davidson
  double precision,intent(in) :: tol,A(n,n),bc(merge(0,n,TDA),merge(0,n,TDA),2)
  integer :: count,dim,k,info,it,first,ldv
  character :: show
  double precision,allocatable :: vec(:,:)
  character(7) :: manifold
  double precision :: residual,dummy(1,1)
  double precision,allocatable :: matrix(:,:),wr(:),wi(:),work(:)
  integer,allocatable :: order(:)
  manifold=merge('singlet','triplet',spin==1)
  if(.not.all(ieee_is_finite(A)).or..not.all(ieee_is_finite(bc))) error stop 'Nonfinite STEOM-eB response'
  dim=merge(n,2*n,TDA)
  count=n
  allocate(wr(dim),wi(dim))
  if(Davidson) then
    count=min(n,requested)
    call STEOM_eB_davidson(TDA,n,count,tol,[(A(k,k),k=1,n)],apply_dense,bc,wr(1:count),it,residual,info)
    if(info==0) then
      write(*,'(3A,I0,A,I0,A,ES12.4)') 'STEOM-eB Davidson (',manifold,'): ',count,' roots, iterations = ',it, &
                                        ', max residual = ',residual
      call print_excitation_energies('STEOM-eB',manifold,count,wr)
      return
    end if
    write(*,'(3A)') 'STEOM-eB Davidson (',manifold,'): switching to dense diagonalization'
  end if
  allocate(matrix(dim,dim),order(dim),work(4*dim))
  matrix(:n,:n)=A
  if(.not.TDA) then
    matrix(:n,n+1:)=bc(:,:,1)
    matrix(n+1:,:n)=-bc(:,:,2)
    matrix(n+1:,n+1:)=-transpose(A)
  end if
  call get_environment_variable('QUACK_STEOM_VECTORS',show)
  ldv=merge(dim,1,TDA.and.show=='1')
  allocate(vec(ldv,ldv))
  call dgeev('N',merge('V','N',TDA.and.show=='1'),dim,matrix,dim,wr,wi,dummy,1,vec,ldv,work,size(work),info)
  if(info/=0.or..not.all(ieee_is_finite(wr)).or..not.all(ieee_is_finite(wi))) error stop 'STEOM-eB diagonalization failed'
  order=[(k,k=1,dim)]
  call quick_sort(wr,order,dim)
  wi=wi(order)
  if(TDA.and.show=='1') then
    do k=1,min(n,requested)
      if(abs(wi(k))<1d-12) write(*,'(A,I6,*(1X,ES24.15))') 'STEOM vector ',k,wr(k),vec(:,order(k))
    end do
  end if
  first=dim-n+1
  if((.not.TDA.and.wr(first)<=0d0).or.any(abs(wi(first:first+count-1))>1d-8)) then
    ! Include both signs for marginal or complex full-response pairs.
    write(*,'(3A)') 'STEOM-eB ',manifold,' nonpositive or complex mode: signed spectrum'
    write(*,'(A)') '   State           Re (Eh)           Im (Eh)           Re (eV)           Im (eV)'
    do k=1,dim
      write(*,'(I8,4(1X,F17.8))') k,wr(k),wi(k),wr(k)*HaToeV,wi(k)*HaToeV
    end do
  else
    call print_excitation_energies('STEOM-eB',manifold,count,wr(first:))
  end if
contains
  subroutine apply_dense(x,y,transposed)
    double precision,intent(in) :: x(n)
    double precision,intent(out) :: y(n)
    logical,intent(in) :: transposed
    if(transposed) then
      y=matmul(transpose(A),x)
    else
      y=matmul(A,x)
    end if
  end subroutine
end subroutine

subroutine STEOM_eB_davidson(TDA,n,nRoots,tol,diagonal,applyA,bc,roots,iterations,residual,info)
! Use a common spatial subspace for X and Y. The projected full matrix retains
! the Hamiltonian block structure, including independent B and C blocks.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  logical,intent(in) :: TDA
  integer,intent(in) :: n,nRoots
  double precision,intent(in) :: tol,diagonal(n),bc(merge(0,n,TDA),merge(0,n,TDA),2)
  external :: applyA
  double precision,intent(out) :: roots(nRoots),residual
  integer,intent(out) :: iterations,info
  integer :: limit,m,k,j,c,components,ld,dim,seed,status,old,idx
  double precision :: denominator(n),trial(n),dummy(1,1),floor,scale
  logical :: available(n)
  double precision,allocatable :: basis(:,:),av(:,:),bv(:,:),cv(:,:),atv(:,:),projected(:,:),right(:,:),work(:)
  double precision,allocatable :: wr(:),wi(:),vectors(:,:,:),errors(:,:,:),norms(:)
  integer,allocatable :: order(:)
  character :: show
  components=merge(1,2,TDA)
  limit=min(n,max(32,6*nRoots+8))
  ld=components*limit
  allocate(basis(n,limit),av(n,limit),bv(n,merge(0,limit,TDA)),cv(n,merge(0,limit,TDA)),atv(n,merge(0,limit,TDA)))
  allocate(projected(ld,ld),right(ld,ld),work(4*ld),wr(ld),wi(ld),order(ld))
  allocate(vectors(n,components,nRoots),errors(n,components,nRoots),norms(nRoots))
  floor=sqrt(epsilon(1d0))*max(1d0,maxval(abs(diagonal)))
  info=1
  residual=huge(1d0)
  available=.true.
  m=0
  do k=1,min(n,nRoots+2)
    seed=minloc(diagonal,dim=1,mask=available)
    available(seed)=.false.
    do j=1,n
      trial(j)=0.05d0*sin(dble(j)*k*sqrt(2d0))/sqrt(dble(n))
    end do
    trial(seed)=trial(seed)+1d0
    call append_trial()
  end do
  do iterations=1,200
    dim=m*components
    projected(:m,:m)=matmul(transpose(basis(:,:m)),av(:,:m))
    if(.not.TDA) then
      projected(:m,m+1:dim)=matmul(transpose(basis(:,:m)),bv(:,:m))
      projected(m+1:dim,:m)=-matmul(transpose(basis(:,:m)),cv(:,:m))
      projected(m+1:dim,m+1:dim)=-transpose(projected(:m,:m))
    end if
    call dgeev('N','V',dim,projected,ld,wr,wi,dummy,1,right,ld,work,size(work),status)
    if(status/=0.or..not.all(ieee_is_finite(wr(:dim))).or..not.all(ieee_is_finite(wi(:dim)))) return
    order(:dim)=[(j,j=1,dim)]
    call quick_sort(wr,order,dim)
    do k=1,nRoots
      j=dim-m+k
      idx=order(j)
      if(.not.TDA.and.wr(j)<=0d0) return
      ! Nearly degenerate real roots can form a complex pair in the projected
      ! problem. Use the independent real and imaginary columns of DGEEV as
      ! trial directions and test each normalized vector in the full space.
      if(wi(idx)/=0d0) then
        scale=norm2(right(:dim,idx))
        if(scale<sqrt(epsilon(1d0))) return
        right(:dim,idx)=right(:dim,idx)/scale
      end if
      roots(k)=wr(j)
      vectors(:,1,k)=matmul(basis(:,:m),right(:m,idx))
      errors(:,1,k)=matmul(av(:,:m),right(:m,idx))-roots(k)*vectors(:,1,k)
      if(.not.TDA) then
        vectors(:,2,k)=matmul(basis(:,:m),right(m+1:dim,idx))
        errors(:,1,k)=errors(:,1,k)+matmul(bv(:,:m),right(m+1:dim,idx))
        errors(:,2,k)=-matmul(cv(:,:m),right(:m,idx))-matmul(atv(:,:m),right(m+1:dim,idx))-roots(k)*vectors(:,2,k)
      end if
      norms(k)=norm2(errors(:,:,k))
    end do
    residual=maxval(norms)
    if(residual<=tol) then
      if(any(abs(wi(order(dim-m+1:dim-m+nRoots)))>min(tol,1d-8))) return
      call get_environment_variable('QUACK_STEOM_VECTORS',show)
      if(TDA.and.show=='1') then
        do k=1,nRoots
          write(*,'(A,I6,*(1X,ES24.15))') 'STEOM vector ',k,roots(k),vectors(:,1,k)
        end do
      end if
      info=0
      return
    end if
    if(m+components*count(norms>tol)>limit.and.limit<n) then
      m=0
      do k=1,nRoots
        do c=1,components
          trial=vectors(:,c,k)
          call append_trial()
        end do
      end do
    end if
    old=m
    do k=1,nRoots
      if(norms(k)<=tol) cycle
      do c=1,components
        if(m==limit) exit
        denominator=roots(k)-merge(diagonal,-diagonal,c==1)
        where(abs(denominator)<floor) denominator=sign(floor,denominator)
        trial=errors(:,c,k)/denominator
        call append_trial()
      end do
    end do
    if(m==old) return
  end do
contains
  subroutine append_trial()
    integer :: pass
    double precision :: initial,length
    initial=norm2(trial)
    do pass=1,2
      if(m>0) trial=trial-matmul(basis(:,:m),matmul(transpose(basis(:,:m)),trial))
    end do
    length=norm2(trial)
    if(length<=100*epsilon(1d0)*initial) return
    m=m+1
    basis(:,m)=trial/length
    call applyA(basis(:,m),av(:,m),.false.)
    if(.not.TDA) then
      bv(:,m)=matmul(bc(:,:,1),basis(:,m))
      cv(:,m)=matmul(bc(:,:,2),basis(:,m))
      call applyA(basis(:,m),atv(:,m),.true.)
    end if
  end subroutine
end subroutine
