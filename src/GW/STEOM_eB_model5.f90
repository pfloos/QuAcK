subroutine STEOM_eB_dressed(n,no,ns,e,omega,vertex,maxIter,tol,maxDIIS,davidson,qpTol,creation,scalar, &
                            poles,weights,displace,kernel,potential,minQPWeight)
! Models 5 and 6 share the electronic equations. Model 6 includes the CIS
! interaction and eliminates the bosonic singles at each electronic iteration.
! Neutral T1 + one-pair/one-boson T2, followed by separate dressed IP and EA
! problems. vertex enters as M and leaves as (1-T1) M (1+T1).
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  integer,intent(in) :: n,no,ns,maxIter,maxDIIS
  logical,intent(in) :: davidson,displace
  double precision,intent(in) :: kernel(ns,ns)
  double precision,intent(out) :: potential(n,n)
  double precision,allocatable :: bathMatrix(:,:),z(:)
  integer,allocatable :: piv(:)
  integer :: info
  double precision :: bosonResidual
  double precision,intent(in) :: e(n),omega(ns),tol,qpTol,minQPWeight
  double precision,intent(inout) :: vertex(n,n,ns)
  double precision,intent(out) :: creation(n,n,ns),scalar(ns),poles(n),weights(n)
  integer :: nv,v,k,i,iter,depth,length,history
  double precision :: rcond,residual
  double precision,allocatable :: x(:,:,:),r(:,:,:),den(:,:,:),errors(:,:),vectors(:,:),m(:,:,:)
  double precision,allocatable :: left(:,:),right(:,:),overlap(:,:),p(:,:),q(:,:)

  potential=0d0
  bosonResidual=0d0
  if(displace) then
    allocate(bathMatrix(ns,ns),z(ns),piv(ns))
  else
    allocate(bathMatrix(0,0),z(0),piv(0))
  end if
  nv=n-no
  v=no+1
  if(ns/=no*nv.or.int(ns,int64)*(ns+1)>huge(length)) error stop 'Invalid STEOM-eB amplitude dimensions'
  length=ns*(ns+1)
  depth=min(maxDIIS,maxIter)
  allocate(x(nv,no,0:ns),r(nv,no,0:ns),den(nv,no,0:ns),m(nv,no,ns))
  allocate(errors(length,depth),vectors(length,depth),left(nv,nv),right(no,no),overlap(ns,ns),p(no,no),q(nv,nv))
  do i=1,no
    den(:,i,0)=e(v:)-e(i)
  end do
  do k=1,ns
    den(:,:,k)=den(:,:,0)+omega(k)
    m(:,:,k)=transpose(vertex(:no,v:,k))
  end do
  if(any(den<=0d0)) error stop 'Nonpositive STEOM-eB orbital or bosonic gap'
  x(:,:,0)=0d0
  x(:,:,1:)=-m/den(:,:,1:)
  residual=huge(1d0)
  do iter=0,maxIter
    ! Pack singles and doubles in the same DIIS vector, with mode 0 for singles.
    associate(t=>x(:,:,0),tau=>x(:,:,1:))
      left=0d0
      right=0d0
      r=den*x
      do k=1,ns
        left=left+matmul(tau(:,:,k),transpose(m(:,:,k)))
        right=right+matmul(transpose(m(:,:,k)),tau(:,:,k))
        p=vertex(:no,:no,k)+matmul(transpose(m(:,:,k)),t)
        q=vertex(v:,v:,k)-matmul(t,transpose(m(:,:,k)))
        scalar(k)=2d0*sum(m(:,:,k)*t)
        r(:,:,0)=r(:,:,0)+matmul(q,tau(:,:,k))-matmul(tau(:,:,k),p)+scalar(k)*tau(:,:,k)
        ! D = M_vo + Q t - t M_oo (the quadratic term occurs once).
        r(:,:,k)=r(:,:,k)+vertex(v:,:no,k)+matmul(q,t)-matmul(t,vertex(:no,:no,k))
      end do
      call dgemm('T','N',ns,ns,ns,1d0,m,ns,x(:,:,1:),ns,0d0,overlap,ns)
      if(displace) then
        ! overlap(mu,nu)=D(mu,nu). Solve (Omega+2 D^T) z = -c.
        bathMatrix=2d0*transpose(overlap)
        do k=1,ns
          bathMatrix(k,k)=bathMatrix(k,k)+omega(k)
        end do
        z=-scalar
        call dgesv(ns,1,bathMatrix,ns,piv,z,ns,info)
        if(info/=0.or..not.all(ieee_is_finite(z))) error stop 'STEOM-eB boson displacement solve failed'
        bosonResidual=norm2(omega*z+2d0*matmul(transpose(overlap),z)+scalar)
        ! J = (1-t) sum_mu z(mu) M(mu) (1+t)
        call dgemv('N',n*n,ns,1d0,vertex,n*n,z,1,0d0,potential,1)
        potential(v:,:)=potential(v:,:)-matmul(t,potential(:no,:))
        potential(:,:no)=potential(:,:no)+matmul(potential(:,v:),t)
        r(:,:,0)=r(:,:,0)+potential(v:,:no)
        ! Packed column zero is t. All subsequent columns are tau.
        call dgemm('N','N',ns,ns+1,ns,1d0,kernel,ns,x,ns,1d0,r,ns)
        do k=1,ns
          r(:,:,k)=r(:,:,k)+matmul(potential(v:,v:),tau(:,:,k))-matmul(tau(:,:,k),potential(:no,:no))
        end do
      end if
      call dgemm('N','N',ns,ns,ns,2d0,x(:,:,1:),ns,overlap,ns,1d0,r(:,:,1:),ns)
      do k=1,ns
        r(:,:,k)=r(:,:,k)-matmul(left,tau(:,:,k))-matmul(tau(:,:,k),right)
      end do
    end associate
    residual=hypot(norm2(r),bosonResidual)
    if(.not.ieee_is_finite(residual)) error stop 'Nonfinite STEOM-eB neutral residual'
    if(residual<=tol.or.iter==maxIter) exit
    x=x-r/den
    if(depth>1) then
      history=min(iter+1,depth)
      call DIIS_extrapolation(rcond,length,length,history,errors,vectors,r,x)
    end if
  end do
  write(*,'(A,I0,A,2ES13.4)') '  STEOM-eB neutral updates = ',iter,', T1 and T2 residuals (Eh) = ',norm2(r(:,:,0)),norm2(r(:,:,1:))
  if(residual>tol) error stop 'STEOM-eB neutral amplitudes failed to converge'
  if(displace) then
    write(*,'(A,2ES14.5)') '  Boson singles norm and residual (Eh) = ',norm2(z),bosonResidual
    write(*,'(A,F18.10)') '  STEOM-eB vacuum scalar shift (Eh) = ',2d0*sum(m*x(:,:,1:))+dot_product(scalar,z)
    deallocate(bathMatrix,z,piv)
  else
    write(*,'(A,F18.10)') '  STEOM-eB vacuum scalar shift (Eh) = ',2d0*sum(m*x(:,:,1:))
    write(*,'(A,ES12.4)') '  Unprojected one-boson residual (Eh) = ',norm2(scalar)
  end if
  deallocate(errors,vectors,r,den)
  creation=0d0
  creation(v:,:no,:)=x(:,:,1:)
  do k=1,ns
    associate(t=>x(:,:,0))
      vertex(v:,v:,k)=vertex(v:,v:,k)-matmul(t,transpose(m(:,:,k)))
      vertex(v:,:no,k)=vertex(v:,:no,k)+matmul(vertex(v:,v:,k),t)-matmul(t,vertex(:no,:no,k))
      vertex(:no,:no,k)=vertex(:no,:no,k)+matmul(transpose(m(:,:,k)),t)
    end associate
  end do
  do i=1,no
    right(i,i)=right(i,i)+e(i)
  end do
  do i=1,nv
    left(i,i)=left(i,i)-e(no+i)
  end do
  right=right+potential(:no,:no)
  left=left-potential(v:,v:)
  call sector(.true.,no,nv,transpose(right),e(:no),poles(:no),weights(:no))
  call sector(.false.,nv,no,-left,e(v:),poles(v:),weights(v:))

contains
  subroutine sector(ip,np,other,pp,ref,energy,weight)
    logical,intent(in) :: ip
    integer,intent(in) :: np,other
    double precision,intent(in) :: pp(np,np),ref(np)
    double precision,intent(out) :: energy(np),weight(np)
    double precision,allocatable :: coupling(:,:,:,:),a(:,:,:),b(:,:,:),graph(:,:,:),bath(:,:)
    integer :: mu,j
    double precision :: s
    s=merge(-1d0,1d0,ip)
    allocate(coupling(np,np,ns,2),a(np,ns,other),b(np,ns,other),bath(ns,ns),graph(np,ns,np))
    bath=s*2d0*overlap
    do mu=1,ns
      bath(mu,mu)=bath(mu,mu)+s*omega(mu)
      if(ip) then
        coupling(:,:,mu,1)=transpose(vertex(:no,:no,mu))
        a(:,mu,:)=transpose(x(:,:,mu))
        b(:,mu,:)=transpose(m(:,:,mu))
      else
        coupling(:,:,mu,1)=vertex(v:,v:,mu)
        a(:,mu,:)=x(:,:,mu)
        b(:,mu,:)=m(:,:,mu)
      end if
      ! IP eigenvalues are removal poles, hence the reversed sign.
      coupling(:,:,mu,2)=coupling(:,:,mu,1)
      if(displace) then
        if(ip) then
          coupling(:,:,mu,2)=coupling(:,:,mu,2)+transpose(matmul(potential(:no,v:),x(:,:,mu)))
        else
          coupling(:,:,mu,2)=coupling(:,:,mu,2)-matmul(x(:,:,mu),potential(:no,v:))
        end if
      end if
      do j=1,np
        coupling(j,j,mu,1)=coupling(j,j,mu,1)+s*scalar(mu)
        if(.not.displace) coupling(j,j,mu,2)=coupling(j,j,mu,1)
      end do
    end do
    call STEOM_eB_sector(ip,displace,davidson,qpTol,np,ns,other,ref,pp,coupling,bath,a,b,energy,weight,graph,minQPWeight)
    do mu=1,ns
      if(ip) then
        creation(:no,:no,mu)=-transpose(graph(:,mu,:))
      else
        creation(v:,v:,mu)=graph(:,mu,:)
      end if
    end do
  end subroutine
end subroutine

subroutine STEOM_eB_sector(ip,displace,davidson,tol,np,ns,nr,ref,pp,coupling,bath,a,b,energy,weight,graph,minQPWeight)
! One nonsymmetric sector. The secondary index is (orbital,mode), orbital fastest.
! H_QQ X = H_PP X + X bath - sign * A (B^T vec(X)).
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  logical,intent(in) :: ip,displace,davidson
  integer,intent(in) :: np,ns,nr
  double precision,intent(in) :: minQPWeight,tol,ref(np),pp(np,np),coupling(np,np,ns,2),bath(ns,ns),a(np*ns,nr),b(np*ns,nr)
  double precision,intent(out) :: energy(np),weight(np),graph(np*ns,np)
  integer,parameter :: followAfter=200
  integer :: maxSteps
  integer :: n,nq,limit,m,iter,i,j,k,mu,idx,old,info,first,last,pick(np),pivot(np)
  double precision :: dummy(1,1),s,residual,scale,sv(np),groupNorm
  double precision,allocatable :: basis(:,:),images(:,:),h(:,:),vr(:,:),wr(:),wi(:),work(:),score(:,:)
  double precision,allocatable :: roots(:,:),err(:,:),diag(:),trial(:),rhs(:,:),physical(:,:)
  character(2) :: name
  double precision,allocatable :: projections(:,:),previous(:,:),primary(:,:),direction(:),lengths(:)

  maxSteps=merge(640,512,displace)
  name=merge('IP','EA',ip)
  s=merge(-1d0,1d0,ip)
  nq=np*ns
  n=np+nq
  if(.not.davidson.and.n>4000) error stop 'Enable COT Davidson for STEOM-eB charged dimensions above 4000'
  limit=merge(min(n,max(128,10*np)),n,davidson)
  allocate(basis(n,limit),images(n,limit),h(limit,limit),vr(limit,limit),wr(limit),wi(limit),work(5*limit))
  allocate(score(limit,np),roots(n,np),err(n,np),trial(n),diag(n),physical(np,np))
  do i=1,np
    diag(i)=pp(i,i)
    do mu=1,ns
      j=i+np*(mu-1)
      diag(np+j)=diag(i)+bath(mu,mu)-s*dot_product(a(j,:),b(j,:))
    end do
  end do
  m=merge(np,n,davidson)
  basis(:,:m)=0d0
  do j=1,m
    basis(j,j)=1d0
    call apply(basis(:,j),images(:,j))
  end do
  allocate(projections(limit,np),previous(limit,np),primary(np,limit),direction(np),lengths(limit))
  do iter=1,maxSteps
    if(davidson) then
      call dgemm('T','N',m,m,n,1d0,basis,n,images,n,0d0,h,limit)
    else
      h=images
    end if
    call dgeev('N','V',m,h,limit,wr,wi,dummy,1,vr,limit,work,size(work),info)
    if(info/=0.or..not.all(ieee_is_finite(wr(:m)))) error stop 'STEOM-eB charged diagonalization failed'
    ! Follow HF character, pooling weights within degenerate multiplets.
    score(:m,:)=matmul(transpose(vr(:m,:m)),transpose(basis(:np,:m)))**2
    ! High-lying EA roots can exchange HF weight repeatedly at restarts.
    ! Retain HF character but also track the preceding normalized Ritz vectors.
    if(displace.and.iter>followAfter) then
      if(iter==followAfter+1) write(*,'(3A)') '  STEOM-eB ',name,' following Ritz overlaps'
      call dgemm('T','N',m,np,n,1d0,basis,n,roots,n,0d0,previous,limit)
      call dgemm('T','N',m,np,m,1d0,vr,limit,previous,limit,0d0,projections,limit)
      score(:m,:)=score(:m,:)+projections(:m,:)**2
    end if
    first=1
    do while(first<=np)
      last=first
      do while(last<np)
        if(abs(ref(last+1)-ref(first))>1d-8) exit
        last=last+1
      end do
      if(last>first) then
        do j=1,m
          groupNorm=sum(score(j,first:last))
          score(j,first:last)=groupNorm
        end do
      end if
      first=last+1
    end do
    call RGW_assign_charged_roots(m,np,score(:m,:),pick)
    ! Individual overlaps do not guarantee an invertible orbital projection.
    ! Keep the HF selection where possible. Replace dependent directions by
    ! the Ritz vector with the largest remaining independent primary component.
    if(displace) then
      call dgemm('N','N',np,m,m,1d0,basis,n,vr,limit,0d0,primary,np)
      do j=1,np
        lengths(:m)=sum(primary(:,:m)**2,dim=1)
        k=pick(j)
        if(lengths(k)<1d-6) then
          k=maxloc(lengths(:m),dim=1)
          pick(j)=k
        end if
        if(lengths(k)<1d-20) error stop 'STEOM-eB charged subspace lost orbital rank'
        direction=primary(:,k)/sqrt(lengths(k))
        call dgemv('T',np,m,1d0,primary,np,direction,1,0d0,lengths,1)
        call dger(np,m,-1d0,direction,1,lengths,1,primary,np)
        primary(:,k)=0d0
      end do
    end if
    residual=0d0
    do j=1,np
      k=pick(j)
      energy(j)=wr(k)
      ! A complex projected pair supplies two real expansion directions.
      ! Accept only real eigenpairs with a small full-space residual.
      scale=norm2(vr(:m,k))
      if(scale<1d-14) error stop 'STEOM-eB ill-conditioned charged eigenvector'
      h(:m,j)=vr(:m,k)/scale
    end do
    call dgemm('N','N',n,np,m,1d0,basis,n,h,limit,0d0,roots,n)
    call dgemm('N','N',n,np,m,1d0,images,n,h,limit,0d0,err,n)
    do j=1,np
      k=pick(j)
      err(:,j)=err(:,j)-energy(j)*roots(:,j)
      if(.not.all(ieee_is_finite(err(:,j)))) error stop 'Nonfinite STEOM-eB charged residual'
      residual=max(residual,norm2(err(:,j)),abs(wi(k)))
    end do
    if(residual<=tol) then
      do j=1,np
        call apply(roots(:,j),err(:,j))
        err(:,j)=err(:,j)-energy(j)*roots(:,j)
        residual=max(residual,norm2(err(:,j)))
      end do
      if(residual<=tol) exit
    end if
    if(.not.davidson.or.m==n) exit
    if(m+np>limit.and.limit<n) then
      ! Nonsymmetric Ritz vectors must be reorthogonalized at every restart.
      m=0
      do j=1,np
        trial=roots(:,j)
        call append()
      end do
      do j=1,np
        trial=0d0
        trial(j)=1d0
        call append()
      end do
    end if
    old=m
    do j=1,np
      if(norm2(err(:,j))<=tol.or.m==limit) cycle
      trial=energy(j)-diag
      trial=err(:,j)/sign(max(abs(trial),1d-3),trial)
      idx=m
      call append()
      if(idx==m) then
        trial=err(:,j)
        call append()
      end if
    end do
    if(m==old) exit
  end do
  write(*,'(3A,I0,A,I0,A,ES12.4)') '  Dressed ',name,' dimension = ',n,', iterations = ',min(iter,maxSteps),', residual = ',residual
  if(residual>tol) error stop 'STEOM-eB charged roots complex or unconverged'
  deallocate(basis,images,h,vr,err)
  weight=sum(roots(:np,:)**2,dim=1)
  if(displace) then
    call projected_amplitudes()
    return
  end if

  ! Model 5 still uses all charged candidates and filters neutral pairs later.
  physical=roots(:np,:)
  call dgesvd('N','N',np,np,physical,np,sv,dummy,1,dummy,1,work,size(work),info)
  if(info/=0.or.sv(np)<1d-10.or.sv(1)>1d10*sv(np)) error stop 'Singular STEOM-eB primary projection'
  physical=transpose(roots(:np,:))
  rhs=transpose(roots(np+1:,:))
  call dgesv(np,nq,physical,np,pivot,rhs,np,info)
  if(info/=0.or..not.all(ieee_is_finite(rhs))) error stop 'STEOM-eB intermediate normalization failed'
  graph=transpose(rhs)

contains
  subroutine projected_amplitudes()
    ! For model 6, Z is the squared P norm of a normalized right eigenvector.
    ! Keep the original P basis. Only the number of columns of C changes.
    integer :: j,k,nkeep
    double precision,allocatable :: u(:,:),vt(:,:),tmp(:,:)

    nkeep=count(weight>=minQPWeight)
    write(*,'(3A,I0,A,I0)') '  STEOM-eB ',name,' retained charged roots = ',nkeep,' / ',np
    graph=0d0
    if(nkeep==0) return
    k=0
    do j=1,np
      if(weight(j)<minQPWeight) cycle
      k=k+1
      if(k/=j) roots(:,k)=roots(:,j)
    end do

    ! C_P = U diag(sv) V^T. The minimum-norm extension C_Q C_P^+
    ! reproduces the retained poles and vanishes on the orthogonal complement.
    allocate(u(np,nkeep),vt(nkeep,nkeep),tmp(nq,nkeep))
    physical(:,:nkeep)=roots(:np,:nkeep)
    call dgesvd('S','S',np,nkeep,physical,np,sv,u,np,vt,nkeep,work,size(work),info)
    if(info/=0) error stop 'STEOM-eB primary SVD failed'
    write(*,'(3A,ES12.4)') '  STEOM-eB ',name,' smallest primary singular value = ',sv(nkeep)
    if(sv(nkeep)<1d-10.or.sv(1)>1d10*sv(nkeep)) error stop 'Dependent STEOM-eB retained primary projections'
    do j=1,nkeep
      u(:,j)=u(:,j)/sv(j)
    end do
    call dgemm('N','T',nq,nkeep,nkeep,1d0,roots(np+1,1),n,vt,nkeep,0d0,tmp,nq)
    call dgemm('N','T',nq,np,nkeep,1d0,tmp,nq,u,np,0d0,graph,nq)
    if(.not.all(ieee_is_finite(graph))) error stop 'Nonfinite STEOM-eB projected amplitudes'
  end subroutine projected_amplitudes

  subroutine apply(x,y)
    double precision,intent(in),target :: x(n)
    double precision,intent(out),target :: y(n)
    double precision,pointer :: q(:,:),z(:,:)
    double precision :: tmp(nr)
    integer :: mode
    q(1:np,1:ns)=>x(np+1:)
    z(1:np,1:ns)=>y(np+1:)
    y(:np)=matmul(pp,x(:np))
    call dgemm('N','N',np,ns,np,1d0,pp,np,q,np,0d0,z,np)
    call dgemm('N','N',np,ns,ns,1d0,q,np,bath,ns,1d0,z,np)
    call dgemv('T',nq,nr,1d0,b,nq,q,1,0d0,tmp,1)
    call dgemv('N',nq,nr,-s,a,nq,tmp,1,1d0,z,1)
    do mode=1,ns
      ! Independent primary-to-satellite and satellite-to-primary couplings.
      y(:np)=y(:np)+matmul(coupling(:,:,mode,1),q(:,mode))
      z(:,mode)=z(:,mode)+matmul(coupling(:,:,mode,2),x(:np))
    end do
  end subroutine

  subroutine append()
    integer :: pass
    double precision :: norm,projection(limit)
    do pass=1,2
      if(m==0) exit
      call dgemv('T',n,m,1d0,basis,n,trial,1,0d0,projection,1)
      call dgemv('N',n,m,-1d0,basis,n,projection,1,1d0,trial,1)
    end do
    norm=norm2(trial)
    if(norm<1d-12) return
    m=m+1
    basis(:,m)=trial/norm
    call apply(basis(:,m),images(:,m))
  end subroutine
end subroutine
