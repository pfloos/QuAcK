subroutine STEOM_eB_amplitudes(n,no,ns,e,omega,vertex,graph,maxIter,tol,maxDIIS,feedback,creation)

! Normal-ordered creation-only STEOM transformation. The two scattering
! blocks come from the joint charged solve. Only tau(a,i,mode) is iterated.

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  integer,intent(in) :: n,no,ns,maxIter,maxDIIS
  logical,intent(in) :: feedback
  double precision,intent(in) :: e(n),omega(ns),vertex(n,n,ns),graph(n*ns,n),tol
  double precision,intent(out) :: creation(n,n,ns)

  integer :: nv,mode,i,iter,history,depth,length
  double precision :: rcond,residual
  double precision,allocatable :: tau(:,:,:),r(:,:,:),m(:,:,:),den(:,:,:),errors(:,:),vectors(:,:)
  double precision,allocatable :: left(:,:),right(:,:),overlap(:,:),g(:,:)

  nv=n-no
  if(ns/=no*nv.or.int(ns,int64)*ns>huge(length)) error stop 'Invalid STEOM-eB amplitude dimensions'
  length=ns*ns
  depth=min(maxDIIS,maxIter)
  allocate(tau(nv,no,ns),r(nv,no,ns),m(nv,no,ns),den(nv,no,ns),errors(length,depth),vectors(length,depth))
  allocate(left(nv,nv),right(no,no),overlap(ns,ns),g(nv,no))
  creation=0d0
  do mode=1,ns
    creation(:no,:no,mode)=-transpose(graph(mode:no*ns:ns,:no))
    creation(no+1:,no+1:,mode)=graph(no*ns+mode::ns,no+1:)
    do i=1,no
      den(:,i,mode)=omega(mode)+e(no+1:)-e(i)
    end do
  end do
  if(any(den<=0d0)) error stop 'Nonpositive STEOM-eB neutral amplitude denominator'
  m=vertex(no+1:,:no,:)
  tau=-m/den

  write(*,'(A,I0,A,ES10.3,A,I0,A,L1)') '  Neutral amplitudes: max_iter = ',maxIter,', threshold = ',tol, &
                                     ', DIIS = ',depth,', feedback = ',feedback
  do iter=0,maxIter
    left=0d0
    right=0d0
    g=0d0
    do mode=1,ns
      left=left+matmul(tau(:,:,mode),transpose(m(:,:,mode)))
      right=right+matmul(transpose(m(:,:,mode)),tau(:,:,mode))
      if(feedback) g=g+matmul(vertex(no+1:,no+1:,mode),tau(:,:,mode)) &
                      -matmul(tau(:,:,mode),vertex(:no,:no,mode))
    end do

    ! Flatten (a,i) for Y(mu,nu) = sum_ai M(ai,mu)*tau(ai,nu).
    call dgemm('T','N',ns,ns,ns,1d0,m,ns,tau,ns,0d0,overlap,ns)
    r=m+den*tau
    call dgemm('N','N',ns,ns,ns,2d0,tau,ns,overlap,ns,1d0,r,ns)
    do mode=1,ns
      r(:,:,mode)=r(:,:,mode)-matmul(left,tau(:,:,mode))-matmul(tau(:,:,mode),right)
      if(feedback) r(:,:,mode)=r(:,:,mode)-matmul(creation(no+1:,no+1:,mode),g) &
                                         +matmul(g,creation(:no,:no,mode))
    end do
    residual=norm2(r)
    if(.not.ieee_is_finite(residual)) error stop 'Nonfinite STEOM-eB amplitude residual'
    if(residual<=tol.or.iter==maxIter) exit
    tau=tau-r/den
    if(depth>1) then
      history=min(iter+1,depth)
      call DIIS_extrapolation(rcond,length,length,history,errors,vectors,r,tau)
    end if
  end do
  write(*,'(A,I0,A,ES12.4)') '  STEOM-eB neutral amplitude updates = ',iter,', residual (Eh) = ',residual
  if(residual>tol) error stop 'STEOM-eB neutral amplitudes failed to converge'
  creation(no+1:,:no,:)=tau
  write(*,'(A,F18.10)') '  STEOM-eB vacuum scalar shift (Eh) = ',2d0*sum(m*tau)
end subroutine STEOM_eB_amplitudes
