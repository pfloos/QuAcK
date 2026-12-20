subroutine RGW_COT_roots(useDavidson,tolerance,nAct,nAux,f,B,D,reference,rootWidth,groupDegenerate,energies,roots,info)

! Select one distinct GW pole for each active HF orbital, for the symmetric
! supermatrix [f, B; transpose(B), diag(D)].

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  logical,intent(in) :: useDavidson,groupDegenerate
  integer,intent(in) :: nAct,nAux
  double precision,intent(in) :: tolerance,f(nAct,nAct),B(nAct,nAux),D(nAux),reference(nAct),rootWidth
  double precision,intent(out) :: energies(nAct),roots(nAct+nAux,nAct)
  integer,intent(out) :: info

  integer :: n

  n=nAct+nAux
  info=0
  if(useDavidson) then
    call davidson_roots()
  else
    call dense_roots()
  end if

contains

  subroutine dense_roots()

    integer :: i,picked(nAct)
    double precision,allocatable :: H(:,:),allEnergies(:),weights(:,:)

    write(*,'(A,I0)') 'GW-COT dense supermatrix dimension: ',n
    allocate(H(n,n),allEnergies(n),weights(n,nAct))
    H=0d0
    H(1:nAct,1:nAct)=f
    do i=1,nAux
      H(nAct+i,nAct+i)=D(i)
    end do
    H(1:nAct,nAct+1:n)=B
    H(nAct+1:n,1:nAct)=transpose(B)
    call diagonalize_matrix(n,H,allEnergies)
    weights=transpose(H(1:nAct,:))**2
    if(.not.all(ieee_is_finite(weights)) .or. .not.all(ieee_is_finite(allEnergies))) then
      info=3
      return
    end if
    call assign_roots(weights,allEnergies,picked)
    roots=H(:,picked)
    energies=allEnergies(picked)

  end subroutine dense_roots

  subroutine davidson_roots()

    integer,parameter :: maxIterations=256
    double precision,parameter :: denominatorFloor=0.001d0
    integer :: limit,m,iteration,i,j,k,oldSize,nMatvec,nRestart,picked(nAct)
    double precision :: rnorm(nAct),maxResidual
    double precision,allocatable :: basis(:,:),images(:,:),projection(:,:),theta(:),weights(:,:)
    double precision,allocatable :: rootImages(:,:),corrections(:,:),trial(:),diagonal(:),denominator(:)

    ! Allow room for nearby satellites before restarting. In particular,
    ! high virtual roots can share their HF weight with several Ritz states.
    limit=min(n,max(128,10*nAct))
    allocate(basis(n,limit),images(n,limit),projection(limit,limit),theta(limit),weights(limit,nAct))
    allocate(rootImages(n,nAct),corrections(n,nAct),trial(n),diagonal(n),denominator(n))
    diagonal(nAct+1:n)=D

    ! One unit vector per active occupied or virtual HF orbital.
    basis(:,1:nAct)=0d0
    images(1:nAct,1:nAct)=f
    do i=1,nAct
      basis(i,i)=1d0
      diagonal(i)=f(i,i)
    end do
    images(nAct+1:n,1:nAct)=transpose(B)
    m=nAct
    nMatvec=nAct
    nRestart=0
    info=8
    maxResidual=huge(1d0)
    write(*,'(A,I0,A,I0)') 'GW-COT Davidson supermatrix dimension: ',n,'  max subspace: ',limit

    write(*,'(A,ES12.4)') 'GW-COT Davidson residual threshold (Eh): ',tolerance

    do iteration=1,maxIterations
      call dgemm('T','N',m,m,n,1d0,basis,n,images,n,0d0,projection,limit)
      projection(1:m,1:m)=0.5d0*(projection(1:m,1:m)+transpose(projection(1:m,1:m)))
      call diagonalize_matrix(m,projection(1:m,1:m),theta(1:m))
      if(.not.all(ieee_is_finite(theta(1:m)))) exit

      ! Use the physical components of the Ritz vectors for root following.
      ! Form full Ritz vectors only for the roots assigned to HF orbitals.
      weights(1:m,:)=matmul(transpose(projection(1:m,1:m)),transpose(basis(1:nAct,1:m)))**2
      if(.not.all(ieee_is_finite(weights(1:m,:)))) exit
      call assign_roots(weights(1:m,:),theta(1:m),picked)
      do j=1,nAct
        k=picked(j)
        energies(j)=theta(k)
        roots(:,j)=matmul(basis(:,1:m),projection(1:m,k))
        rootImages(:,j)=matmul(images(:,1:m),projection(1:m,k))
        corrections(:,j)=rootImages(:,j)-energies(j)*roots(:,j)
        rnorm(j)=norm2(corrections(:,j))
      end do
      if(.not.all(ieee_is_finite(rnorm))) exit
      maxResidual=maxval(rnorm)
      if(maxResidual <= tolerance) then
        do j=1,nAct
          call apply(roots(:,j),trial)
          rootImages(:,j)=trial
          corrections(:,j)=trial-energies(j)*roots(:,j)
          rnorm(j)=norm2(corrections(:,j))
        end do
        nMatvec=nMatvec+nAct
        maxResidual=maxval(rnorm)
        if(.not.all(ieee_is_finite(rnorm))) exit
        if(maxResidual <= tolerance) then
          info=0
          exit
        end if
      end if

      ! Keep the followed Ritz vectors and restore the original HF target
      ! space at each restart so the orbital-character test stays anchored.
      if(m+nAct > limit .and. limit < n) then
        basis(:,1:nAct)=roots
        images(:,1:nAct)=rootImages
        m=nAct
        nRestart=nRestart+1
        do j=1,nAct
          trial=0d0
          trial(j)=1d0
          call append_vector(trial,basis,images,m,limit,nMatvec)
        end do
      end if

      oldSize=m
      do j=1,nAct
        if(rnorm(j) <= tolerance .or. m == limit) cycle
        denominator=energies(j)-diagonal
        denominator=sign(max(abs(denominator),denominatorFloor),denominator)
        trial=corrections(:,j)/denominator
        i=m
        call append_vector(trial,basis,images,m,limit,nMatvec)
        if(i /= m) cycle
        trial=corrections(:,j)
        call append_vector(trial,basis,images,m,limit,nMatvec)
      end do
      if(m == oldSize) exit
    end do

    write(*,'(A,I0,A,I0,A,I0)') 'GW-COT Davidson iterations: ',min(iteration,maxIterations), &
      '  matrix-vector products: ',nMatvec,'  restarts: ',nRestart
    write(*,'(A,ES12.4)') 'GW-COT largest eigenpair residual (Eh): ',maxResidual
    if(info /= 0) write(*,'(A)') 'GW-COT: Davidson root following did not converge.'

  end subroutine davidson_roots

  subroutine apply(x,y)

    double precision,intent(in) :: x(n)
    double precision,intent(out) :: y(n)

    y(1:nAct)=matmul(f,x(1:nAct))
    y(nAct+1:n)=D*x(nAct+1:n)
    call dgemv('N',nAct,nAux,1d0,B,nAct,x(nAct+1),1,1d0,y(1),1)
    call dgemv('T',nAct,nAux,1d0,B,nAct,x(1),1,1d0,y(nAct+1),1)

  end subroutine apply

  subroutine append_vector(trial,basis,images,m,limit,nMatvec)

    integer,intent(in) :: limit
    integer,intent(inout) :: m,nMatvec
    double precision,intent(inout) :: trial(n),basis(n,limit),images(n,limit)
    integer :: pass,j
    double precision :: norm

    do pass=1,2
      do j=1,m
        trial=trial-basis(:,j)*dot_product(basis(:,j),trial)
      end do
    end do
    norm=norm2(trial)
    if(norm <= 1d-13) return
    m=m+1
    basis(:,m)=trial/norm
    call apply(basis(:,m),images(:,m))
    nMatvec=nMatvec+1

  end subroutine append_vector

  subroutine assign_roots(weights,poles,picked)

    double precision,intent(inout) :: weights(:,:)
    double precision,intent(in) :: poles(:)
    integer,intent(out) :: picked(nAct)
    integer :: j,first,last
    double precision :: groupWeight(size(weights,1))

    ! A rotation within a degenerate orbital space redistributes individual
    ! overlaps. Follow the total projection to keep the multiplet together.
    if(groupDegenerate) then
      first=1
      do while(first<=nAct)
        last=first
        do while(last<nAct)
          if(abs(reference(last+1)-reference(first))>1d-8) exit
          last=last+1
        end do
        if(last>first) then
          groupWeight=sum(weights(:,first:last),dim=2)
          do j=first,last
            weights(:,j)=groupWeight
          end do
        end if
        first=last+1
      end do
    end if

    if(rootWidth > 0d0) then
      do j=1,nAct
        weights(:,j)=weights(:,j)*(rootWidth/hypot(rootWidth,poles-reference(j)))**2
      end do
    end if

    call RGW_assign_charged_roots(size(weights,1),nAct,weights,picked)

  end subroutine assign_roots

end subroutine RGW_COT_roots

subroutine RGW_assign_charged_roots(nRoots,nOrb,weights,picked)

  implicit none
  integer,intent(in) :: nRoots,nOrb
  double precision,intent(inout) :: weights(nRoots,nOrb)
  integer,intent(out) :: picked(nOrb)
  integer :: j,location(2)

  ! Greedy one-to-one assignment, with roots in the first array dimension.
  do j=1,nOrb
    location=maxloc(weights)
    picked(location(2))=location(1)
    weights(location(1),:)=-1d0
    weights(:,location(2))=-1d0
  end do

end subroutine RGW_assign_charged_roots

subroutine RGW_COT_auxiliaries(nOrb,nAct,nC,nOcc,nS,eRef,Om,rho,B,D)

! Shared auxiliary order is (orbital, mode), with occupied orbitals first.
  implicit none
  integer,intent(in) :: nOrb,nAct,nC,nOcc,nS
  double precision,intent(in) :: eRef(nOrb),Om(nS),rho(nOrb,nOrb,nS)
  double precision,intent(out) :: B(nAct,nAct*nS),D(nAct*nS)
  integer :: q,mode,mu

  do q=1,nAct
    do mode=1,nS
      mu=(q-1)*nS+mode
      D(mu)=eRef(nC+q)+merge(-Om(mode),Om(mode),q <= nOcc)
      B(:,mu)=sqrt(2d0)*rho(nC+1:nC+nAct,nC+q,mode)
    end do
  end do
end subroutine RGW_COT_auxiliaries

subroutine RGW_COT_wave_operator(useDavidson,tolerance,nAct,nAux,f,B,D,reference,rootWidth,groupDegenerate, &
                                energies,S,weights,condition,residual,info)

! Match the physical and auxiliary projections of the same joint roots.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  logical,intent(in) :: useDavidson,groupDegenerate
  integer,intent(in) :: nAct,nAux
  double precision,intent(in) :: tolerance,f(nAct,nAct),B(nAct,nAux),D(nAux),reference(nAct),rootWidth
  double precision,intent(out) :: energies(nAct),S(nAux,nAct),weights(nAct),condition,residual
  integer,intent(out) :: info
  double precision,allocatable :: roots(:,:),physical(:,:),rhs(:,:),check(:,:),effective(:,:)
  double precision :: sigma(nAct),work(5*nAct),dummyU(1,1),dummyVT(1,1),bound
  integer :: nH,lapackInfo,mu,pivot(nAct)

  nH=nAct+nAux
  allocate(roots(nH,nAct),physical(nAct,nAct))
  call RGW_COT_roots(useDavidson,tolerance,nAct,nAux,f,B,D,reference,rootWidth,groupDegenerate,energies,roots,info)
  if(info /= 0) return

  physical=roots(1:nAct,:)
  call dgesvd('N','N',nAct,nAct,physical,nAct,sigma,dummyU,1,dummyVT,1,work,size(work),lapackInfo)
  info=3
  if(lapackInfo /= 0 .or. .not.all(ieee_is_finite(sigma))) return
  info=4
  if(sigma(nAct) < 1d-10) return
  condition=sigma(1)/sigma(nAct)
  if(condition > 1d10) return

  ! Solve R_P^T S^T = R_Q^T without explicitly inverting R_P.
  physical=transpose(roots(1:nAct,:))
  allocate(rhs(nAct,nAux))
  rhs=transpose(roots(nAct+1:nH,:))
  weights=sum(roots(1:nAct,:)**2,dim=1)
  deallocate(roots)
  call dgesv(nAct,nAux,physical,nAct,pivot,rhs,nAct,lapackInfo)
  info=3
  if(lapackInfo /= 0 .or. .not.all(ieee_is_finite(rhs))) return
  S=transpose(rhs)
  deallocate(rhs)

  effective=f+matmul(B,S)
  check=transpose(B)-matmul(S,effective)
  do mu=1,nAux
    check(mu,:)=check(mu,:)+D(mu)*S(mu,:)
  end do
  residual=maxval(abs(check))
  bound=1d-7
  if(useDavidson) bound=bound+sqrt(dble(nAct))*tolerance/sigma(nAct)**2
  info=5
  if(.not.ieee_is_finite(residual) .or. residual > bound) return
  info=0
end subroutine RGW_COT_wave_operator
