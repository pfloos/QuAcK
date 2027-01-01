subroutine R_STEOM_eB(TDA_W,TDA,singlet,triplet,Davidson,nRoots,tolerance,nOrb,nC,nO,nV,nR,nS,eHF,ERI, &
                      model,chargedMethod,chargedDavidson,chargedTolerance,chargedFlow,minQPWeight, &
                      generator,linear1b,order1b,order2b,transformWN,conversionRoots,maxAmpIter,ampTol,ampDIIS,feedback)

! Restricted neutral response built from GW, static SRG-qsGW, or dressed IP/EA sectors.

  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  include 'parameters.h'

  logical,intent(in) :: TDA_W,TDA,singlet,triplet,Davidson,chargedDavidson,transformWN
  integer,intent(in) :: model,chargedMethod,nRoots,nOrb,nC,nO,nV,nR,nS,generator,linear1b,order1b,order2b,conversionRoots
  double precision,intent(in) :: tolerance,chargedTolerance,chargedFlow,minQPWeight,eHF(nOrb),ERI(nOrb,nOrb,nOrb,nOrb)

  integer,intent(in) :: maxAmpIter,ampDIIS
  double precision,intent(in) :: ampTol
  logical,intent(in) :: feedback

  integer :: nAct,nOcc,nVir,i,j,a,b,ia,jb,fullSize,spin
  integer,allocatable :: keptPairs(:)
  double precision :: ec
  double precision,allocatable :: aph(:,:),bph(:,:),singletShift(:,:),om(:),xpY(:,:),xmY(:,:),rho(:,:,:)
  double precision,allocatable :: energies(:),graph(:,:),couplings(:,:,:,:),dressing(:,:)
  double precision,allocatable :: chargedCorrection(:,:),scalar(:),modelPoles(:),modelWeights(:)

  double precision,allocatable :: vertex(:,:,:),creationOnly(:,:,:)
  logical :: convert,transformKernel,iterative
  convert=generator>=3
  transformKernel=transformWN .and. max(order1b,order2b)==2
  write(*,'(/,A,I0)') 'STEOM-eB model = ',model
  if(model<5) write(*,'(A,I0)') '  STEOM-eB charged method = ',chargedMethod
  if(model==4) then
    write(*,'(A)') '  Creation-only STEOM-eB with nonlinear neutral amplitudes and bare W_N'
  else if(model==6) then
    write(*,'(A,L1)') '  STEOM-eB electronic and bosonic singles, mixed doubles, dressed IP/EA Davidson = ',chargedDavidson
    write(*,'(A)') '  Forward response (triangular excitation problem)'
  else if(model==5) then
    write(*,'(A,L1)') '  Electronic singles and quasi-boson doubles, bare W_N, dressed IP/EA Davidson = ',chargedDavidson
  else
    write(*,'(A,I0,A,I0,A,2(I0,1X),A,L1)') '  Generator: ',generator, &
      '  Linear 1-body: ',linear1b,'  1-/2-body orders: ',order1b,order2b,' Transform W_N: ',transformWN
  end if
  write(*,'(A,L1,A,L1)') '  TDA response: ',TDA,'   TDA screening: ',TDA_W
  if(nS == 0) then
    write(*,'(A)') '  No active electron-hole pairs.'
    return
  end if

  nAct=nOrb-nC-nR
  nOcc=nO-nC
  nVir=nAct-nOcc
  write(*,'(A,I0,A,I0,A,I0,A,I0)') '  Active orbitals ',nC+1,'-',nOrb-nR,', occupied = ',nOcc,', virtual = ',nVir
  energies=eHF(nC+1:nOrb-nR)

  allocate(aph(nS,nS),bph(nS,nS),om(nS),xpY(nS,nS),xmY(nS,nS))
  call phRLR_A(1,.true.,nOrb,nC,nO,nV,nR,nS,1d0,eHF,ERI,aph)
  call phRLR_B(1,.true.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,bph)
  call phRLR(TDA_W,nS,aph,bph,ec,om,xpY,xmY)
  if(.not.all(ieee_is_finite(om)) .or. any(om <= 0d0) .or. .not.all(ieee_is_finite(xpY))) &
    error stop 'STEOM-eB requires finite, positive screening modes'

  allocate(rho(nOrb,nOrb,nS))
  call RGW_excitation_density(nOrb,nC,nO,nR,nS,ERI,xpY,rho)
  deallocate(xpY,xmY)
  if(model>=5) then
    allocate(vertex(nAct,nAct,nS),creationOnly(nAct,nAct,nS),scalar(nS),modelPoles(nAct),modelWeights(nAct))
    vertex=sqrt(2d0)*rho(nC+1:nOrb-nR,nC+1:nOrb-nR,:)
    ! CIS interaction only. The orbital gaps are already in the amplitude denominators.
    if(model==6) call phRLR_A(1,.false.,nOrb,nC,nO,nV,nR,nS,1d0,0d0*eHF,ERI,aph)
    allocate(chargedCorrection(nAct,nAct))
    call STEOM_eB_dressed(nAct,nOcc,nS,energies,om,vertex,maxAmpIter,ampTol,ampDIIS,chargedDavidson, &
                         chargedTolerance,creationOnly,scalar,modelPoles,modelWeights, &
                         model==6,aph,chargedCorrection,minQPWeight)
    write(*,'(A)') '  Dressed IP/EA roots:   orbital       energy (Eh)   primary weight'
    call report_charged(modelPoles,modelWeights)
  else
    call charged_amplitudes(graph)
  end if
  if(allocated(keptPairs)) then
    if(size(keptPairs)==0) return
  end if
  allocate(singletShift(merge(nS,0,singlet),merge(nS,0,singlet)))
  fullSize=merge(0,nS,TDA)
  allocate(couplings(fullSize,fullSize,2,2))
  couplings=0d0
  call phRLR_A(2,.false.,nOrb,nC,nO,nV,nR,nS,1d0,eHF,ERI,aph)
  if(singlet) then
    call phRLR_B(1,.true.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,singletShift)
  end if
  if(singlet.or.convert) call phRLR_B(1,.false.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,bph)
  if(.not.TDA) then
    if(singlet) couplings(:,:,1,1)=bph
    if(triplet) call phRLR_B(2,.false.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,couplings(:,:,1,2))
    if(singlet) couplings(:,:,2,1)=couplings(:,:,1,1)
    if(triplet) couplings(:,:,2,2)=couplings(:,:,1,2)
  end if

  allocate(dressing(nAct,nAct))
  dressing=0d0
  if(allocated(chargedCorrection)) dressing=chargedCorrection
  iterative=model>=4.and.TDA.and.Davidson
  if(model==4) then
    allocate(vertex(nAct,nAct,nS),creationOnly(nAct,nAct,nS))
    vertex=sqrt(2d0)*rho(nC+1:nOrb-nR,nC+1:nOrb-nR,:)
    call STEOM_eB_amplitudes(nAct,nOcc,nS,energies,om,vertex,graph,maxAmpIter,ampTol,ampDIIS,feedback,creationOnly)
  end if
  if(model>=4) then
    do i=1,nS
      if(model>=5) dressing=dressing+scalar(i)*creationOnly(:,:,i)
      call add_one_body_product(vertex(:,:,i),creationOnly(:,:,i),1d0,model>=5.or.chargedMethod==1,.not.iterative)
    end do
  else
    call assemble_singles()
  end if
  do jb=1,nS
    j=(jb-1)/nVir+1
    b=mod(jb-1,nVir)+nOcc+1
    do ia=1,nS
      i=(ia-1)/nVir+1
      a=mod(ia-1,nVir)+nOcc+1
      if(i == j) aph(ia,jb)=aph(ia,jb)+dressing(a,b)
      if(a == b) aph(ia,jb)=aph(ia,jb)-dressing(j,i)
    end do
  end do
  if(allocated(graph)) deallocate(graph)
  deallocate(rho,bph)
  if(allocated(keptPairs)) then
    aph=aph(keptPairs,keptPairs)
    if(singlet) singletShift=singletShift(keptPairs,keptPairs)
    if(.not.TDA) couplings=couplings(keptPairs,keptPairs,:,:)
  end if
  do spin=2,1,-1
    if(spin==1 .and. .not.singlet) cycle
    if(spin==2 .and. .not.triplet) cycle
    if(spin==1) aph=aph+singletShift
    if(model==6) write(*,'(A,I1)') 'STEOM multiplicity ',2*spin-1
    if(iterative) then
      call creation_spectrum()
    else
      call STEOM_eB_spectrum(spin,TDA,Davidson,size(aph,1),nRoots,tolerance,aph,couplings(:,:,:,spin))
    end if
  end do

contains

  subroutine creation_spectrum()
    ! aph already contains the bare kernel and dressed one-body terms.
    ! Contract the induced kernel on demand for the TDA Davidson solver.
    integer :: dim,count,k,pair,occ,vir,it,info
    double precision :: residual
    double precision,allocatable :: diagonal(:),roots(:),matrix(:,:),unit(:)
    character(7) :: manifold

    dim=size(aph,1)
    count=min(dim,nRoots)
    allocate(diagonal(dim),roots(count))
    manifold=merge('singlet','triplet',spin==1)
    do k=1,dim
      pair=k
      if(allocated(keptPairs)) pair=keptPairs(k)
      occ=1+(pair-1)/nVir
      vir=nOcc+1+mod(pair-1,nVir)
      diagonal(k)=aph(k,k)-dot_product(vertex(vir,vir,:),creationOnly(occ,occ,:)) &
                          -dot_product(creationOnly(vir,vir,:),vertex(occ,occ,:))
      if(spin==1) diagonal(k)=diagonal(k)+2d0*dot_product(creationOnly(vir,occ,:),vertex(occ,vir,:))
    end do
    call STEOM_eB_davidson(.true.,dim,count,tolerance,diagonal,apply_creation,couplings(:,:,:,spin),roots,it,residual,info)
    if(info==0) then
      write(*,'(3A,I0,A,I0,A,ES12.4)') 'STEOM-eB Davidson (',manifold,'): ',count,' roots, iterations = ',it, &
                                        ', max residual = ',residual
      call print_excitation_energies('STEOM-eB',manifold,count,roots)
    else
      write(*,'(3A)') 'STEOM-eB Davidson (',manifold,'): switching to dense diagonalization'
      allocate(matrix(dim,dim),unit(dim))
      unit=0d0
      do k=1,dim
        unit(k)=1d0
        call apply_creation(unit,matrix(:,k),.false.)
        unit(k)=0d0
      end do
      call STEOM_eB_spectrum(spin,.true.,.false.,dim,count,tolerance,matrix,couplings(:,:,:,spin))
    end if
  end subroutine creation_spectrum

  subroutine apply_creation(x,y,transposed)
    double precision,intent(in) :: x(size(aph,1))
    double precision,intent(out) :: y(size(aph,1))
    logical,intent(in) :: transposed
    double precision :: trial(nS),r(nVir,nOcc),sigma(nVir,nOcc),projection
    integer :: mode,v

    if(transposed) error stop 'STEOM-eB creation-only product requires forward TDA'
    v=nOcc+1
    if(allocated(keptPairs)) then
      trial=0d0
      trial(keptPairs)=x
    else
      trial=x
    end if
    r=reshape(trial,shape(r))
    sigma=0d0
    do mode=1,nS
      sigma=sigma-matmul(vertex(v:,v:,mode),matmul(r,creationOnly(:nOcc,:nOcc,mode))) &
                 -matmul(creationOnly(v:,v:,mode),matmul(r,vertex(:nOcc,:nOcc,mode)))
      if(spin==1) then
        projection=sum(transpose(vertex(:nOcc,v:,mode))*r)
        sigma=sigma+2d0*projection*creationOnly(v:,:nOcc,mode)
      end if
    end do
    trial=reshape(sigma,[nS])
    y=matmul(aph,x)
    if(allocated(keptPairs)) then
      y=y+trial(keptPairs)
    else
      y=y+trial
    end if
  end subroutine apply_creation

  subroutine charged_amplitudes(graph)
    double precision,allocatable,intent(out) :: graph(:,:)
    double precision,allocatable :: fock(:,:),B(:,:),D(:),poles(:),weights(:)
    double precision :: condition,residual,crossFromHoles,crossFromParticles
    integer :: nAux,info,q,first,last
    integer(int64) :: nH

    nH=int(nAct,int64)*(int(nS,int64)+1)
    if(nH > huge(nAux)) error stop 'STEOM-eB GW auxiliary space exceeds the integer range'
    if(chargedMethod==1.and..not.chargedDavidson.and.nH>4000) &
      error stop 'Enable COT Davidson for joint GW dimensions above 4000'
    nAux=int(nH)-nAct
    allocate(fock(nAct,nAct),B(nAct,nAux),D(nAux),graph(nAux,nAct),poles(nAct),weights(nAct))
    fock=0d0
    do q=1,nAct
      fock(q,q)=energies(q)
    end do
    call RGW_COT_auxiliaries(nOrb,nAct,nC,nOcc,nS,eHF,om,rho,B,D)
    if(chargedMethod==2) then
      call static_qsGW_amplitudes(nAux,fock,B,D,graph,poles,weights)
      write(*,'(A)') '  Static SRG-qsGW roots: orbital       energy (Eh)        QP weight'
    else
      call RGW_COT_wave_operator(chargedDavidson,chargedTolerance,nAct,nAux,fock,B,D,energies,0d0,model==4, &
                                poles,graph,weights,condition,residual,info)
      if(info /= 0) then
        write(*,'(A,I0)') 'STEOM-eB joint GW wave operator failed with info = ',info
        error stop 'Cannot construct joint GW amplitudes for STEOM-eB'
      end if
      write(*,'(A,ES12.4)') '  Joint GW Bloch residual (Eh) = ',residual
      write(*,'(A)') '  Joint GW roots:        orbital       energy (Eh)        QP weight'
    end if
    call report_charged(poles,weights)
    first=nOcc*nS+1
    last=nOcc*nS
    crossFromHoles=norm2(graph(first:nAux,1:nOcc))
    crossFromParticles=norm2(graph(1:last,nOcc+1:nAct))
    write(*,'(A,2ES12.4)') '  GW cross-block norms (hole, particle) = ',crossFromHoles,crossFromParticles
  end subroutine charged_amplitudes

  subroutine report_charged(poles,weights)
    double precision,intent(in) :: poles(nAct),weights(nAct)
    integer :: q
    do q=1,nAct
      write(*,'(22X,I9,2F17.8)') nC+q,poles(q),weights(q)
    end do
    ! Model 6 selects charged columns before normalization, retaining all singles.
    if(model==6) then
      write(*,'(A,F7.3,A,I0)') '  Charged weight cutoff = ',minQPWeight,', neutral singles = ',nS
      return
    end if
    if(minQPWeight > 0d0) then
      block
        logical :: keep(nS)
        integer :: pair,hole,particle,nVir
        nVir=nAct-nOcc
        do pair=1,nS
          hole=(pair-1)/nVir+1
          particle=nOcc+mod(pair-1,nVir)+1
          keep(pair)=min(weights(hole),weights(particle)) >= minQPWeight
        end do
        keptPairs=pack([(pair,pair=1,nS)],keep)
        write(*,'(A,F9.6,A,I0,A,I0)') '  Minimum QP weight = ',minQPWeight, &
          ', retained electron-hole pairs = ',size(keptPairs),' / ',nS
        do q=1,nAct
          if(weights(q) < minQPWeight) write(*,'(A,I0,A,F10.7)') '    Excluded orbital ',q+nC,', QP weight = ',weights(q)
        end do
      end block
    end if
  end subroutine report_charged

  subroutine static_qsGW_amplitudes(nAux,fock,B,D,graph,poles,weights)
    integer,intent(in) :: nAux
    double precision,intent(in) :: fock(nAct,nAct),B(nAct,nAux),D(nAux)
    double precision,intent(out) :: graph(nAux,nAct),poles(nAct),weights(nAct)
    double precision,allocatable :: projected(:,:),vectors(:,:),sigma(:,:),lift(:,:)
    double precision :: fullSigma(nOrb,nOrb),zGW(nOrb),ecGM,delta
    double precision,external :: RGW_SRG_factor
    double precision :: roots(nAct),norms(nAct),work(max(1,3*nAct-1))
    integer :: q,mu,info,picked(nAct)

    call RGW_SRG_self_energy(chargedFlow,nOrb,nOrb,nC,nO,nV,nR,nS,eHF,om,rho,ecGM,fullSigma,zGW)
    sigma=fullSigma(nC+1:nOrb-nR,nC+1:nOrb-nR)
    sigma=0.5d0*(sigma+transpose(sigma))
    if(.not.all(ieee_is_finite(sigma))) error stop 'Nonfinite static qsGW self-energy in STEOM-eB'
    vectors=fock+sigma
    call dsyev('V','U',nAct,vectors,nAct,roots,work,size(work),info)
    if(info/=0.or..not.all(ieee_is_finite(roots))) error stop 'Static qsGW diagonalization failed in STEOM-eB'

    ! Lift each static quasiparticle using the diagonal SRG kernel at its own pole.
    lift=matmul(transpose(B),vectors)
    do q=1,nAct
      do mu=1,nAux
        delta=roots(q)-D(mu)
        lift(mu,q)=lift(mu,q)*2d0*delta*RGW_SRG_factor(chargedFlow,2d0*delta**2)
      end do
      norms(q)=1d0/hypot(1d0,norm2(lift(:,q)))**2
    end do
    projected=transpose(vectors)**2
    do q=1,nAct
      projected(:,q)=projected(:,q)*norms
    end do
    call RGW_assign_charged_roots(nAct,nAct,projected,picked)
    poles=roots(picked)
    weights=norms(picked)
    call dgemm('N','T',nAux,nAct,nAct,1d0,lift,nAux,vectors,nAct,0d0,graph,nAux)
    if(.not.all(ieee_is_finite(graph))) error stop 'Nonfinite static qsGW wave operator in STEOM-eB'

    ! Model 4 uses the static potential for the entire one-body shift.
    ! Models 1-3 replace the common B*graph term and retain their corrections.
    if(model==4) then
      chargedCorrection=sigma
    else
      chargedCorrection=sigma-matmul(B,graph)
    end if
    write(*,'(A,I0,A,ES12.4)') '  Static SRG-qsGW physical dimension: ',nAct,', SRG flow: ',chargedFlow
  end subroutine static_qsGW_amplitudes

  subroutine assemble_singles()
    double precision,allocatable :: Vmode(:,:),amplitudes(:,:),creation(:,:),annihilation(:,:),commutator(:,:)
    double precision,allocatable :: basis(:,:),gaps(:),activeERI(:,:,:,:),deltaERI(:,:,:,:),hx(:,:)
    double precision,allocatable :: rightMixed(:),leftMixed(:),bareCoupling(:),x(:),y(:)
    double precision :: forwardNorm,reverseNorm,minGap,maxAmplitude
    integer :: mode,i,a,ia,q,nMixed,nTwo

    allocate(Vmode(nAct,nAct),amplitudes(nAct,nAct),creation(nAct,nAct),annihilation(nAct,nAct),commutator(nAct,nAct))
    if(convert) then
      call conversion_basis(basis,gaps)
    else
      allocate(basis(nS,0),gaps(0))
    end if
    nMixed=merge(nS,0,singlet.or.convert)
    allocate(rightMixed(nMixed),leftMixed(nMixed),bareCoupling(nMixed),x(nMixed),y(nMixed))
    forwardNorm=0d0
    reverseNorm=0d0
    minGap=huge(1d0)
    maxAmplitude=0d0
    if(transformKernel) then
      activeERI=ERI(nC+1:nOrb-nR,nC+1:nOrb-nR,nC+1:nOrb-nR,nC+1:nOrb-nR)
      allocate(hx(nAct,nAct))
      nTwo=merge(nAct,0,order2b==2)
      allocate(deltaERI(nTwo,nTwo,nTwo,nTwo))
      deltaERI=0d0
      call STEOM_eB_hartree_exchange(nAct,nOcc,activeERI,hx)
    end if

    do mode=1,nS
      Vmode=sqrt(2d0)*rho(nC+1:nOrb-nR,nC+1:nOrb-nR,mode)
      if(.not.all(ieee_is_finite(Vmode))) error stop 'Nonfinite STEOM-eB mode couplings'
      amplitudes=graph(mode::nS,:)
      creation=0d0
      annihilation=0d0
      creation(nOcc+1:nAct,:)=amplitudes(nOcc+1:nAct,:)
      annihilation(1:nOcc,:)=amplitudes(1:nOcc,:)
      if(mod(generator,2)==0) then
        creation(1:nOcc,1:nOcc)=-transpose(amplitudes(1:nOcc,1:nOcc))
        annihilation(nOcc+1:nAct,nOcc+1:nAct)=-transpose(amplitudes(nOcc+1:nAct,nOcc+1:nAct))
      end if

      if(nMixed>0) then
        do i=1,nOcc
          do a=nOcc+1,nAct
            ia=(i-1)*nVir+a-nOcc
            rightMixed(ia)=creation(a,i)
            leftMixed(ia)=annihilation(i,a)
            bareCoupling(ia)=Vmode(i,a)
          end do
        end do
        rightMixed=bareCoupling+matmul(bph,rightMixed)
        leftMixed=bareCoupling-matmul(bph,leftMixed)
        if(convert) then
          call solve_conversion(mode,basis,gaps,rightMixed,leftMixed,x,y,minGap,maxAmplitude)
          do i=1,nOcc
            do a=nOcc+1,nAct
              ia=(i-1)*nVir+a-nOcc
              creation(i,a)=x(ia)
              annihilation(a,i)=y(ia)
            end do
          end do
        end if
        if(allocated(keptPairs)) then
          forwardNorm=hypot(forwardNorm,norm2(rightMixed(keptPairs)))
          reverseNorm=hypot(reverseNorm,norm2(leftMixed(keptPairs)))
        else
          forwardNorm=hypot(forwardNorm,norm2(rightMixed))
          reverseNorm=hypot(reverseNorm,norm2(leftMixed))
        end if
      end if

      ! P_0[V,S]P_0 = E(g) E(A) - E(B) E(g). In the Eq. (29) convention
      ! replace just its one-body Wick contractions by g*s.
      if(linear1b==1) call dgemm('N','N',nAct,nAct,nAct,1d0,Vmode,nAct,amplitudes,nAct,1d0,dressing,nAct)
      call add_one_body_product(Vmode,creation,1d0,linear1b==2,.true.)
      call add_one_body_product(annihilation,Vmode,-1d0,linear1b==2,.true.)

      if(max(order1b,order2b)==2) then
        do q=1,nAct
          commutator(:,q)=(om(mode)+energies-energies(q))*creation(:,q)
        end do
        call add_one_body_product(annihilation,commutator,-1d0,order1b==2,order2b==2)
      end if
      if(transformKernel) then
        call STEOM_eB_WN(nAct,nOcc,activeERI,hx,creation,annihilation,order1b,order2b,commutator,dressing,deltaERI)
        call add_one_body_product(annihilation,commutator,-1d0,order1b==2,order2b==2)
      end if
    end do

    if(transformKernel.and.order2b==2) call add_two_body_tensor(deltaERI)
    if(convert) then
      write(*,'(A,I0,A,ES12.4)') '  Neutral conversion targets: ',size(gaps),', maximum amplitude = ',maxAmplitude
      if(minGap<huge(1d0)) write(*,'(A,ES12.4)') '  Smallest coupled neutral conversion gap (Eh) = ',minGap
    end if
    if(nMixed>0) write(*,'(A,2ES12.4)') &
      '  Singlet singles/pure-boson coupling norms (forward, reverse, Eh) = ', &
      sqrt(2d0)*forwardNorm,sqrt(2d0)*reverseNorm
  end subroutine assemble_singles

  subroutine conversion_basis(basis,gaps)
    double precision,allocatable,intent(out) :: basis(:,:),gaps(:)
    double precision,allocatable :: cis(:,:),roots(:),work(:)
    integer :: nTarget,nPairs,info

    allocate(cis(nS,nS))
    if(singlet) then
      cis=aph+singletShift
    else
      call phRLR_A(1,.false.,nOrb,nC,nO,nV,nR,nS,1d0,eHF,ERI,cis)
    end if
    if(allocated(keptPairs)) cis=cis(keptPairs,keptPairs)
    nPairs=size(cis,1)
    nTarget=min(conversionRoots,nPairs)
    allocate(roots(nPairs),work(max(1,3*nPairs-1)),basis(nS,nTarget))
    call dsyev('V','U',nPairs,cis,nPairs,roots,work,size(work),info)
    if(info/=0.or..not.all(ieee_is_finite(roots))) error stop 'STEOM-eB conversion CIS diagonalization failed'
    gaps=roots(:nTarget)
    if(allocated(keptPairs)) then
      basis=0d0
      basis(keptPairs,:)=cis(:,:nTarget)
    else
      basis=cis(:,:nTarget)
    end if
  end subroutine conversion_basis

  subroutine solve_conversion(mode,basis,gaps,right,left,x,y,minGap,maxAmplitude)
    integer,intent(in) :: mode
    double precision,intent(in) :: basis(:,:),gaps(:)
    double precision,intent(inout) :: right(nS),left(nS),minGap,maxAmplitude
    double precision,intent(out) :: x(nS),y(nS)
    double precision :: r(size(gaps)),l(size(gaps)),gap,floor,projectionFloor
    integer :: root

    r=matmul(right,basis)
    l=matmul(left,basis)
    projectionFloor=100d0*epsilon(1d0)*max(1d0,norm2(right),norm2(left))
    do root=1,size(gaps)
      gap=om(mode)-gaps(root)
      floor=sqrt(epsilon(1d0))*max(1d0,abs(om(mode)),abs(gaps(root)))
      if(max(abs(r(root)),abs(l(root)))<=projectionFloor) then
        r(root)=0d0
        l(root)=0d0
        cycle
      end if
      if(abs(gap)<=floor) then
        write(*,'(A,I0,A,I0,A,ES12.4)') '  STEOM-eB conversion resonance, mode ',mode,', CIS root ',root,', gap (Eh) = ',gap
        error stop 'STEOM-eB neutral conversion requires a separated boson and CIS root'
      end if
      minGap=min(minGap,abs(gap))
      r(root)=-r(root)/gap
      l(root)=l(root)/gap
    end do
    x=matmul(basis,r)
    y=matmul(basis,l)
    maxAmplitude=max(maxAmplitude,maxval(abs(x)),maxval(abs(y)))
    ! The linear equations cancel these components of the original residual.
    right=right-matmul(basis,matmul(right,basis))
    left=left-matmul(basis,matmul(left,basis))
  end subroutine solve_conversion

  subroutine add_two_body_tensor(tensor)
    double precision,intent(in) :: tensor(nAct,nAct,nAct,nAct)
    integer :: ia,jb,i,j,a,b

    do jb=1,nS
      j=(jb-1)/nVir+1
      b=mod(jb-1,nVir)+nOcc+1
      do ia=1,nS
        i=(ia-1)/nVir+1
        a=mod(ia-1,nVir)+nOcc+1
        aph(ia,jb)=aph(ia,jb)-tensor(a,j,b,i)
        if(singlet) singletShift(ia,jb)=singletShift(ia,jb)+2d0*tensor(a,j,i,b)
        if(.not.TDA) then
          if(singlet) then
            couplings(ia,jb,1,1)=couplings(ia,jb,1,1)+2d0*tensor(a,b,i,j)-tensor(a,b,j,i)
            couplings(ia,jb,2,1)=couplings(ia,jb,2,1)+2d0*tensor(i,j,a,b)-tensor(i,j,b,a)
          end if
          if(triplet) then
            couplings(ia,jb,1,2)=couplings(ia,jb,1,2)-tensor(a,b,j,i)
            couplings(ia,jb,2,2)=couplings(ia,jb,2,2)-tensor(i,j,b,a)
          end if
        end if
      end do
    end do
  end subroutine add_two_body_tensor

  subroutine add_one_body_product(X,Y,scale,oneBody,twoBody)
    double precision,intent(in) :: X(nAct,nAct),Y(nAct,nAct),scale
    logical,intent(in) :: oneBody,twoBody
    integer :: jb,j,b,ia,i,a

    ! The two-body part is reference-normal-ordered. For a full product
    ! of one-body operators, also accumulate its one-body contraction.
    if(oneBody) then
      call dgemm('N','N',nAct,nAct,nVir,scale,X(1,nOcc+1),nAct,Y(nOcc+1,1),nAct,1d0,dressing,nAct)
      call dgemm('N','N',nAct,nAct,nOcc,-scale,Y,nAct,X,nAct,1d0,dressing,nAct)
    end if
    if(.not.twoBody) return
    !$omp parallel do default(none) shared(nS,nOcc,nVir,aph,singlet,triplet,TDA,couplings,singletShift,X,Y,scale) &
    !$omp private(jb,j,b,ia,i,a)
    do jb=1,nS
      j=(jb-1)/nVir+1
      b=mod(jb-1,nVir)+nOcc+1
      do ia=1,nS
        i=(ia-1)/nVir+1
        a=mod(ia-1,nVir)+nOcc+1
        aph(ia,jb)=aph(ia,jb)-scale*(X(a,b)*Y(j,i)+Y(a,b)*X(j,i))
        if(singlet) singletShift(ia,jb)=singletShift(ia,jb)+2d0*scale*(X(a,i)*Y(j,b)+Y(a,i)*X(j,b))
        if(.not.TDA) then
          ! Vacuum-to-double matrix elements of E(X) E(Y) in each direction.
          if(triplet) then
            couplings(ia,jb,1,2)=couplings(ia,jb,1,2)-scale*(X(a,j)*Y(b,i)+Y(a,j)*X(b,i))
            couplings(ia,jb,2,2)=couplings(ia,jb,2,2)-scale*(X(j,a)*Y(i,b)+Y(j,a)*X(i,b))
          end if
          if(singlet) then
            couplings(ia,jb,1,1)=couplings(ia,jb,1,1)+scale*(2*(X(a,i)*Y(b,j)+Y(a,i)*X(b,j))-X(a,j)*Y(b,i)-Y(a,j)*X(b,i))
            couplings(ia,jb,2,1)=couplings(ia,jb,2,1)+scale*(2*(X(i,a)*Y(j,b)+Y(i,a)*X(j,b))-X(j,a)*Y(i,b)-Y(j,a)*X(i,b))
          end if
        end if
      end do
    end do
    !$omp end parallel do
  end subroutine add_one_body_product

end subroutine R_STEOM_eB
