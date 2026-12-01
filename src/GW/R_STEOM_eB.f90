subroutine R_STEOM_eB(TDA_W,TDA,singlet,triplet,Davidson,nRoots,tolerance,nOrb,nC,nO,nV,nR,nS,eHF,ERI, &
                      model,chargedDavidson,chargedTolerance,minQPWeight)

! Restricted neutral response built from the joint one-shot GW wave operator.

  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  include 'parameters.h'

  logical,intent(in) :: TDA_W,TDA,singlet,triplet,Davidson,chargedDavidson
  integer,intent(in) :: model,nRoots,nOrb,nC,nO,nV,nR,nS
  double precision,intent(in) :: tolerance,chargedTolerance,minQPWeight,eHF(nOrb),ERI(nOrb,nOrb,nOrb,nOrb)

  integer :: nAct,nOcc,nVir,i,j,a,b,ia,jb,fullSize,spin
  integer,allocatable :: keptPairs(:)
  double precision :: ec
  double precision,allocatable :: aph(:,:),bph(:,:),singletShift(:,:),om(:),xpY(:,:),xmY(:,:),rho(:,:,:)
  double precision,allocatable :: energies(:),graph(:,:),couplings(:,:,:,:),dressing(:,:)

  logical :: jojo

  jojo=model==2
  write(*,'(/,2A)') 'STEOM-eB model = ',trim(merge('jojo ','osCOT',jojo))
  write(*,'(A,L1,A,L1)') '  TDA response: ',TDA,'   TDA screening: ',TDA_W
  if(nS == 0) then
    write(*,'(A)') '  No active electron-hole pairs.'
    return
  end if

  nAct=nOrb-nC-nR
  nOcc=nO-nC
  nVir=nAct-nOcc
  if(jojo) then
    write(*,'(A,I0,A,I0,A,I0,A,I0)') '  jojo active orbitals ',nC+1,'-',nOrb-nR,', occupied = ',nOcc, &
                                     ', virtual = ',nAct-nOcc
  end if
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
  call joint_COT_amplitudes(graph)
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
    call phRLR_B(1,.false.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,bph)
  end if
  if(.not.TDA) then
    if(singlet) couplings(:,:,1,1)=bph
    if(triplet) call phRLR_B(2,.false.,nOrb,nC,nO,nV,nR,nS,1d0,ERI,couplings(:,:,1,2))
    if(singlet) couplings(:,:,2,1)=couplings(:,:,1,1)
    if(triplet) couplings(:,:,2,2)=couplings(:,:,1,2)
  end if

  allocate(dressing(nAct,nAct))
  dressing=0d0
  if(jojo) then
    call assemble_jojo_singles(dressing)
  else
    call assemble_COT_singles(dressing)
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
  deallocate(graph,rho,bph)
  if(allocated(keptPairs)) then
    aph=aph(keptPairs,keptPairs)
    if(singlet) singletShift=singletShift(keptPairs,keptPairs)
    if(.not.TDA) couplings=couplings(keptPairs,keptPairs,:,:)
  end if
  do spin=2,1,-1
    if(spin==1 .and. .not.singlet) cycle
    if(spin==2 .and. .not.triplet) cycle
    if(spin==1) aph=aph+singletShift
    call STEOM_eB_spectrum(spin,TDA,Davidson,size(aph,1),nRoots,tolerance,aph,couplings(:,:,:,spin))
  end do

contains

  subroutine joint_COT_amplitudes(graph)
    double precision,allocatable,intent(out) :: graph(:,:)
    double precision,allocatable :: fock(:,:),B(:,:),D(:),poles(:),weights(:)
    double precision :: condition,residual,crossFromHoles,crossFromParticles
    integer :: nAux,info,q,first,last
    integer(int64) :: nH

    nH=int(nAct,int64)*(int(nS,int64)+1)
    if(nH > huge(nAux)) error stop 'STEOM-eB joint GW supermatrix exceeds the integer range'
    if(.not.chargedDavidson .and. nH > 4000) error stop 'Enable COT Davidson for joint GW dimensions above 4000'
    nAux=int(nH)-nAct
    allocate(fock(nAct,nAct),B(nAct,nAux),D(nAux),graph(nAux,nAct),poles(nAct),weights(nAct))
    fock=0d0
    do q=1,nAct
      fock(q,q)=energies(q)
    end do
    call RGW_COT_auxiliaries(nOrb,nAct,nC,nOcc,nS,eHF,om,rho,B,D)
    call RGW_COT_wave_operator(chargedDavidson,chargedTolerance,nAct,nAux,fock,B,D,energies,0d0, &
                              poles,graph,weights,condition,residual,info)
    if(info /= 0) then
      write(*,'(A,I0)') 'STEOM-eB joint osCOT wave operator failed with info = ',info
      error stop 'Cannot construct joint osCOT amplitudes for STEOM-eB'
    end if
    write(*,'(A)') '  Joint osCOT roots:     orbital       energy (Eh)        QP weight'
    do q=1,nAct
      write(*,'(22X,I9,2F17.8)') nC+q,poles(q),weights(q)
    end do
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
    first=nOcc*nS+1
    last=nOcc*nS
    crossFromHoles=norm2(graph(first:nAux,1:nOcc))
    crossFromParticles=norm2(graph(1:last,nOcc+1:nAct))
    write(*,'(A,ES12.4)') '  Joint osCOT Bloch residual (Eh) = ',residual
    write(*,'(A,2ES12.4)') '  Joint osCOT cross-block norms (hole, particle) = ',crossFromHoles,crossFromParticles
  end subroutine joint_COT_amplitudes

  subroutine assemble_jojo_singles(dressing)
    double precision,intent(inout) :: dressing(nAct,nAct)
    double precision :: Vmode(nAct,nAct),amplitudes(nAct,nAct)
    integer :: mode

    ! Add Eqs. (29) and (30) to the bare electronic response. The one-body
    ! contraction g*s is explicit, so the two-body contribution uses only
    ! the reference-normal-ordered product of g and (P_vir-P_occ)*s.
    do mode=1,nS
      Vmode=sqrt(2d0)*rho(nC+1:nOrb-nR,nC+1:nOrb-nR,mode)
      if(.not.all(ieee_is_finite(Vmode))) error stop 'Nonfinite STEOM-eB mode couplings'
      amplitudes=graph(mode::nS,:)
      call dgemm('N','N',nAct,nAct,nAct,1d0,Vmode,nAct,amplitudes,nAct,1d0,dressing,nAct)
      amplitudes(1:nOcc,:)=-amplitudes(1:nOcc,:)
      call add_one_body_product(Vmode,amplitudes,1d0)
    end do
  end subroutine assemble_jojo_singles

  subroutine assemble_COT_singles(dressing)
    double precision,intent(inout) :: dressing(nAct,nAct)
    double precision,allocatable :: Vmode(:,:),creation(:,:),annihilation(:,:),commutator(:,:)
    double precision,allocatable :: rightMixed(:),leftMixed(:),bareCoupling(:)
    double precision :: forwardNorm,reverseNorm
    integer :: mode,i,a,ia,p,q,mu,nMixed

    allocate(Vmode(nAct,nAct),creation(nAct,nAct))
    allocate(annihilation(nAct,nAct),commutator(nAct,nAct))
    nMixed=merge(nS,0,singlet)
    allocate(rightMixed(nMixed),leftMixed(nMixed),bareCoupling(nMixed))
    forwardNorm=0d0
    reverseNorm=0d0
    do mode=1,nS
      Vmode=sqrt(2d0)*rho(nC+1:nOrb-nR,nC+1:nOrb-nR,mode)
      if(.not.all(ieee_is_finite(Vmode))) error stop 'Nonfinite STEOM-eB mode couplings'

      creation=0d0
      ! Embed all four graph blocks as the coefficients of a one-boson
      ! generator. Leave the unprescribed neutral conversion blocks zero.
      annihilation=0d0
      do q=1,nOcc
        mu=(q-1)*nS+mode
        creation(1:nOcc,q)=-graph(mu,1:nOcc)
        annihilation(q,:)=graph(mu,:)
      end do
      do p=nOcc+1,nAct
        mu=(p-1)*nS+mode
        creation(p,:)=graph(mu,:)
        annihilation(nOcc+1:nAct,p)=-graph(mu,nOcc+1:nAct)
      end do
      do q=1,nAct
        commutator(:,q)=Vmode(:,q)+(om(mode)+energies-energies(q))*creation(:,q)
      end do
      ! The zero-boson correction is E(V) E(A) - E(B) E(C),
      ! with A and B the creation and annihilation amplitudes and
      ! C = V + [F,A] + Omega*A. Keep terms through degree two in V and K.
      call add_one_body_product(annihilation,commutator,-1d0,dressing)
      if(singlet) then
        do i=1,nOcc
          do a=nOcc+1,nAct
            ia=(i-1)*nVir+a-nOcc
            rightMixed(ia)=creation(a,i)
            leftMixed(ia)=annihilation(i,a)
            bareCoupling(ia)=Vmode(i,a)
          end do
        end do
        ! [W_N,K] contracts the mixed amplitudes with the bare singlet
        ! TDHF B block. The pure bosons are outside the final singles space.
        rightMixed=bareCoupling+matmul(bph,rightMixed)
        leftMixed=bareCoupling-matmul(bph,leftMixed)
        if(allocated(keptPairs)) then
          forwardNorm=hypot(forwardNorm,norm2(rightMixed(keptPairs)))
          reverseNorm=hypot(reverseNorm,norm2(leftMixed(keptPairs)))
        else
          forwardNorm=hypot(forwardNorm,norm2(rightMixed))
          reverseNorm=hypot(reverseNorm,norm2(leftMixed))
        end if
      end if
      call add_one_body_product(Vmode,creation,1d0,dressing)
    end do

    if(nMixed > 0) write(*,'(A,2ES12.4)') &
      '  Singlet singles/pure-boson coupling norms (forward, reverse, Eh) = ', &
      sqrt(2d0)*forwardNorm,sqrt(2d0)*reverseNorm

  end subroutine assemble_COT_singles

  subroutine add_one_body_product(X,Y,scale,dressing)
    double precision,intent(in) :: X(nAct,nAct),Y(nAct,nAct),scale
    double precision,intent(inout),optional :: dressing(nAct,nAct)
    integer :: jb,j,b,ia,i,a

    ! The two-body part is reference-normal-ordered. For a full product
    ! of one-body operators, also accumulate its one-body contraction.
    if(present(dressing)) then
      call dgemm('N','N',nAct,nAct,nVir,scale,X(1,nOcc+1),nAct,Y(nOcc+1,1),nAct,1d0,dressing,nAct)
      call dgemm('N','N',nAct,nAct,nOcc,-scale,Y,nAct,X,nAct,1d0,dressing,nAct)
    end if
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
