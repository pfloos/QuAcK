subroutine read_STEOM_eB_options(working_dir,TDA,singlet,triplet,Davidson,nRoots,tolerance,model,minQPWeight, &
                                  generator,linear1b,order1b,order2b,transformWN,conversionRoots,chargedMethod,chargedFlow, &
                                  maxAmpIter,ampTol,ampDIIS,feedback)

  use, intrinsic :: iso_fortran_env, only: iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  character(*),intent(in) :: working_dir
  logical,intent(out) :: TDA,singlet,triplet,Davidson,transformWN
  integer,intent(out) :: model,nRoots,generator,linear1b,order1b,order2b,conversionRoots,chargedMethod
  double precision,intent(out) :: tolerance,minQPWeight,chargedFlow
  integer,intent(out) :: maxAmpIter,ampDIIS
  double precision,intent(out) :: ampTol
  logical,intent(out) :: feedback
  character(512) :: line
  character(1) :: flags(4),extra,wnFlag
  integer :: unit,status,comment

  TDA=.false.
  singlet=.true.
  triplet=.true.
  Davidson=.false.
  nRoots=5
  tolerance=1d-8
  minQPWeight=0d0
  model=1
  chargedMethod=1
  chargedFlow=500d0
  maxAmpIter=100
  ampTol=1d-10
  ampDIIS=8
  feedback=.true.
  generator=0
  linear1b=0
  order1b=0
  order2b=0
  conversionRoots=0
  transformWN=.false.

  open(newunit=unit,file=trim(working_dir)//'/input/options',status='old',action='read',iostat=status)
  if(status /= 0) error stop 'Cannot open options for STEOM-eB'
  do
    read(unit,'(A)',iostat=status) line
    if(status == iostat_end) exit
    if(status /= 0) error stop 'Error reading STEOM-eB options'
    if(index(adjustl(line),'# STEOM-eB charged:') == 1) then
      read(unit,'(A)',iostat=status) line
      if(status /= 0) error stop 'Missing STEOM-eB charged method'
      read(line,*,iostat=status) chargedMethod
      if(status /= 0 .or. chargedMethod < 1 .or. chargedMethod > 2) &
        error stop 'Expected STEOM-eB charged method 1 (joint GW) or 2 (static SRG-qsGW)'
      read(line,*,iostat=status) chargedMethod,chargedFlow
      if(status /= 0 .and. status /= iostat_end) error stop 'Invalid STEOM-eB SRG flow'
      if(.not.ieee_is_finite(chargedFlow) .or. chargedFlow < 0d0) error stop 'Invalid STEOM-eB SRG flow'
      cycle
    end if
    if(index(adjustl(line),'# STEOM-eB amplitudes:') == 1) then
      read(unit,'(A)',iostat=status) line
      if(status/=0) error stop 'Missing STEOM-eB amplitude controls'
      read(line,*,iostat=status) maxAmpIter,ampTol,ampDIIS,feedback
      if(status/=0) error stop 'Expected STEOM-eB max_iter, threshold, DIIS and feedback'
      cycle
    end if
    if(index(adjustl(line),'# STEOM-eB:') /= 1) cycle

    read(unit,'(A)',iostat=status) line
    if(status /= 0) error stop 'Missing STEOM-eB option values'
    call read_neutral_row()
  end do
  close(unit)

  select case(model)
  case(1)
    generator=1
    linear1b=1
    order1b=1
    order2b=1
  case(2)
    generator=2
    linear1b=2
    order1b=2
    order2b=2
    transformWN=.true.
  case(3)
    if(generator<1 .or. generator>4) error stop 'STEOM-eB generator must be in [1,4]'
    if(linear1b<1 .or. linear1b>2) error stop 'STEOM-eB linear_1b must be 1 or 2'
    if(min(order1b,order2b)<1 .or. max(order1b,order2b)>2) error stop 'STEOM-eB operator orders must be 1 or 2'
    if(generator>=3 .and. conversionRoots<1) error stop 'STEOM-eB generators 3 and 4 require positive conversion_roots'
    if(generator<3 .and. conversionRoots/=0) error stop 'STEOM-eB conversion_roots applies to generators 3 and 4'
  case(4,5,6)
    if(model==6) TDA=.true.  ! The minimal Hamiltonian has a triangular response.
    if(maxAmpIter<1.or.ampDIIS<0.or..not.ieee_is_finite(ampTol).or.ampTol<=0d0) &
      error stop 'Invalid STEOM-eB amplitude solver controls'
  case default
    error stop 'Expected STEOM-eB model 1, 2, 3 (custom), 4, 5 or 6'
  end select
  if(.not.ieee_is_finite(minQPWeight) .or. minQPWeight < 0d0 .or. minQPWeight > 1d0) &
    error stop 'STEOM-eB minimum QP weight must be in [0,1]'
  if(nRoots <= 0 .or. .not.ieee_is_finite(tolerance) .or. tolerance <= 0d0) &
    error stop 'STEOM-eB Davidson requires a positive root count and finite positive threshold'
  if(.not.(singlet.or.triplet)) error stop 'STEOM-eB requires at least one spin manifold'

contains

  subroutine read_neutral_row()
    comment=index(line,'!')
    if(comment>0) line=line(:comment-1)
    flags=' '
    read(line,*,iostat=status) flags(1:3)
    if(status /= 0 .or. any(flags(1:3) /= 'T' .and. flags(1:3) /= 'F')) &
      error stop 'Expected T or F for STEOM-eB TDA, singlet and triplet'

    TDA=flags(1) == 'T'
    singlet=flags(2) == 'T'
    triplet=flags(3) == 'T'

    read(line,*,iostat=status) flags
    if(status == iostat_end) return
    if(status /= 0 .or. (flags(4) /= 'T' .and. flags(4) /= 'F')) &
      error stop 'Expected T or F for STEOM-eB Davidson'
    Davidson=flags(4) == 'T'
    read(line,*,iostat=status) flags,nRoots,tolerance
    if(status /= 0) error stop 'Expected STEOM-eB Davidson root count and threshold'
    read(line,*,iostat=status) flags,nRoots,tolerance,model
    if(status /= 0 .and. status /= iostat_end) error stop 'Expected STEOM-eB model 1, 2, 3 (custom), 4, 5 or 6'
    if(status == iostat_end .and. model/=3) return
    ! Explicit zero requests the unfiltered charged transformation.
    if(model==6) minQPWeight=0.5d0
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight
    if(status /= 0 .and. status /= iostat_end) error stop 'Invalid STEOM-eB minimum QP weight'
    ! Only model 3 reads the generator and kernel fields.
    if(model/=3) return

    wnFlag=' '
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,generator,linear1b,order1b,order2b,wnFlag
    if(status/=0) error stop 'STEOM-eB custom fields require generator, linear_1b, order_1b, order_2b, and transform_WN'
    if(wnFlag/='T' .and. wnFlag/='F') error stop 'Expected T or F for STEOM-eB transform_WN'
    transformWN=wnFlag=='T'
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,generator,linear1b,order1b,order2b,wnFlag, &
                              conversionRoots
    if(status/=0 .and. status/=iostat_end) error stop 'Invalid STEOM-eB conversion_roots'
    if(status==0) then
      extra=' '
      read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,generator,linear1b,order1b,order2b,wnFlag, &
                                conversionRoots,extra
      if(extra/=' ') error stop 'Too many STEOM-eB options. Use input/options.default for the current layout'
    end if
  end subroutine read_neutral_row

end subroutine read_STEOM_eB_options
