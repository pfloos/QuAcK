subroutine read_STEOM_eB_options(working_dir,TDA,singlet,triplet,Davidson,nRoots,tolerance,model,minQPWeight,bosonCap, &
                                jojoNOcc,jojoNVir)

  use, intrinsic :: iso_fortran_env, only: iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  character(*),intent(in) :: working_dir
  logical,intent(out) :: TDA,singlet,triplet,Davidson
  character(*),intent(out) :: model
  integer,intent(out) :: nRoots,bosonCap,jojoNOcc,jojoNVir
  double precision,intent(out) :: tolerance,minQPWeight
  character(512) :: line
  character(1) :: flags(4)
  integer :: unit,status

  TDA=.false.
  singlet=.true.
  triplet=.true.
  Davidson=.false.
  bosonCap=5
  jojoNOcc=0
  jojoNVir=0
  nRoots=5
  tolerance=1d-8
  minQPWeight=0d0
  model='osCOT'

  open(newunit=unit,file=trim(working_dir)//'/input/options',status='old',action='read',iostat=status)
  if(status /= 0) error stop 'Cannot open options for STEOM-eB'
  do
    read(unit,'(A)',iostat=status) line
    if(status == iostat_end) exit
    if(status /= 0) error stop 'Error reading STEOM-eB options'
    if(index(adjustl(line),'# STEOM-eB:') /= 1) cycle

    read(unit,'(A)',iostat=status) line
    if(status /= 0) error stop 'Missing STEOM-eB option values'
    flags=' '
    read(line,*,iostat=status) flags(1:3)
    if(status /= 0 .or. any(flags(1:3) /= 'T' .and. flags(1:3) /= 'F')) &
      error stop 'Expected T or F for STEOM-eB TDA, singlet and triplet'

    TDA=flags(1) == 'T'
    singlet=flags(2) == 'T'
    triplet=flags(3) == 'T'

    read(line,*,iostat=status) flags
    if(status == iostat_end) exit
    if(status /= 0 .or. (flags(4) /= 'T' .and. flags(4) /= 'F')) &
      error stop 'Expected T or F for STEOM-eB Davidson'
    Davidson=flags(4) == 'T'
    read(line,*,iostat=status) flags,nRoots,tolerance
    if(status /= 0) error stop 'Expected STEOM-eB Davidson root count and threshold'
    read(line,*,iostat=status) flags,nRoots,tolerance,model
    if(status /= 0 .and. status /= iostat_end) error stop 'Error reading the STEOM-eB model'
    if(status == iostat_end) exit
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight
    if(status /= 0 .and. status /= iostat_end) error stop 'Invalid STEOM-eB minimum QP weight'
    if(status == iostat_end) exit
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,bosonCap
    if(status /= 0 .and. status /= iostat_end) error stop 'Invalid STEOM-eB boson cutoff'
    if(status == iostat_end) exit
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,bosonCap,jojoNOcc
    if(status /= 0 .and. status /= iostat_end) error stop 'Invalid jojo_nocc'
    if(status == iostat_end) exit
    read(line,*,iostat=status) flags,nRoots,tolerance,model,minQPWeight,bosonCap,jojoNOcc,jojoNVir
    if(status /= 0 .and. status /= iostat_end) error stop 'Invalid jojo_nvir'
    exit
  end do
  close(unit)

  if(model=='Johannes') model='jojo'
  if(model/='osCOT' .and. model/='jojo') error stop 'Expected osCOT or jojo for the STEOM-eB model'
  if(.not.ieee_is_finite(minQPWeight) .or. minQPWeight < 0d0 .or. minQPWeight > 1d0) &
    error stop 'STEOM-eB minimum QP weight must be in [0,1]'
  if(min(jojoNOcc,jojoNVir)<0) error stop 'jojo_nocc and jojo_nvir must be nonnegative'
  if(model/='jojo' .and. max(jojoNOcc,jojoNVir)>0) error stop 'The jojo orbital window requires model jojo'
  if(bosonCap<1) error stop 'STEOM-eB boson cutoff must be positive'
  if(nRoots <= 0 .or. .not.ieee_is_finite(tolerance) .or. tolerance <= 0d0) &
    error stop 'STEOM-eB Davidson requires a positive root count and finite positive threshold'
  if(.not.(singlet.or.triplet)) error stop 'STEOM-eB requires at least one spin manifold'

end subroutine read_STEOM_eB_options
