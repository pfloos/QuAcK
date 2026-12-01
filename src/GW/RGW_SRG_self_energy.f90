subroutine RGW_SRG_self_energy(flow,nBas,nOrb,nC,nO,nV,nR,nS,e,Om,rho,EcGM,SigC,Z)

! Compute correlation part of the self-energy

  implicit none
  include 'parameters.h'

! Input variables

  double precision,intent(in)   :: flow
  integer,intent(in)            :: nBas
  integer,intent(in)            :: nOrb
  integer,intent(in)            :: nC
  integer,intent(in)            :: nO
  integer,intent(in)            :: nV
  integer,intent(in)            :: nR
  integer,intent(in)            :: nS
  double precision,intent(in)   :: e(nOrb)
  double precision,intent(in)   :: Om(nS)
  double precision,intent(in)   :: rho(nOrb,nOrb,nS)

! Local variables

  integer                       :: i,j,a,b
  integer                       :: p,q
  integer                       :: m
  double precision              :: Dpim,Dqim,Dpam,Dqam,Diam
  double precision              :: s
  double precision,external     :: RGW_SRG_factor
  
! Output variables

  double precision,intent(out)  :: EcGM
  double precision,intent(out)  :: SigC(nOrb,nOrb)
  double precision,intent(out)  :: Z(nOrb)

!--------------------!
! SRG flow parameter !
!--------------------!

  s = flow

!--------------------!
! SRG-GW self-energy !
!--------------------!

  SigC(:,:) = 0d0

  ! Occupied part of the correlation self-energy

  !$OMP PARALLEL &
  !$OMP SHARED(SigC,rho,s,nS,nC,nO,nOrb,nR,e,Om) &
  !$OMP PRIVATE(m,i,q,p,Dpim,Dqim) &
  !$OMP DEFAULT(NONE)
  !$OMP DO 
  do q=nC+1,nOrb-nR
    do p=nC+1,nOrb-nR
      do m=1,nS
        do i=nC+1,nO

          Dpim = e(p) - e(i) + Om(m)
          Dqim = e(q) - e(i) + Om(m)
          SigC(p,q) = SigC(p,q)                  &
                    + 2d0*rho(p,i,m)*rho(q,i,m)* &
                      (Dpim + Dqim)*RGW_SRG_factor(s,Dpim*Dpim + Dqim*Dqim)

        end do
      end do
    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  ! Virtual part of the correlation self-energy
  
  !$OMP PARALLEL &
  !$OMP SHARED(SigC,rho,s,nS,nC,nO,nR,nOrb,e,Om) &
  !$OMP PRIVATE(m,a,q,p,Dpam,Dqam) &
  !$OMP DEFAULT(NONE)
  !$OMP DO
  do q=nC+1,nOrb-nR
    do p=nC+1,nOrb-nR
      do m=1,nS
        do a=nO+1,nOrb-nR
  
           Dpam = e(p) - e(a) - Om(m)
           Dqam = e(q) - e(a) - Om(m)
           SigC(p,q) = SigC(p,q)                  & 
                     + 2d0*rho(p,a,m)*rho(q,a,m)* &
                       (Dpam + Dqam)*RGW_SRG_factor(s,Dpam*Dpam + Dqam*Dqam)
  
        end do
      end do
    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL
 
!------------------------!
! Renormalization factor !
!------------------------!

  Z(:)  = 0d0

  ! Occupied part of the renormalization factor

  !$OMP PARALLEL &
  !$OMP SHARED(Z,rho,s,nS,nC,nO,nOrb,nR,e,Om) &
  !$OMP PRIVATE(m,i,p,Dpim) &
  !$OMP DEFAULT(NONE)
  !$OMP DO
  do p=nC+1,nOrb-nR
    do m=1,nS
      do i=nC+1,nO

        Dpim = e(p) - e(i) + Om(m)
        Z(p) = Z(p) - 4d0*rho(p,i,m)**2*RGW_SRG_factor(s,2d0*Dpim*Dpim)

      end do
    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  ! Virtual part of the renormalization factor

  !$OMP PARALLEL &
  !$OMP SHARED(Z,rho,s,nS,nC,nO,nR,nOrb,e,Om) &
  !$OMP PRIVATE(m,a,p,Dpam) &
  !$OMP DEFAULT(NONE)
  !$OMP DO
  do p=nC+1,nOrb-nR
    do m=1,nS
      do a=nO+1,nOrb-nR

        Dpam = e(p) - e(a) - Om(m)
        Z(p) = Z(p) - 4d0*rho(p,a,m)**2*RGW_SRG_factor(s,2d0*Dpam*Dpam)

      end do
    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL

  Z(:) = 1d0/(1d0 - Z(:))

!-------------------------------------!
! Galitskii-Migdal correlation energy !
!-------------------------------------!

  EcGM = 0d0
  !$OMP PARALLEL &
  !$OMP SHARED(rho,s,nS,nC,nO,nOrb,nR,e,Om) &
  !$OMP PRIVATE(m,i,a,Diam) &
  !$OMP DEFAULT(NONE) &
  !$OMP REDUCTION(-:EcGM)
  !$OMP DO
  do m=1,nS
    do a=nO+1,nOrb-nR
      do i=nC+1,nO

        Diam = e(a) - e(i) + Om(m)
        EcGM = EcGM - 8d0*rho(a,i,m)**2*Diam*RGW_SRG_factor(s,2d0*Diam*Diam)

      end do
    end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL

end subroutine 

pure double precision function RGW_SRG_factor(flow,gapSquared) result(factor)

  implicit none
  double precision,intent(in) :: flow,gapSquared
  double precision :: x

  ! (1-exp(-flow*gapSquared))/gapSquared, including its limit at zero.
  x=flow*gapSquared
  if(x < 1d-4) then
    factor=flow*(1d0-x*(0.5d0-x*(1d0/6d0-x/24d0)))
  else
    factor=(1d0-exp(-x))/gapSquared
  end if

end function RGW_SRG_factor
