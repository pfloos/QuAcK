subroutine STEOM_eB_WN(n,no,eri,hx,A,B,order1b,order2b,commOne,dressing,deltaERI)

! Contract -E(B)[W_N,E(A)] through electronic rank two. ERIs are in
! physicists' order. The normal-ordered rank-three term drops out of A/B/C.

  implicit none
  integer,intent(in) :: n,no,order1b,order2b
  double precision,intent(in) :: eri(n,n,n,n),hx(n,n),A(n,n),B(n,n)
  double precision,intent(out) :: commOne(n,n)
  double precision,intent(inout) :: dressing(n,n),deltaERI(merge(0,n,order2b==1),merge(0,n,order2b==1), &
                                                         merge(0,n,order2b==1),merge(0,n,order2b==1))
  double precision,allocatable :: derivative(:,:,:,:),work(:,:,:,:)
  double precision :: left(n,n),right(n,n),contraction
  integer :: p,q,r,s,i,vir

  allocate(derivative(n,n,n,n),work(n,n,n,n))
  call act_on_lines(-A,A,eri)
  do s=1,n
    do q=1,n
      do r=1,n
        do p=1,n
          derivative(p,r,q,s)=work(p,r,q,s)+work(r,p,s,q)
        end do
      end do
    end do
  end do

  ! Convert the commutator back to reference normal order. The bare
  ! one-body part of W_N in vacuum normal order is -hx.
  call STEOM_eB_hartree_exchange(n,no,derivative,commOne)
  commOne=commOne+matmul(A,hx)-matmul(hx,A)
  if(order1b==2) then
    ! Double contractions of E(B) against the reference-normal-ordered
    ! two-electron commutator give its additional one-body contribution.
    do q=1,n
      do p=1,n
        contraction=0d0
        do vir=no+1,n
          do i=1,no
            contraction=contraction+B(i,vir)*(2d0*derivative(vir,p,i,q)-derivative(vir,p,q,i))
          end do
        end do
        dressing(p,q)=dressing(p,q)-contraction
      end do
    end do
  end if

  if(order2b==2) then
    ! Single contractions give the two-body correction. Contract virtual
    ! indices on the creation leg and occupied indices on the annihilation leg.
    left=0d0
    right=0d0
    left(:,no+1:n)=-B(:,no+1:n)
    right(1:no,:)=B(1:no,:)
    call act_on_lines(left,right,derivative)
    do s=1,n
      do q=1,n
        do r=1,n
          do p=1,n
            deltaERI(p,r,q,s)=deltaERI(p,r,q,s)+work(p,r,q,s)+work(r,p,s,q)
          end do
        end do
      end do
    end do
  end if

contains

  subroutine act_on_lines(L,R,tensor)
    double precision,intent(in) :: L(n,n),R(n,n),tensor(n,n,n,n)
    integer :: last

    ! Act on the creation and annihilation indices of one electron line.
    ! The caller adds the exchanged line using the pair symmetry of the ERIs.
    call dgemm('N','N',n,n**3,n,1d0,L,n,tensor,n,0d0,work,n)
    do last=1,n
      call dgemm('N','N',n*n,n,n,1d0,tensor(1,1,1,last),n*n,R,n,1d0,work(1,1,1,last),n*n)
    end do
  end subroutine act_on_lines

end subroutine STEOM_eB_WN

subroutine STEOM_eB_hartree_exchange(n,no,eri,hx)
  implicit none
  integer,intent(in) :: n,no
  double precision,intent(in) :: eri(n,n,n,n)
  double precision,intent(out) :: hx(n,n)
  integer :: i,p,q

  hx=0d0
  do q=1,n
    do p=1,n
      do i=1,no
        hx(p,q)=hx(p,q)+2d0*eri(p,i,q,i)-eri(p,i,i,q)
      end do
    end do
  end do
end subroutine STEOM_eB_hartree_exchange
