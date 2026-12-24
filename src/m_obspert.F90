module m_obspert
   use m_random, only: random
   use m_pseudo1D, only: pseudo1D
   implicit none
   private
   public :: obspert
contains
subroutine obspert(E,nrens,nrobs,fixsamp,dx,rd,covmodel,obspos,nx,batch_size)
! Unit-variance errors at observation locations. If requested, normalize
! the full selected sample using denominator nrens-1, not per batch.
   integer, intent(in) :: nrens,nrobs,nx,batch_size
   real, intent(out) :: E(nrobs,nrens)
   logical, intent(in) :: fixsamp
   real, intent(in) :: dx,rd
   character(len=*), intent(in) :: covmodel
   integer, intent(in) :: obspos(nrobs)
   real, allocatable :: field(:,:)
   real :: sigma
   integer :: first,last,n,m
   if (nrens<1 .or. nrobs<0 .or. nx<1 .or. batch_size<1) error stop 'obspert: invalid dimensions'
   if (any(obspos<1) .or. any(obspos>nx)) error stop 'obspert: invalid observation positions'
   if (fixsamp .and. nrens<2) error stop 'obspert: need at least two samples'
   select case(covmodel)
   case('diagonal')
      call random(E,nrobs*nrens)
   case('gaussian')
      if (rd<=0.0 .or. dx<=0.0) error stop 'obspert: Gaussian lengths must be positive'
      allocate(field(nx,min(nrens,batch_size)))
      do first=1,nrens,batch_size
         last=min(nrens,first+batch_size-1)
         n=last-first+1
         call pseudo1D(field(:,1:n),nx,n,rd,dx,nx)
         E(:,first:last)=field(obspos,1:n)
      enddo
   case default
      error stop 'obspert: unknown covariance model'
   end select
   if (fixsamp) then
      do m=1,nrobs
         E(m,:)=E(m,:)-sum(E(m,:))/real(nrens)
         sigma=norm2(E(m,:))/sqrt(real(nrens-1))
         if (sigma<=sqrt(tiny(1.0))) error stop 'obspert: zero sample spread'
         E(m,:)=E(m,:)/sigma
      enddo
   endif
end subroutine obspert
end module m_obspert
