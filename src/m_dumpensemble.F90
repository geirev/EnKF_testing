module m_dumpensemble
   implicit none
   private
   public :: dumpensemble
contains
subroutine dumpensemble(mem,ave,var,nrens,nx,label,ndump)
   integer, intent(in) :: nx,nrens,ndump
   real, intent(in) :: mem(nx,nrens),ave(nx),var(nx)
   character(len=*), intent(in) :: label
   integer :: nn,j,k,u
   nn=min(ndump,nrens)
   if (nn<1) return
   open(newunit=u,file='ensemble_'//trim(label)//'.dat',status='replace',action='write')
   write(u,'(a)') 'TITLE = "ensemble '//trim(label)//'"'
   write(u,'(a)',advance='no') 'VARIABLES = "i-index" "ave" "var"'
   do j=1,nn
      write(u,'(a,i0,a)',advance='no') ' "member ',j,'"'
   enddo
   write(u,*)
   write(u,'(a,i0)') 'ZONE F=BLOCK, I=',nx
   write(u,'(20i12)') (k,k=1,nx)
   write(u,'(6(1x,es24.16))') ave
   write(u,'(6(1x,es24.16))') var
   do j=1,nn
      write(u,'(6(1x,es24.16))') mem(:,j)
   enddo
   close(u)
end subroutine dumpensemble
end module m_dumpensemble
