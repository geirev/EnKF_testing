module m_tecsol
   implicit none
   private
   public :: tecsol
contains
subroutine tecsol(ave,var,obs,obspos,nx,nrobs,nc,cc)
   integer, intent(in) :: nx,nrobs,nc,obspos(nrobs)
   real, intent(in) :: ave(nx,nc),var(nx,nc),obs(nrobs)
   character(len=*), intent(in) :: cc(nc)
   integer :: u,i,ic
   open(newunit=u,file='solutions.dat',status='replace',action='write')
   write(u,'(a)') 'TITLE = "Solutions"'
   write(u,'(a)',advance='no') 'VARIABLES = "i"'
   do ic=1,nc
      write(u,'(a)',advance='no') ' "'//trim(cc(ic))//'"'
   enddo
   write(u,*)
   write(u,'(a,i0)') 'ZONE T="Average", F=BLOCK, I=',nx
   write(u,'(20i12)') (i,i=1,nx)
   do ic=1,nc
      write(u,'(6(1x,es24.16))') ave(:,ic)
   enddo
   write(u,'(a,i0)') 'ZONE T="Std Dev", F=BLOCK, I=',nx
   write(u,'(20i12)') (i,i=1,nx)
   do ic=1,nc
      write(u,'(6(1x,es24.16))') sqrt(max(0.0,var(:,ic)))
   enddo
   close(u)
   ! Observations have their own Tecplot data set (no repeated columns).
   open(newunit=u,file='observations.dat',status='replace',action='write')
   write(u,'(a)') 'TITLE = "Observations"'
   write(u,'(a)') 'VARIABLES = "i" "obs"'
   write(u,'(a,i0)') 'ZONE T="Observations", F=POINT, I=',nrobs
   do i=1,nrobs
      write(u,'(i12,1x,es24.16)') obspos(i),obs(i)
   enddo
   close(u)
end subroutine tecsol
end module m_tecsol
