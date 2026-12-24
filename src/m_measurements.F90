module m_measurements
   use m_obspert, only: obspert
   implicit none
   private
   public :: measurements
contains
subroutine measurements(ana,nx,obs,obspos,nrobs,obsvar,covmodel,rd,dx)
   integer, intent(in) :: nx,nrobs,obspos(nrobs)
   real, intent(in) :: ana(nx),obsvar,rd,dx
   character(len=*), intent(in) :: covmodel
   real, intent(out) :: obs(nrobs)
   real :: err(nrobs,1)
   if (.not.(obsvar>0.0)) error stop 'measurements: nonpositive variance'
   call obspert(err,1,nrobs,.false.,dx,rd,covmodel,obspos,nx,1)
   obs=ana(obspos)+sqrt(obsvar)*err(:,1)
end subroutine measurements
end module m_measurements
