module m_residuals
   implicit none
   private
   public :: rms, residuals, diagnostic
contains
   real function rms(x)
      real, intent(in) :: x(:)
      if (size(x)==0) then
         rms=0.0
      else
         rms=norm2(x)/sqrt(real(size(x)))
      endif
   end function rms

   subroutine diagnostic(u,label,mode,covariance,ave,var,truth,prior,obs,obspos,cpu,wall)
      integer, intent(in) :: u,mode,obspos(:)
      character(len=*), intent(in) :: label,covariance
      real, intent(in) :: ave(:),var(:),truth(:),prior(:),obs(:),cpu,wall
      real :: rmse,spread,priorchange,obsrmse,priorrmse,ratio
      rmse=rms(ave-truth)
      spread=sqrt(sum(max(0.0,var))/real(size(var)))
      priorchange=rms(ave-prior)
      obsrmse=rms(ave(obspos)-obs)
      priorrmse=rms(prior-truth)
      ratio=rmse/max(priorrmse,sqrt(tiny(1.0)))
      write(u,'(a,",",i0,",",a,7(",",es24.16))') trim(label),mode,trim(covariance), &
         rmse,spread,priorchange,obsrmse,ratio,cpu,wall
      print '(a,a,a,f10.5,a,f10.5,a,f10.5,a,f9.3)', '   ',trim(label), &
         ': RMSE=',rmse,', spread=',spread,', obs RMSE=',obsrmse,', wall s=',wall
   end subroutine diagnostic

   subroutine residuals(ave,var,cc,nx,nc)
      integer, intent(in) :: nx,nc
      real, intent(in) :: ave(nx,nc),var(nx,nc)
      character(len=*), intent(in) :: cc(nc)
      real :: resave,resstd,scale
      real, allocatable :: std(:,:),rmean(:,:),rsigma(:,:)
      integer :: i,j,u
      std=sqrt(max(0.0,var))
      allocate(rmean(nc,nc),rsigma(nc,nc))
      ! Prior spread is insensitive to the arbitrary constant offset of truth.
      scale=max(rms(std(:,3)),sqrt(tiny(1.0)))
      open(newunit=u,file='residuals.csv',status='replace',action='write')
      write(u,'(a)') 'case_a,case_b,mean_rms,std_rms,mean_rms_over_prior_spread,std_rms_over_prior_spread'
      do j=1,nc
         do i=1,j
            resave=rms(ave(:,i)-ave(:,j))
            resstd=rms(std(:,i)-std(:,j))
            rmean(i,j)=resave
            rsigma(i,j)=resstd
            write(u,'(a,",",a,4(",",es24.16))') trim(cc(i)),trim(cc(j)), &
               resave,resstd,resave/scale,resstd/scale
         enddo
      enddo
      close(u)
      print '(a)','Absolute RMS differences of ensemble means:'
      write(*,'(16x,*(1x,a12))') (trim(cc(i)),i=1,nc)
      do j=1,nc
         write(*,'(a16,*(1x,es12.4))') trim(cc(j)),rmean(1:j,j)
      enddo
      print '(a)','Absolute RMS differences of ensemble standard deviations:'
      write(*,'(16x,*(1x,a12))') (trim(cc(i)),i=1,nc)
      do j=1,nc
         write(*,'(a16,*(1x,es12.4))') trim(cc(j)),rsigma(1:j,j)
      enddo
      print '(a)','Pairwise residuals, also normalized by prior spread: residuals.csv'
   end subroutine residuals
end module m_residuals
