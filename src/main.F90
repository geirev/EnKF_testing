program main
   use m_config
   use m_pseudo1D, only: pseudo1D
   use m_fixsample1D, only: fixsample1D
   use m_enkf, only: enkf
   use m_measurements, only: measurements
   use m_ensmean, only: ensmean
   use m_ensvar, only: ensvar
   use m_obspert, only: obspert
   use m_tecsol, only: tecsol
   use m_dumpensemble, only: dumpensemble
   use m_residuals, only: residuals,diagnostic
   implicit none
   real, allocatable :: mem(:,:),mem0(:,:),E0(:,:),ana(:),fg(:),ave(:,:),var(:,:),obs(:)
   real :: cpu0,cpu1,wall,dobs
   integer, allocatable :: obspos(:),rotation_seed(:)
   integer(kind=8) :: t0,t1,rate
   integer :: i,j,m,ic,nc,mode,nseed,u
   character(len=16), allocatable :: cc(:)
   character(len=32) :: covariance

   if (storage_size(1.0)/=64) error stop 'compile all code with double-precision default real'
   call read_config()
   call init_seed()
   nc=3+nmodes
   allocate(mem(nx,nrens),mem0(nx,nrens),E0(nrobs,nrens*ne),ana(nx),fg(nx), &
            ave(nx,nc),var(nx,nc),obs(nrobs),obspos(nrobs),cc(nc))
   cc(1:3)=['truth           ','first_guess     ','prior           ']

   ! Generate a prior mean, independent truth conditional on that mean,
   ! and a finite ensemble representing the same nominal forecast error.
   call pseudo1D(fg,nx,1,rh,dx,nx)
   fg=fg+const
   call pseudo1D(ana,nx,1,rh,dx,nx)
   ana=fg+sqrt(inivar)*ana
   ave(:,1)=ana
   var(:,1)=0.0
   ave(:,2)=fg
   var(:,2)=inivar

   dobs=real(nx)/real(nrobs)
   do m=1,nrobs
      obspos(m)=min(nx,int((real(m)-0.5)*dobs)+1)
   enddo
   call measurements(ana,nx,obs,obspos,nrobs,obsvar,covmodel,rd,dx)
   print '(a)','Generating prior ensemble'
   call pseudo1D(mem0,nx,nrens,rh,dx,nx)
   call fixsample1D(mem0,nx,nrens)
   do j=1,nrens
      mem0(:,j)=fg+sqrt(inivar*real(nrens-1)/real(nrens))*mem0(:,j)
   enddo
   call ensmean(mem0,ave(:,3),nx,nrens)
   call ensvar(mem0,ave(:,3),var(:,3),nx,nrens)

   print '(a)','Sampling observation perturbations'
   call obspert(E0,nrens*ne,nrobs,.true.,dx,rd,analysis_covmodel,obspos,nx,batch_size)
   E0=sqrt(obsvar)*E0


   ! All schemes start with the same rotation RNG state so changing their
   ! order does not change the experiment. Their shared E0 is read-only.
   call random_seed(size=nseed)
   allocate(rotation_seed(nseed))
   call random_seed(get=rotation_seed)
   open(newunit=u,file='diagnostics.csv',status='replace',action='write')
   write(u,'(a)') 'case,mode,covariance_used,rmse,rms_spread,change_from_prior,obs_rmse,'// &
                   'rmse_over_prior_rmse,cpu_seconds,wall_seconds'
   call diagnostic(u,cc(2),-1,'nominal',ave(:,2),var(:,2),ana,ave(:,3),obs,obspos,0.0,0.0)
   call diagnostic(u,cc(3),-1,'sampled',ave(:,3),var(:,3),ana,ave(:,3),obs,obspos,0.0,0.0)
   if (write_tecplot) call dumpensemble(mem0,ave(:,3),var(:,3),nrens,nx,cc(3),ndump)

   do i=1,nmodes
      mode=modes(i)
      ic=i+3
      write(cc(ic),'(i2.2)') mode
      if (mode==10 .and. analysis_covmodel=='gaussian') cc(ic)='10_diag'
      select case(mode)
      case(10)
         if (analysis_covmodel=='diagonal') then
            covariance='prescribed_diagonal'
         else
            covariance='sampled_diagonal_only'
         endif
      case(11,21)
         if (analysis_covmodel=='diagonal') then
            covariance='prescribed_diagonal'
         else
            covariance='sampled_full'
         endif
      case(0)
         covariance='sampled_whitened'
      case default
         covariance='sampled_full'
      end select
      print '(a,a,a,a)','Analysis ',trim(cc(ic)),': ',trim(covariance)
      mem=mem0
      call random_seed(put=rotation_seed)
      call cpu_time(cpu0)
      call system_clock(t0,rate)
      call enkf(mem,nx,nrens,obs,obsvar,obspos,nrobs,mode,truncation,analysis_covmodel,dx,rh,rd, &
                lrandrot,lsymsqrt,inflate,infmult,local,robs,obstreshold,E0,ne)
      call system_clock(t1)
      call cpu_time(cpu1)
      wall=real(t1-t0)/real(max(1_8,rate))
      if (.not.all(ieee_is_finite(mem))) error stop 'nonfinite posterior ensemble'
      call ensmean(mem,ave(:,ic),nx,nrens)
      call ensvar(mem,ave(:,ic),var(:,ic),nx,nrens)
      call diagnostic(u,cc(ic),mode,covariance,ave(:,ic),var(:,ic),ana,ave(:,3),obs,obspos,cpu1-cpu0,wall)
      if (write_tecplot) call dumpensemble(mem,ave(:,ic),var(:,ic),nrens,nx,cc(ic),ndump)
   enddo
   close(u)
   if (write_tecplot) call tecsol(ave,var,obs,obspos,nx,nrobs,nc,cc)
   call residuals(ave,var,cc,nx,nc)
end program main
