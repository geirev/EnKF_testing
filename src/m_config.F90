module m_config
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: max_modes=8
   integer :: nx=1024,nrens=2000,nrobs=50,ne=10,nmodes=8
   integer :: modes(max_modes)=[10,11,12,13,21,22,23,0]
   integer :: inflate=0,local=0,seed=12345,batch_size=256,ndump=100
   real :: obsvar=0.25,rd=40.0,rh=40.0,dx=1.0,const=4.0,inivar=1.0
   real :: truncation=0.99,infmult=1.0,robs=200.0,obstreshold=0.0
   logical :: lrandrot=.false.,lsymsqrt=.true.,write_tecplot=.true.
   character(len=8) :: covmodel='gaussian',analysis_covmodel='same'
   namelist /experiment/ nx,nrens,nrobs,ne,nmodes,modes,obsvar,rd,rh,dx,const,inivar, &
                         truncation,lsymsqrt,lrandrot,inflate,infmult,local,robs,obstreshold, &
                         covmodel,analysis_covmodel,seed,batch_size,ndump,write_tecplot
contains
   subroutine read_config()
      character(len=1024) :: path,msg
      logical :: exists
      integer :: u,ios,i
      if (command_argument_count()>1) error stop 'usage: testEnKF [namelist]'
      path='infile.in'
      if (command_argument_count()==1) call get_command_argument(1,path)
      inquire(file=trim(path),exist=exists)
      if (.not.exists .and. command_argument_count()==1) error stop 'configuration not found'
      if (exists) then
         open(newunit=u,file=trim(path),status='old',action='read',iostat=ios,iomsg=msg)
         if (ios/=0) then
            print *,trim(msg)
            error stop 'cannot open configuration'
         endif
         read(u,nml=experiment,iostat=ios,iomsg=msg)
         close(u)
         if (ios/=0) then
            print *,trim(msg)
            error stop 'invalid experiment namelist'
         endif
      endif
      if (nx<2 .or. nrens<2 .or. nrobs<1 .or. nrobs>nx .or. ne<1) error stop 'invalid dimensions'
      if (int(nrens,8)*int(ne,8)*int(nrobs,8)>huge(1)) error stop 'too many observation perturbations'
      if (nmodes<1 .or. nmodes>max_modes) error stop 'invalid nmodes'
      do i=1,nmodes
         if (.not.any(modes(i)==[0,10,11,12,13,21,22,23])) error stop 'invalid mode'
         if (any(modes(i)==modes(1:i-1))) error stop 'duplicate analysis mode'
      enddo
      if (covmodel/='diagonal' .and. covmodel/='gaussian') error stop 'invalid covmodel'
      if (analysis_covmodel=='same') analysis_covmodel=covmodel
      if (analysis_covmodel/='diagonal' .and. analysis_covmodel/='gaussian') error stop 'invalid analysis_covmodel'
      if (.not.all(ieee_is_finite([obsvar,rd,rh,dx,const,inivar,truncation,infmult,robs,obstreshold]))) &
         error stop 'nonfinite configuration'
      if (obsvar<=0.0 .or. inivar<=0.0 .or. dx<=0.0 .or. rh<=0.0 .or. rd<=0.0) &
         error stop 'variances and spatial lengths must be positive'
      if (truncation<=0.0 .or. truncation>1.0) error stop 'invalid truncation'
      if (inflate<0 .or. inflate>3 .or. infmult<0.0) error stop 'invalid inflation'
      if (local<0 .or. local>2 .or. robs<0.0 .or. obstreshold<0.0 .or. obstreshold>1.0) &
         error stop 'invalid localization'
      if (batch_size<1 .or. ndump<0 .or. seed<0) error stop 'invalid batch/dump/seed'
      open(newunit=u,file='experiment_used.in',status='replace',action='write')
      write(u,nml=experiment)
      close(u)
      print '(a,i0,a,i0,a,i0)','Grid points: ',nx,', members: ',nrens,', observations: ',nrobs
      print '(a,a,a,a)','Observed error model: ',trim(covmodel),', assumed error model: ',trim(analysis_covmodel)
      print '(a,i0)','Random seed: ',seed
   end subroutine read_config

   subroutine init_seed()
      integer :: n,i
      integer, allocatable :: values(:)
      call random_seed(size=n)
      allocate(values(n))
      do i=1,n
         values(i)=int(modulo(int(seed,8)+104729_8*int(i,8),2147483647_8))
      enddo
      call random_seed(put=values)
   end subroutine init_seed
end module m_config
