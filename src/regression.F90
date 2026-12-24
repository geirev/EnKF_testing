program regression
   use m_enkf, only: enkf
   use m_obspert, only: obspert
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: nx=8,n=12,no=3,ne=2,nre=n*ne
   integer, parameter :: modes(8)=[10,11,12,13,21,22,23,0]
   real, parameter :: rv=0.25,pi=acos(-1.0),tol=5.e-10
   real :: a(nx,n),ag(nx,n),al(nx,n),base(nx,n),e(no,nre),eg(no,nre),obs(no)
   real :: mu(nx),refmu(nx),refpa(nx,nx),p(nx,nx),kmat(nx,no),ct(no,no),rhs(no,nx)
   real :: saved(no,nre),z(no,19),z2(no,19),ep1(1,nre)
   integer :: pos(no),i,j,mode,info,checks,nseed,ir,nn
   integer, allocatable :: idx(:)
   logical :: mask(no)
   integer, allocatable :: rng(:)

   checks=0
   pos=[2,4,7]
   obs=[2.0,6.0,3.0]
   do j=1,n
      do i=1,nx
         a(i,j)=3.0+sin(2*pi*j/n)*i/10.0+cos(2*pi*i*j/n)/2.0
      enddo
   enddo
   do j=1,nre
      do i=1,no
         e(i,j)=sqrt(2*rv*real(nre-1)/real(nre))*sin(2*pi*(j-0.5)*i/n)
      enddo
   enddo
   ! Correlated full-rank perturbations, with a deliberately nonzero
   ! first-N sample mean after centering the complete sample.
   eg=e
   eg(2,:)=eg(2,:)+0.35*eg(1,:)
   eg(3,:)=eg(3,:)+0.25*eg(2,:)
   eg(:,1:n)=eg(:,1:n)+0.01
   eg(:,n+1:nre)=eg(:,n+1:nre)-0.01

   call random_seed(size=nseed)
   allocate(rng(nseed))
   rng=12345
   call random_seed(put=rng)

   call run(10,'diagonal',e,ag)
   call run(11,'diagonal',e,al)
   call same('10/11 diagonal members',ag,al)
   call run(21,'diagonal',e,base)
   call require(maxval(abs(mean(ag)-mean(base)))<tol,'stochastic/SQRT diagonal mean')

   ! Independent finite-ensemble Kalman mean and covariance reference.
   mu=mean(a)
   p=cov(a)
   ct=p(pos,pos)
   do i=1,no
      ct(i,i)=ct(i,i)+rv
   enddo
   rhs=p(pos,:)
   call dposv('U',no,nx,ct,no,rhs,no,info)
   call require(info==0,'reference SPD solve')
   kmat=transpose(rhs)
   refmu=mu+matmul(kmat,obs-mu(pos))
   refpa=p-matmul(kmat,p(pos,:))
   call require(maxval(abs(mean(base)-refmu))<tol,'SQRT mean vs Kalman reference')
   call require(maxval(abs(cov(base)-refpa))<tol,'SQRT covariance vs Kalman reference')
   ! Memberwise stochastic oracle, using the independently centered first N errors.
   saved=e
   do i=1,no
      saved(i,1:n)=saved(i,1:n)-sum(saved(i,1:n))/real(n)
   enddo
   al=a+matmul(kmat,spread(obs,2,n)+saved(:,1:n)-a(pos,:))
   call same('mode 10 members vs direct Kalman gain',ag,al)

   call run(11,'gaussian',eg,ag)
   call run(0,'gaussian',eg,al)
   call same('00 whitened vs 11 with full sampled R',ag,al)
   call run(12,'gaussian',eg,ag)
   call run(13,'gaussian',eg,al)
   call same('12/13 shared sampled covariance',ag,al)
   call run(22,'gaussian',eg,ag)
   call run(23,'gaussian',eg,al)
   call same('22/23 shared sampled covariance',ag,al)
   call run(11,'gaussian',eg,ag)
   call run(21,'gaussian',eg,al)
   call require(maxval(abs(mean(ag)-mean(al)))<tol,'center first N perturbations')

   ! Same observations active everywhere, both covariance models, all modes.
   do i=1,size(modes)
      mode=modes(i)
      call run(mode,'diagonal',e,ag)
      call run(mode,'diagonal',e,al,loc=1,radius=real(nx))
      call same('all-observation local/global diagonal mode',ag,al)
      call run(mode,'gaussian',eg,ag)
      call run(mode,'gaussian',eg,al,loc=1,radius=real(nx))
      call same('all-observation local/global Gaussian mode',ag,al)
      call run(mode,'gaussian',eg,al,loc=1,radius=0.0)
      call same('empty local update',al,a)
   enddo

   ! Nontrivial periodic local neighborhoods: compare grouped execution
   ! with a separate full-state global call for each active observation set.
   do i=1,size(modes)
      mode=modes(i)
      call run(mode,'gaussian',eg,al,loc=1,radius=2.5)
      base=a
      do ir=1,nx
         mask=min(abs(pos-ir),nx-abs(pos-ir))<2.5
         idx=pack([(j,j=1,no)],mask)
         nn=size(idx)
         if (nn==0) cycle
         ag=a
         call enkf(ag,nx,n,obs(idx),rv,pos(idx),nn,mode,1.0,'gaussian',1.0,2.0,2.0, &
                   .false.,.true.,0,1.0,0,2.5,0.0,eg(idx,:),ne,.false.)
         base(ir,:)=ag(ir,:)
      enddo
      call same('grouped local vs independent active-observation solves',al,base)
   enddo

   ! Adaptive localization: constant row and constant predicted observation.
   base=a
   base(1,:)=0.1
   base(pos(1),:)=4.0
   call enkf(base,nx,n,obs,rv,pos,no,21,1.0,'diagonal',1.0,2.0,2.0, &
             .false.,.true.,0,1.0,2,2.0,0.0,e,ne,.false.)
   call require(all(ieee_is_finite(base)),'finite adaptive local result')
   call require(maxval(abs(base(1,:)-0.1))<tol,'constant state remains unchanged')
   call require(maxval(abs(base(pos(1),:)-4.0))<tol,'constant observed row remains unchanged')

   ! Periodic distance: observation at cell 1 must affect cell nx at dx=1.
   base=a
   base(nx,:)=base(1,:)
   ag=base
   ep1=e(1:1,:)
   call enkf(base,nx,n,[8.0],rv,[1],1,21,1.0,'diagonal',1.0,2.0,2.0, &
             .false.,.true.,0,1.0,1,1.5,0.0,ep1,ne,.false.)
   call require(maxval(abs(base(nx,:)-ag(nx,:)))>1.e-5,'periodic boundary updated')
   call require(maxval(abs(base(4,:)-ag(4,:)))<tol,'out of radius unchanged')

   ! Rotation conserves mean and full sample covariance.
   call run(21,'diagonal',e,ag)
   call random_seed(put=rng)
   call run(21,'diagonal',e,al,rotation=.true.)
   call require(maxval(abs(mean(ag)-mean(al)))<tol,'random rotation mean')
   call require(maxval(abs(cov(ag)-cov(al)))<tol,'random rotation covariance')
   call random_seed(put=rng)
   call run(21,'diagonal',e,base,loc=1,radius=real(nx),rotation=.true.)
   call same('common rotation in all-observation local update',al,base)

   ! Multiplicative inflation acts on posterior anomalies only.
   call run(21,'diagonal',e,al,infl=1,mult=1.3)
   call require(maxval(abs(mean(ag)-mean(al)))<tol,'inflation mean')
   call require(maxval(abs(cov(al)-1.3**2*cov(ag)))<tol,'inflation covariance')
   call run(11,'diagonal',e,al,infl=2,mult=1.0)
   call require(all(ieee_is_finite(al)),'adaptive stochastic inflation finite')
   call run(21,'diagonal',e,al,infl=3,mult=1.0)
   call require(all(ieee_is_finite(al)),'deterministic variance inflation finite')

   ! No observations is a valid no-op at the wrapper level.
   al=a
   call enkf(al,nx,n,obs(:0),rv,pos(:0),0,21,1.0,'diagonal',1.0,2.0,2.0, &
             .false.,.true.,0,1.0,0,1.0,0.0,e(:0,:),ne,.false.)
   call same('zero observations',al,a)

   ! Batch size does not change the random samples (within rounding).
   call random_seed(put=rng)
   call obspert(z,19,no,.true.,1.0,2.0,'gaussian',pos,nx,19)
   call random_seed(put=rng)
   call obspert(z2,19,no,.true.,1.0,2.0,'gaussian',pos,nx,4)
   call same('batched Gaussian samples',z,z2)
   call require(maxval(abs(sum(z,dim=2)/19.0))<tol,'Gaussian error centering')
   call require(maxval(abs(sum(z*z,dim=2)/18.0-1.0))<tol,'Gaussian sample variance')
   call obspert(z,19,no,.true.,1.0,2.0,'diagonal',pos,nx,4)
   call require(maxval(abs(sum(z*z,dim=2)/18.0-1.0))<tol,'diagonal sample variance')
   print '(a,i0,a)','PASS: ',checks,' numerical assertions'

contains
   subroutine require(ok,label)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: label
      if (.not.ok) then
         print '(a,a)','FAIL: ',label
         error stop 1
      endif
      checks=checks+1
   end subroutine require

   subroutine same(label,x,y)
      character(len=*), intent(in) :: label
      real, intent(in) :: x(:,:),y(:,:)
      if (maxval(abs(x-y))>=tol) print '(a,es16.8)', 'maximum error: ',maxval(abs(x-y))
      call require(all(ieee_is_finite(x)).and.all(ieee_is_finite(y)).and.maxval(abs(x-y))<tol,label)
   end subroutine same

   function mean(x)
      real, intent(in) :: x(:,:)
      real :: mean(size(x,1))
      mean=sum(x,dim=2)/real(size(x,2))
   end function mean

   function cov(x)
      real, intent(in) :: x(:,:)
      real :: cov(size(x,1),size(x,1)),b(size(x,1),size(x,2))
      b=x-spread(mean(x),2,size(x,2))
      cov=matmul(b,transpose(b))/real(size(x,2)-1)
   end function cov

   subroutine run(mode,model,errors,out,loc,radius,rotation,infl,mult)
      integer, intent(in) :: mode
      integer, optional, intent(in) :: loc,infl
      logical, optional, intent(in) :: rotation
      real, optional, intent(in) :: radius,mult
      character(len=*), intent(in) :: model
      real, intent(in) :: errors(no,nre)
      real, intent(out) :: out(nx,n)
      real :: before(no,nre),r,f
      integer :: l,inf
      logical :: rot
      l=0
      r=real(nx)
      inf=0
      f=1.0
      rot=.false.
      if (present(loc)) l=loc
      if (present(radius)) r=radius
      if (present(rotation)) rot=rotation
      if (present(infl)) inf=infl
      if (present(mult)) f=mult
      out=a
      before=errors
      call enkf(out,nx,n,obs,rv,pos,no,mode,1.0,model,1.0,2.0,2.0, &
                rot,.true.,inf,f,l,r,0.0,errors,ne,.false.)
      call require(all(abs(before-errors)<=0.0),'E must not be modified')
   end subroutine run
end program regression
