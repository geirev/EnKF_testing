module m_enkf
   use m_analysis, only: analysis
   use m_preexact, only: preexact
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: enkf

contains

subroutine enkf(mem,nx,nrens,obs,obsvar,obspos,nrobs,mode_analysis,truncation,covmodel,dx,rh,rd, &
                lrandrot,lsymsqrt,inflate,infmult,local,robs,obstreshold,E,ne,verbose)
! Observation operator: direct selection of grid points.
! E is unmodified. S is the unnormalized anomaly matrix.
! For diagonal errors, 10/11/21 use prescribed R; 12/13/22/23/00 use sampled R.
! For Gaussian errors, all methods use the common sampled covariance except
! 10, which intentionally ignores off-diagonal entries. Mode 00 whitens it.
! Localization is periodic; robs and dx are in the same physical units.
! Rows with identical active observation sets share a single analysis call.
   integer, intent(in) :: nx,nrens,nrobs,ne,mode_analysis,inflate,local
   real, intent(inout) :: mem(nx,nrens)
   real, intent(in) :: obs(nrobs),obsvar,E(nrobs,nrens*ne)
   integer, intent(in) :: obspos(nrobs)
   real, intent(in) :: truncation,dx,rh,rd,infmult,robs,obstreshold
   character(len=*), intent(in) :: covmodel
   logical, intent(in) :: lrandrot,lsymsqrt
   logical, optional, intent(in) :: verbose

   real, allocatable :: S(:,:),Eu(:,:),D(:,:),innovation(:),meanS(:),anomaly(:)
   real, allocatable :: subA(:,:),subS(:,:),subE(:,:),subD(:,:),subinnov(:)
   logical, allocatable :: active(:,:),done(:)
   integer, allocatable :: rows(:),idx(:)
   integer :: i,j,m,k,nre,nobs,nrows,ngroups,nactive
   real :: scale,stdA,stdS,corr,dist,offset,shift
   logical :: prescribed_diag, talk, need_errors

   talk=.true.
   if (present(verbose)) talk=verbose
   if (nrens<2 .or. ne<1 .or. nx<0 .or. nrobs<0) error stop 'enkf: invalid dimensions'
   if (int(nrens,8)*int(ne,8)>huge(1)) error stop 'enkf: too many error samples'
   if (.not.(obsvar>0.0 .and. ieee_is_finite(obsvar))) error stop 'enkf: invalid obsvar'
   if (.not.(truncation>0.0 .and. truncation<=1.0)) error stop 'enkf: invalid truncation'
   if (inflate<0 .or. inflate>3 .or. .not.(infmult>=0.0 .and. ieee_is_finite(infmult))) &
      error stop 'enkf: invalid inflation'
   if (local<0 .or. local>2) error stop 'enkf: invalid localization'
   if (.not.(robs>=0.0 .and. ieee_is_finite(robs))) error stop 'enkf: invalid radius'
   if (.not.(obstreshold>=0.0 .and. obstreshold<=1.0)) error stop 'enkf: invalid correlation cutoff'
   if (.not.(dx>0.0 .and. rh>=0.0 .and. rd>=0.0)) error stop 'enkf: invalid spatial parameters'
   if (covmodel/='diagonal' .and. covmodel/='gaussian') error stop 'enkf: invalid covariance model'
   select case(mode_analysis)
   case(0,10,11,12,13,21,22,23)
   case default
      error stop 'enkf: invalid analysis mode'
   end select
   if (nx==0 .or. nrobs==0) return
   if (any(obspos<1) .or. any(obspos>nx)) error stop 'enkf: observation index out of range'
   if (.not.all(ieee_is_finite(mem)) .or. .not.all(ieee_is_finite(E)) .or. &
       .not.all(ieee_is_finite(obs))) error stop 'enkf: nonfinite input'

   nre=nrens*ne
   prescribed_diag=covmodel=='diagonal' .and. &
                   (mode_analysis==10 .or. mode_analysis==11 .or. mode_analysis==21)
   need_errors=mode_analysis/=10 .and. .not.prescribed_diag
   if (talk .and. covmodel=='gaussian' .and. mode_analysis==10) &
      print '(a)','   mode 10: diagonal approximation; mode 00 whitens correlated R'

   allocate(S(nrobs,nrens),Eu(nrobs,nre),D(nrobs,nrens),innovation(nrobs),meanS(nrobs))
   do j=1,nrens
      S(:,j)=mem(obspos,j)
   enddo

   do m=1,nrobs
      ! Shift before taking means so constant fields give exact zero anomalies.
      offset=S(m,1)
      S(m,:)=S(m,:)-offset
      shift=sum(S(m,:))/real(nrens)
      meanS(m)=offset+shift
      S(m,:)=S(m,:)-shift
      innovation(m)=obs(m)-meanS(m)
      Eu(m,:)=E(m,:)-E(m,1)
      Eu(m,:)=Eu(m,:)-sum(Eu(m,:))/real(nre)
      if (prescribed_diag) then
         scale=sqrt(obsvar)
      else
         scale=norm2(Eu(m,:))/sqrt(real(nre-1))
         if (.not.(scale>sqrt(tiny(1.0)))) error stop 'enkf: zero sampled observation variance'
      endif
      S(m,:)=S(m,:)/scale
      Eu(m,:)=Eu(m,:)/scale
      innovation(m)=innovation(m)/scale
      ! The first N of M samples need to be centered independently.
      D(m,:)=innovation(m)+Eu(m,1:nrens)-sum(Eu(m,1:nrens))/real(nrens)-S(m,:)
   enddo

   if (local==0) then
      call update(mem,S,Eu,D,innovation,.true.)
      return
   endif

   ! Compute all selections from the prior, not from partially updated rows.
   allocate(active(nrobs,nx),done(nx),anomaly(nrens))
   active=.false.
   do i=1,nx
      if (local==1) then
         do m=1,nrobs
            dist=real(abs(obspos(m)-i))
            dist=min(dist,real(nx)-dist)*dx
            active(m,i)=dist<robs
         enddo
      else
         anomaly=mem(i,:)-mem(i,1)
         anomaly=anomaly-sum(anomaly)/real(nrens)
         stdA=norm2(anomaly)
         if (stdA<=sqrt(tiny(1.0))) cycle
         do m=1,nrobs
            stdS=norm2(S(m,:))
            if (stdS<=sqrt(tiny(1.0))) cycle
            corr=dot_product(anomaly/stdA,S(m,:)/stdS)
            corr=max(-1.0,min(1.0,corr))
            active(m,i)=abs(corr)>obstreshold
         enddo
      endif
   enddo

   done=.not.any(active,dim=1)
   nactive=count(.not.done)
   allocate(rows(nx))
   ngroups=0
   do i=1,nx
      if (done(i)) cycle
      idx=pack([(m,m=1,nrobs)],active(:,i))
      nobs=size(idx)
      nrows=0
      do k=i,nx
         if (done(k)) cycle
         if (all(active(:,k).eqv.active(:,i))) then
            nrows=nrows+1
            rows(nrows)=k
            done(k)=.true.
         endif
      enddo
      ! Each row is updated exactly once. Reuse the same random rotation
      ! throughout a serial local analysis, as required by m_analysis.
      subA=mem(rows(1:nrows),:)
      subS=S(idx,:)
      subD=D(idx,:)
      subinnov=innovation(idx)
      if (need_errors) then
         subE=Eu(idx,:)
      else
         allocate(subE(nobs,1))
         subE=0.0
      endif
      call update(subA,subS,subE,subD,subinnov,ngroups==0)
      mem(rows(1:nrows),:)=subA
      ngroups=ngroups+1
      deallocate(subA,subS,subE,subD,subinnov)
   enddo
   if (talk) print '(a,i0,a,i0,a,i0)', '   local: ',nactive,' active state rows in ',ngroups,' groups; mode ',mode_analysis

contains

subroutine update(A,Sl,El,Dl,iv,rotate)
   real, contiguous, intent(inout) :: A(:,:),Sl(:,:),Dl(:,:)
   real, contiguous, intent(in) :: El(:,:)
   real, intent(in) :: iv(:)
   logical, intent(in) :: rotate
   real, allocatable :: Rl(:,:),S0(:,:),D0(:,:),dummy(:,:)
   integer :: ml,nd,j,rank,mode

   ml=size(Sl,1)
   nd=size(A,1)
   mode=mode_analysis
   select case(mode)
   case(0)
      ! SVD whitening of sampled R. With deficient rank, this is a
      ! projected solve in the resolved error subspace, not full inversion.
      call preexact(El,Sl,Dl,ml,nrens,nre,rank)
      if (rank==0) return
      if (talk .and. local==0 .and. rank<ml) print '(a,i0,a,i0)','   whitening rank ',rank,' of ',ml
      S0=Sl(1:rank,:)
      D0=Dl(1:rank,:)
      allocate(dummy(rank,1))
      dummy=0.0
      call analysis(A,dummy,dummy,S0,D0,iv(1:rank),nd,nrens,rank,.false.,truncation,10, &
                    lrandrot,rotate,lsymsqrt,inflate,infmult,ne)
      return
   case(10,13,23)
      ! R is not accessed by these modes.
      allocate(Rl(ml,1))
      Rl=0.0
   case(11,12,21,22)
      ! Construct exactly the covariance of the active rows of the
      ! global scaled covariance, without allocating global dense R.
      allocate(Rl(ml,ml))
      if (prescribed_diag) then
         Rl=0.0
         do j=1,ml
            Rl(j,j)=1.0
         enddo
      else
         call dgemm('N','T',ml,ml,nre,1.0/real(nre-1),El,ml,El,ml,0.0,Rl,ml)
      endif
   end select

   call analysis(A,Rl,El,Sl,Dl,iv,nd,nrens,ml,talk.and.local==0,truncation,mode, &
                 lrandrot,rotate,lsymsqrt,inflate,infmult,ne)
end subroutine update

end subroutine enkf
end module m_enkf
