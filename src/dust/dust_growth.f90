
! This files contain the dust growth routines.
subroutine dust_growth(verbose)
  use parameters
  use commons
  use units
  use OMP_LIB
  implicit none
  logical :: verbose
  integer :: i,idust,jdust,kdust,niter_growth,ifrag1,ifrag2,ic1,ic2,ic3,ic4
  integer :: frag_test,turbgrow,ambigrow,driftgrow,browgrow

  real(dp) :: eta,zeta,massmin,mono1,mono2,m_add,m1,m2,s1,s2,m_mono,a_mu,barotrop
  real(dp) :: mcoag1,mcoag2,f_frag
  real(dp) :: Kernel,dv,T,Ecol,Eroll,Ebr
  real(dp) :: cs_eos
  real(dp) :: Ebr_mono,Erol_mono
  real(dp) :: lambJ,vambi
  real(dp) :: t_L,t_eta,Reynolds,St1,St2,vclass1,vclass2,vclass3,f_Stokes,x_stokes,vdrift_turb,vdrift_brow,vdrift_hydro,vdrift_ad
  real(dp) :: dndt,dndt2,p_frag,p_coag,epsilon_mass
  real(dp), dimension(1:ndust)          :: drhodt , t_stop_loc       ! Coagulation rate
  real(dp), dimension(1:ndust,1:ndust)  :: K_coag , dvij             ! Kernel and differential velocity
  real(dp), dimension(1:ndust,1:ndust)  :: redistribute_fragments
  real(dp), dimension(1:ndust)          :: t_sdust,sigmav_dust,tau_k,omega_dust,gamma_d2
  real(dp), dimension(1:ncells)         :: dt_cfl_all
  real(dp):: dt_growth,time_growth

  ! Flags 
  frag_test = 0
  turbgrow  = 0
  driftgrow = 0
  ambigrow  = 0
  browgrow  = 0
  if(fragmentation)       frag_test = 1
  if(turb_in_growth)      turbgrow  = 1
  if(drift_in_growth)     driftgrow = 1
  if(brownian_in_growth)  browgrow  = 1
  if(ambipolar_in_growth)  ambigrow = 1
  if(ambigrow==1 .and. (.not. charging)) then
     print *, 'Error dust_growth: ambipolar_in_growth = .true. requires charging = .true. (eta_a and gamma_d are needed)'
     stop
  end if

  ! Usefull dust grid quantities
  zeta   =(smax/smin)**(1.0d0/ndust)
  eta    = zeta**3.
  massmin= mminus(1)
  
  ! Monomer size and binding energy
  a_mu     = size_mono/2.0d0
  Ebr_mono = Abr*gamma_grains**(5.0d0/3.0d0)*(a_mu)**(4.0d0/3.0d0)/estar_grains**(2.0d0/3.0d0)/(unit_v**2*unit_m)
  if (Ebr_prescription) Ebr_mono = Ebr_mono_MD
  m_mono   = 4.0d0/3.0d0*pi*rhograin*(size_mono)**3./unit_m

  ! Mass redistribution of fragments
  redistribute_fragments=0.0d0
  do idust=1,ndust
     do jdust=1,ndust
        if(jdust<=idust)redistribute_fragments(jdust,idust)= (aplus(jdust)**(4.0d0-slope_mono)-aminus(jdust)**(4.0d0-slope_mono))/(aplus(idust)**(4.0d0-slope_mono)-aminus(1)**(4.0d0-slope_mono))
     end do
  end do
  do idust=1,ndust
    redistribute_fragments(:,idust)= redistribute_fragments(:,idust)/sum(redistribute_fragments(:,idust))
  end do

  !$OMP PARALLEL &
  !$OMP DEFAULT(SHARED)&
  !$OMP PRIVATE(time_growth,niter_growth,T,lambJ,vambi,drhodt,m1,vdrift_turb,vdrift_brow,vdrift_ad,vdrift_hydro,s1,s2,dv,f_frag,p_coag,Ecol,Ebr,dndt,ic1,ic2,ifrag2,idust,jdust,kdust,i,dt_growth,t_L,t_eta,Reynolds,t_stop_loc,dvij,f_Stokes,x_stokes,St1,St2,vclass1,vclass2,vclass3,epsilon_mass)    
  
  !$OMP DO 
  do i=1,ncells
  if (active_cell(i)==1) then

     ! Cell by cell-cycling
     time_growth  = 0.0d0
     niter_growth = 0
     T            = barotrop(q(i,irho))
     lambJ        = sqrt(3.*pi/(32.*grav*q(i,irho)*unit_d))*cs_eos(T)*unit_v
     vambi        = 0.0d0
     if(ambigrow==1) vambi = delta_vambi*clight**2*eta_a(i)/lambJ/(4.0d0*pi) !eta_a only allocated if charging
     Reynolds     = 6.2d7*dsqrt(q(i,irho)*unit_d/(mu_gas*mH)/1d5)*dsqrt(T/10.0d0)
     t_L          = sqrt(3.*pi/(32.*grav*q(i,irho)*unit_d))/unit_t
     t_eta        = t_L/dsqrt(Reynolds)
     t_stop_loc   = 0.0d0

     do idust=1,ndust
        t_stop_loc(idust)=tstop(i,idust)
     end do
     ! Differential velocity loop
     dvij=0.0d0           
     do idust=1,ndust
        do jdust=1,idust

           x_stokes = t_stop_loc(jdust)/t_stop_loc(idust)
           f_Stokes = 3.2-1.0d0-x_stokes+2.0d0/(1.+x_stokes)*(1./2.6+x_stokes**3./(1.6+x_stokes))
           St1 = t_stop_loc(idust)/t_l
           St2 = t_stop_loc(jdust)/t_l
           
           vclass1 = alpha_turb*cs_eos(T)*dsqrt((St1-St2)/(St1+St2))*dsqrt(St1**2/(St1+Reynolds**(-0.5))-St2**2/(St2+Reynolds**(-0.5)))
           vclass2 = alpha_turb*cs_eos(T)*dsqrt(f_Stokes*St1)           
           vclass3 = alpha_turb*cs_eos(T)*dsqrt(1.0d0/(1.0d0+St1)+1.0d0/(1.0d0+St2))
           
           vdrift_turb                            = vclass2
           if(t_stop_loc(idust)<t_eta)vdrift_turb = vclass1
           if(t_stop_loc(idust)>t_L)vdrift_turb   = vclass3
           
           vdrift_brow  = dsqrt(dSQRT((8.0d0*kb*T/pi)*(mdust(i,idust)*unit_m+mdust(i,jdust)*unit_m)/(mdust(i,idust)*mdust(i,jdust)*unit_m**2)/unit_v**2)**2)
           vdrift_hydro = dsqrt((q(i,ivdx(idust))-q(i,ivdx(jdust)))**2+(q(i,ivdy(idust))-q(i,ivdy(jdust)))**2+(q(i,ivdz(idust))-q(i,ivdz(jdust)))**2)
           vdrift_ad    = 0.0d0
           if(ambigrow==1) vdrift_ad = dsqrt((vambi/unit_v*(abs(gamma_d(i,idust))/sqrt(1.0d0+gamma_d(i,idust)**2)&
            &-abs(gamma_d(i,jdust))/sqrt(1.0d0+gamma_d(i,jdust)**2)))**2.) !gamma_d only allocated if charging

           if(turbgrow ==1)  dvij(idust,jdust) = vdrift_turb
           if(browgrow ==1)  dvij(idust,jdust) = dsqrt(dvij(idust,jdust)**2.+vdrift_brow**2.)
           if(driftgrow==1)  dvij(idust,jdust) = dsqrt(dvij(idust,jdust)**2.+vdrift_hydro**2.)
           if(ambigrow ==1)  dvij(idust,jdust) = dsqrt(dvij(idust,jdust)**2.+vdrift_ad**2.)
        end do
     end do

     ! Time loop
     do while(time_growth<dt)
        drhodt       = 0.0d0
        niter_growth = niter_growth+1
        do idust=1,ndust
           m1 = mdust(i,idust)           
           s1 = sdust(i,idust)
           do jdust=1,idust
              m2  = mdust(i,jdust)
              s2  = sdust(i,jdust)
              !#######################################
              !#######################################
              !#######################################
              !#######################################
              !Physical kernel
              !#######################################
              !#######################################
              !#######################################
              !#######################################
              
                 f_frag = 0.0d0
                 p_coag = 1.0d0

                 If(frag_test==1) then

                    ! if(frag_thre==0) then
                    Ecol   = 0.5d0*(m1*m2)/(m1+m2)*dvij(idust,jdust)**2
                    Ebr    = (m1+m2)/m_mono*Ebr_mono
                    f_frag = max(min((Ecol-0.1d0*Ebr)/(4.9d0*Ebr),1.0d0),0.0d0)
                    !f_frag = max(min((abs(dvij(idust,jdust))-0.1d0*vfrag)/vfrag,1.0d0),0.0d0) ! velocity threshold

                 endif
                 dndt = clustered_fraction**2.0*pi*(s1+s2)**2.*dvij(idust,jdust)*u_prim(i,irhod(idust))*u_prim(i,irhod(jdust))/m1/m2 ! K n1 n2

              if(kernel_type==1) then ! Constant Kernel

                 p_coag = 1.0d0
                 f_frag = 0.0d0
                 dndt   = u_prim(i,irhod(idust))*u_prim(i,irhod(jdust))/m1/m2

              else if(kernel_type==2) then ! Additive Kernel

                 p_coag = 1.0d0
                 f_frag = 0.0d0
                 dndt   = (m1+m2)*u_prim(i,irhod(idust))*u_prim(i,irhod(jdust))/m1/m2

              endif

              if(idust==jdust) dndt=dndt/2.0d0


              !#######################################
              !#######################################
              !#######################################
              !#######################################
              !Coagulation/frag conditions
              !#######################################
              !#######################################
              !#######################################
              !#######################################
              if(kernel_type==0) then
                 if(eps_threshold>0.0d0.and.(u_prim(i,irhod(idust))<eps_threshold*u_prim(i,irho)))           p_coag=0.0d0
                 if(eps_threshold>0.0d0.and.(u_prim(i,irhod(jdust))<eps_threshold*u_prim(i,irho)))           p_coag=0.0d0
                 if(eps_threshold_frag>0.0d0.and.(u_prim(i,irhod(idust))<eps_threshold_frag*u_prim(i,irho))) f_frag=0.0d0
                 if(eps_threshold_frag>0.0d0.and.(u_prim(i,irhod(jdust))<eps_threshold_frag*u_prim(i,irho))) f_frag=0.0d0
              endif

              ic1 = max(min(floor(dlog((1.0d0-f_frag)*(m1+m2)/massmin)/dlog(eta)+1),ndust),1)
              ic2 = max(min(floor(dlog((1.0d0-f_frag)*(m1+m2)/massmin)/dlog(eta)+1)+1,ndust),1)

              epsilon_mass            = 1.0d0
              if(ic1<ic2)epsilon_mass = min((mdust(i,ic2)-(1.0d0-f_frag)*(m1+m2))/(mdust(i,ic2)-mdust(i,ic1)),1.0d0)

              !#######################################
              !#######################################
              !#######################################
              !#######################################
              ! Coagulation/sticking
              !#######################################
              !#######################################
              !#######################################
              !#######################################

              if(p_coag.ge.0.0d0) then
                 drhodt(idust) = drhodt(idust) - p_coag*(1.0d0-f_frag)*m1*dndt*sticking_efficiency - p_coag*f_frag*m1*dndt
                 drhodt(jdust) = drhodt(jdust) - p_coag*(1.0d0-f_frag)*m2*dndt*sticking_efficiency - p_coag*f_frag*m2*dndt
                 if(f_frag<1.0d0) then
                    drhodt(ic1)  = drhodt(ic1)   +     epsilon_mass * p_coag*(1.0d0-f_frag)*(m1+m2)*dndt*sticking_efficiency
                    drhodt(ic2)  = drhodt(ic2)   + (1.-epsilon_mass)* p_coag*(1.0d0-f_frag)*(m1+m2)*dndt*sticking_efficiency
                 endif
              endif
           
   
              !#######################################
              !#######################################
              !#######################################
              !#######################################
              ! Fragmentation
              !#######################################
              !#######################################
              !#######################################
              !#######################################
              
              if((frag_test==1 .and.f_frag>0.0d0).and.p_coag>0.) then
                 ifrag2 = max(min(floor(dlog(0.1d0*f_frag*(m1+m2)/massmin)/dlog(eta)+1),ic1),1)
                 do kdust = 1,ifrag2
                    drhodt(kdust) = drhodt(kdust)+p_coag*f_frag*(m1+m2)*dndt*redistribute_fragments(kdust,ifrag2)
                 end do
              endif
           end do
        end do

        dt_growth=1d32!(dt-time_growth)
         do idust=1,ndust
            if(abs(drhodt(idust)).ne.0.0d0) then
               dt_growth=min(dt_growth,u_prim(i,irhod(idust))/abs(drhodt(idust))*CFL_growth)
            endif
         end do
         dt_cfl_all(i)=dt_growth
         dt_growth=min(dt_growth,dt-time_growth)

         if(dtcontrol_growth>0.0d0)then
            dt_growth=min(dtcontrol_growth*365.25*3600*24/unit_t,dt-time_growth)
            print *,'time',time_growth,'dt', dt_growth, 'full dt', dt
         endif
         !stop
         do idust=1,ndust
            u_prim(i,irhod(idust))=max(u_prim(i,irhod(idust))+drhodt(idust)*dt_growth,u_prim(i,irho)*dust_ratio_min)
         end do
         time_growth=time_growth+dt_growth
         !print *,time_growth, dt_growth,i
         !print *, 'number of iterations', niter_growth,dt_growth, dt
         
      end do
      if(kernel_type>0) print *, 'number of iterations', niter_growth
   endif
   end do
   !$OMP END DO
   !$OMP END PARALLEL
   
 end subroutine dust_growth



! This files contain the dust growth routines.
subroutine dust_growth_stepinski
  use parameters
  use commons
  use units
  use OMP_LIB
  implicit none
  logical :: verbose
  integer :: i,idust,jdust,ipscal
  real(dp) :: new_tstop,new_St




  !$OMP PARALLEL &
  !$OMP DEFAULT(SHARED)&
  !$OMP PRIVATE(i,idust,ipscal)    
  
  !$OMP DO 
  do i=1,ncells
  if (active_cell(i)==1) then
     ! Differential velocity loop
     do idust=1,ndust
        u_prim(i,idust_pscal(idust,1))=u_prim(i,idust_pscal(idust,1))*(1.0d0+dt/tcoag(i,idust))
        ! Fragmentation
        if (frag_step)  then
           new_tstop = dsqrt(pi/8) * rhograin * (u_prim(i,idust_pscal(idust,1))/u_prim(i,irhod(idust))) / (q(i,irho) * cs(i))
           new_St = new_tstop * cs(i) / box_l

           if (new_St <= 1) u_prim(i,idust_pscal(idust,1)) = max(u_prim(i,irhod(idust))*smax,min(u_prim(i,irhod(idust))*size_frag_Ormel(i,idust), u_prim(i,idust_pscal(idust,1)))) !The max() part ensures that fragmentation does not produce sizes lower than the initial smax

           if (new_St > 1) then !St can be very high all of a sudden in regions of low gas density. Here, we are in regine III and the collision velocities are different
              if (dv_ormel_step(i,idust) > vfrag) u_prim(i,idust_pscal(idust,1)) = max(u_prim(i,irhod(idust))*smax,u_prim(i,irhod(idust))*size_frag_Ormel(i,idust)) !Shatters and go back to frag threshold
              !else: !St is sufficiently high so that dv_ormel_step(i,idust) < vfrag and thus growth can proceed.
           endif

        endif
         sdust(i,idust) = u_prim(i,idust_pscal(idust,1))/u_prim(i,irhod(idust))
         mdust(i,idust)    = (4./3.*pi*sdust(i,idust)**3.*rhograin)/unit_m !For chemical network


      end do
   endif
   end do
   !$OMP END DO
   !$OMP END PARALLEL
   
 end subroutine dust_growth_stepinski
