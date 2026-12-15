
! This routine performs the predictor operation ! 

! Reference for cylindrical geom :
! The Athena Astrophysical MHD Code in Cylindrical Geometry
! A Proper Discretization of Hydrodynamic Equations in Cylindrical Coordinates for Astrophysical Simulations
subroutine predictor
  use parameters
  use commons
  use units
  use OMP_LIB
  use slope_limiter
  implicit none
  integer  :: i,ix,iy,icell,iymin,iymax,idust,il,ir
  integer  :: ixx,iyy
  integer  :: ivar,idim,ix0,iy0
  real(dp) :: slope_lft,slope_rgt,slope_lim,barotrop,cs_eos,ddxp,ddxm,dx_loc
  real(dp) :: drx,dry,dpx,dpy,dux,duy,dvx,dvy,dwx,dwy,r_rho,u,v,w,p,sr0,sp0,su0,sv0,sw0,dcen,dsgn,dlim,slop,radius_polar
  real(dp) :: Pd,dPd

  real(dp) :: dBx_x,dBy_x,dBz_x,Bx,By,Bz,sBx,sBy,sBz,B_norm,total_dust_current_x,total_dust_current_y,total_dust_current_z,derivative_total_dust_current_x,derivative_total_dust_current_y,derivative_total_dust_current_z
  real(dp) :: dB_norm, dBx_over_Bnorm, dBy_over_Bnorm, dBz_over_Bnorm,dbybz,dbxby,dbxbz,deta_a,deta_h,deta_o,dzd
  real(dp) :: total_nd_zd_vx,total_nd_zd_vy,total_nd_zd_vz,vx_derivative_total_nd_zd,vy_derivative_total_nd_zd,vz_derivative_total_nd_zd
  real(dp) :: vz_derivative_total_nd_zd_eta_o,vy_derivative_total_nd_zd_eta_o,vx_derivative_total_nd_zd_eta_h,vy_derivative_total_nd_zd_eta_h,vz_derivative_total_nd_zd_eta_h,vx_derivative_total_nd_zd_eta_a,vy_derivative_total_nd_zd_eta_a,vz_derivative_total_nd_zd_eta_a
  real(dp) :: dHall_i,dni,dne,dB_over_hall,dndzd_over_ni,nd_zd_over_ni,deta_Hall_y,deta_Hall_z,dJy,dJz,dJdx_tot,dJdy_tot,dJdz_tot,db_unit_x,db_unit_y,db_unit_z
  integer  :: irho_spe,ivx_spe,ivy_spe,ivz_spe,ipscal,iPd_spe 


  real(dp), dimension(:,:,:),allocatable :: dq
  if(static) return


  ! Initialise to zero
  allocate(dq(1:ncells,1:nvar,1:ndim))

  dq    = 0.0d0
  qp    = 0.0d0
  qm    = 0.0d0

  ! Computes primitive variables
  !$OMP PARALLEL &
  !$OMP DEFAULT(SHARED)&
  !$OMP PRIVATE(i,il,ir,ivar,ipscal,ix,iy,idim,ix0,iy0,irho_spe,ivx_spe,ivy_spe,ivz_spe,idust,slope_lft,slope_rgt,ddxp,ddxm,drx,dry,dpx,dpy,dux,duy,dvx,dvy,dwx,dwy,r_rho,u,v,w,p,sr0,sp0,su0,sv0,sw0,radius_polar,dBx_x,dBy_x,dBz_x,Bx,By,Bz,sBx,sBy,sBz,B_norm,total_dust_current_x,total_dust_current_y,total_dust_current_z,derivative_total_dust_current_x,derivative_total_dust_current_y,derivative_total_dust_current_z,dB_norm, dBx_over_Bnorm, dBy_over_Bnorm, dBz_over_Bnorm,dbybz,dbxby,db_unit_x,db_unit_y,db_unit_z,dbxbz,deta_a,deta_h,deta_o,dzd,total_nd_zd_vx,total_nd_zd_vy,total_nd_zd_vz,vx_derivative_total_nd_zd,vy_derivative_total_nd_zd,vz_derivative_total_nd_zd,vz_derivative_total_nd_zd_eta_o,vy_derivative_total_nd_zd_eta_o,vx_derivative_total_nd_zd_eta_h,vy_derivative_total_nd_zd_eta_h,vz_derivative_total_nd_zd_eta_h,vx_derivative_total_nd_zd_eta_a,vy_derivative_total_nd_zd_eta_a,vz_derivative_total_nd_zd_eta_a,nd_zd_over_ni,dHall_i,dni,dne,dB_over_hall,dndzd_over_ni)
  drx   = 0.0d0 
  dpx   = 0.0d0  
  dry   = 0.0d0 
  dpy   = 0.0d0
  duy   = 0.0d0
  dvx   = 0.0d0
  dvy   = 0.0d0
  dwx   = 0.0d0
  dwy   = 0.0d0
  u     = 0.0d0
  v     = 0.0d0
  w     = 0.0d0
  dBx_x = 0.0d0
  dBy_x = 0.0d0
  dBz_x = 0.0d0
  Bx    = 0.0d0
  By    = 0.0d0
  Bz    = 0.0d0
  sBx   = 0.0d0
  sBy   = 0.0d0
  sBz   = 0.0d0
  B_norm = 0.0d0
  dB_norm = 0.0d0
  dBx_over_Bnorm = 0.0d0
  dBy_over_Bnorm = 0.0d0
  dBz_over_Bnorm = 0.0d0
  dbybz = 0.0d0
  dbxby = 0.0d0
  dbxbz = 0.0d0
  db_unit_x = 0.0d0
  db_unit_y = 0.0d0
  db_unit_z = 0.0d0
  deta_a = 0.0d0
  deta_h = 0.0d0
  deta_o = 0.0d0
  dzd = 0.0d0




  !$OMP DO
  do i=1,ncells
    if(active_cell_predictor(i)==1) then
      ix=ixx(i)
      iy=iyy(i)

      radius_polar=1.0d0     
#if GEOM==2
      radius_polar=radii_c(i)
#endif
#if GEOM==4
      radius_polar=1.0d0
#endif  
    if(slope_type>0) then
    do ivar = 1, nvar
            il = icell(ix-1,iy)
            ir = icell(ix+1,iy)
            dq(i,ivar,1) = slope_limit(2.0d0*(q(i,ivar) - q(il,ivar))/(dx(i,1)+dx(il,1)),2.0d0*(q(ir,ivar) - q(i,ivar))/(dx(ir,1)+dx(i,1)))
#if NY>1
            il = icell(ix,iy-1)
            ir = icell(ix,iy+1)
            dq(i,ivar,2) = slope_limit(2.0d0*(q(i,ivar) - q(il,ivar))/(dx(i,2)+dx(il,2)),2.0d0*(q(ir,ivar) - q(i,ivar))/(dx(ir,2)+dx(i,2)))/radius_polar
#endif   
    end do
    endif

      r_rho = q(i,irho)
      u     = q(i,ivx)
      dux   = dq(i,ivx,1)
      drx   = dq(i,irho,1)
      w     = q(i,ivz)
      dwx   = dq(i,ivz,1)
      v     = q(i,ivy)
      dvx   = dq(i,ivy,1)
      p     = q(i,iP)
      dPx   = dq(i,iP,1)
      if(iso_cs==1) then
       P     = q(i,irho)*cs(i)**2
       dPx   = dq(i,irho,1)*cs(i)**2
      endif 
#if NY>1
      duy   = dq(i,ivx,2)
      dry   = dq(i,irho,2)
      dvy   = dq(i,ivy,2)
      dpy   = dq(i,iP,2)
      dwy   = dq(i,ivz,2)
      if(iso_cs==1) then
        dPy   = dq(i,irho,2)*cs(i)**2
      endif
#endif
      

#if MHD==1
      Bx       = q(i,iBx)
      By       = q(i,iBy)
      Bz       = q(i,iBz)
      dBx_x    = dq(i,iBx,1)
      dBy_x    = dq(i,iBy,1)
      dBz_x    = dq(i,iBz,1)
      B_norm = dsqrt(Bx**2+By**2+Bz**2)
      dB_norm = (2*Bx*dBx_x+2*By*dBy_x+2*Bz*dBz_x)/(2*SQRT(Bx**2+By**2+Bz**2))

#if NDUST>0

       if (dusty_nonideal_MHD_no_electron) then
          dHall_i = slope_limit(2.0d0*(Hall_i(i) - Hall_i(il))/(dx(i,1)+dx(il,1)),2.0d0*(Hall_i(ir) - Hall_i(i))/(dx(ir,1)+dx(i,1))) !ion Hall factor

          dB_over_hall = (dB_norm*Hall_i(i)-B_norm*dHall_i)/Hall_i(i)**2 !Initialize Hall_i =/ 0 to avoid Nan at first timestep

        
          deta_Hall_y = slope_limit(2.0d0*(abs(eta_eff_Hall_y(i)) - abs(eta_eff_Hall_y(il)))/(dx(i,1)+dx(il,1)),2.0d0*(abs(eta_eff_Hall_y(ir)) - abs(eta_eff_Hall_y(i)))/(dx(ir,1)+dx(i,1))) !Hall resistivity
          deta_Hall_z = - deta_Hall_y
                
          dJy = slope_limit(2.0d0*(abs(Jy(i)) - abs(Jy(il)))/(dx(i,1)+dx(il,1)),2.0d0*(abs(Jy(ir)) - abs(Jy(i)))/(dx(ir,1)+dx(i,1))) !Total current
          dJz = slope_limit(2.0d0*(abs(Jz(i)) - abs(Jz(il)))/(dx(i,1)+dx(il,1)),2.0d0*(abs(Jz(ir)) - abs(Jz(i)))/(dx(ir,1)+dx(i,1)))


      endif


        if (dusty_nonideal_MHD) then

            dJy = slope_limit(2.0d0*(Jy(i) - Jy(il))/(dx(i,1)+dx(il,1)),2.0d0*(Jy(ir) - Jy(i))/(dx(ir,1)+dx(i,1))) !Total current
            dJz = slope_limit(2.0d0*(Jz(i) - Jz(il))/(dx(i,1)+dx(il,1)),2.0d0*(Jz(ir) - Jz(i))/(dx(ir,1)+dx(i,1)))


            dJdx_tot = slope_limit(2.0d0*(Jdx_tot(i) - Jdx_tot(il))/(dx(i,1)+dx(il,1)),2.0d0*(Jdx_tot(ir) - Jdx_tot(i))/(dx(ir,1)+dx(i,1))) !Total dust current

            dJdy_tot = slope_limit(2.0d0*(Jdy_tot(i) - Jdy_tot(il))/(dx(i,1)+dx(il,1)),2.0d0*(Jdy_tot(ir) - Jdy_tot(i))/(dx(ir,1)+dx(i,1))) !Total dust current

            dJdz_tot = slope_limit(2.0d0*(Jdz_tot(i) - Jdz_tot(il))/(dx(i,1)+dx(il,1)),2.0d0*(Jdz_tot(ir) - Jdz_tot(i))/(dx(ir,1)+dx(i,1))) !Total dust current


            db_unit_x = slope_limit(2.0d0*(b_unit_x(i) - b_unit_x(il))/(dx(i,1)+dx(il,1)),2.0d0*(b_unit_x(ir) - b_unit_x(i))/(dx(ir,1)+dx(i,1))) 
            db_unit_y = slope_limit(2.0d0*(b_unit_y(i) - b_unit_y(il))/(dx(i,1)+dx(il,1)),2.0d0*(b_unit_y(ir) - b_unit_y(i))/(dx(ir,1)+dx(i,1))) 
            db_unit_z = slope_limit(2.0d0*(b_unit_z(i) - b_unit_z(il))/(dx(i,1)+dx(il,1)),2.0d0*(b_unit_z(ir) - b_unit_z(i))/(dx(ir,1)+dx(i,1))) 

            dbxbz = db_unit_x*b_unit_z(i) + b_unit_x(i)*db_unit_z
            dbxby = db_unit_x*b_unit_y(i) + b_unit_x(i)*db_unit_y
            dbybz = db_unit_y*b_unit_z(i) + b_unit_y(i)*db_unit_z

        endif

#endif        


#endif

!Cartesian geometry
#if GE0M==0
      sr0    = -u*drx-v*dry - (dux+dvy)*r_rho
      sp0    = -u*dpx-v*dpy - (dux+dvy)*gamma*p
      su0    = -u*dux-v*duy - (dpx        )/r_rho
      sv0    = -u*dvx-v*dvy - (dpy        )/r_rho
      sw0    = -u*dwx-v*dwy
#endif

!Spherical geometry
#if GEOM==1
      sr0    = -u*drx-v*dry - (dux+dvy)*r_rho     - r_rho*u/radii_c(i)
      sp0    = -u*dpx-v*dpy - (dux+dvy)*gamma*p
      su0    = -u*dux-v*duy - (dpx        )/r_rho
      sv0    = -u*dvx-v*dvy - (dpy        )/r_rho
      sw0    = -u*dwx-v*dwy
#endif       

!Disk (face-on) geometry
#if GEOM==2
      sr0    = -u*drx-v*dry - (dux+dvy)*r_rho      - r_rho*u    / radius_polar
      sp0    = -u*dpx-v*dpy - (dux+dvy)*gamma*p    - gamma*p*u  / radius_polar 
      su0    = -u*dux-v*duy - (dpx        )/r_rho  + (v**2.)    / radius_polar
      sv0    = -u*dvx-v*dvy - (dpy        )/r_rho  - u*v        / radius_polar
      sw0    = -u*dwx-v*dwy
#endif


!Disk (edge-on) geometry 
#if GEOM==4
      sr0    = -u*drx-v*dry - (dux+dvy)*r_rho      - r_rho*u    / radii_c(i)
      sp0    = -u*dpx-v*dpy - (dux+dvy)*gamma*p    - gamma*p*u  / radii_c(i)
      su0    = -u*dux-v*duy - (dpx        )/r_rho  + (w**2.)    / radii_c(i)
      sv0    = -u*dvx-v*dvy - (dpy        )/r_rho  
      sw0    = -u*dwx-v*dwy - u*w        / radii_c(i)
#endif

#if MHD==1
!If no dust, couple B to the gas
#if NDUST==0
    sBy   = -u*dBy_x + Bx*dvx - By*dux
    sBz   = -u*dBz_x + Bx*dwx - Bz*dux
    su0   = su0 - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x/r_rho) 
    sv0   = sv0 + 1/(4*pi)*(Bx*dBy_x/r_rho)
    sw0   = sw0 + 1/(4*pi)*(Bx*dBz_x/r_rho)
#endif
#if NDUST>0
    if (ideal_MHD .or. dusty_nonideal_MHD) then !Recouple too gas even in presence of dust
    !if (ideal_MHD) then !Recouple too gas even in presence of dust


        sBy   = -u*dBy_x + Bx*dvx - By*dux
        sBz   = -u*dBz_x + Bx*dwx - Bz*dux
        su0   = su0 - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x/r_rho)
        sv0   = sv0 + 1/(4*pi)*(Bx*dBy_x/r_rho)
        sw0   = sw0 + 1/(4*pi)*(Bx*dBz_x/r_rho)
    endif
#endif
#endif

#if GRAVITY==1
#if NY==1
     !Gravity source term in 1D
     su0 = su0 + (-Mc(i)/(radii_c(i)**2.+(l_soft/unit_l)**2.))
#endif
#endif      
    
    ! if(force_kick) then
    !     su0    = su0 + force(i,1)
    !     sv0    = sv0 + force(i,2)
    !     sw0    = sw0 + force(i,3)
    ! endif


    !direction x
    dx_loc=dx(i,1)
    qm(i,irho,1)   = r_rho     + half*dt*sr0  + half*drx   *dx_loc
    qm(i,ivx,1)    = u         + half*dt*su0  + half*dux   *dx_loc
    qm(i,iP,1)     = max(p     + half*dt*sP0  + half*dpx   *dx_loc,smallP)
    qm(i,ivy,1)    = v         + half*dt*sv0  + half*dvx   *dx_loc
    qm(i,ivz,1)    = w         + half*dt*sw0  + half*dwx   *dx_loc 
    qp(i,irho,1)   =r_rho      + half*dt*sr0  - half*drx   *dx_loc
    qp(i,ivx,1)    = u         + half*dt*su0  - half*dux   *dx_loc
    qp(i,iP,1)     = max(p     + half*dt*sP0  - half*dpx   *dx_loc,smallP)
    qp(i,ivy,1)    = v         + half*dt*sv0  - half*dvx   *dx_loc
    qp(i,ivz,1)    = w         + half*dt*sw0  - half*dwx   *dx_loc

    ! direction y
#if NY>1
    dx_loc=radius_polar*dx(i,2)
    qm(i,irho,2)   = r_rho     + half*dt*sr0  + half*dry   *dx_loc
    qm(i,ivx,2)    = u         + half*dt*su0  + half*duy   *dx_loc
    qm(i,iP,2)     = max(p     + half*dt*sP0  + half*dpy   *dx_loc,smallP)
    qm(i,ivy,2)    = v         + half*dt*sv0  + half*dvy   *dx_loc
    qm(i,ivz,2)    = w         + half*dt*sw0  + half*dwy   *dx_loc 
    qp(i,irho,2)   = r_rho     + half*dt*sr0  - half*dry   *dx_loc
    qp(i,ivx,2)    = u         + half*dt*su0  - half*duy   *dx_loc
    qp(i,iP,2)     = max(p     + half*dt*sP0  - half*dpy   *dx_loc,smallP)
    qp(i,ivy,2)    = v         + half*dt*sv0  - half*dvy   *dx_loc
    qp(i,ivz,2)    = w         + half*dt*sw0  - half*dwy   *dx_loc
 
#endif

    ! Dust terms: same remark as for the gas
#if NDUST>0

      do idust=1,ndust
        irho_spe = irhod(idust)
        ivx_spe  = ivdx(idust)
        ivy_spe  = ivdy(idust) 
        ivz_spe  = ivdz(idust)

        r_rho = q(i,irho_spe)
        u     = q(i,ivx_spe)
        dux   = dq(i,ivx_spe,1)
        drx   = dq(i,irho_spe,1)
        v     = q(i,ivy_spe)
        dvx   = dq(i,ivy_spe,1)
        w     = q(i,ivz_spe)
        dwx   = dq(i,ivz_spe,1)
#if DUST_PRESSURE==1
            iPd_spe = iPd(idust)
            Pd     = q(i,iPd_spe)
            dPd   = dq(i,iPd_spe,1) !Implemented only in 1D and cartesian geometry (isothermal transformation)
            if (iso_cs==1) then 
                Pd = q(i,irho_spe)*(delta_dust_cs(i,idust)*cs(i))**2
                dPd = dq(i,irho_spe,1)*(delta_dust_cs(i,idust)*cs(i))**2
            endif
#endif
#if NY>1   
        dry   = dq(i,irho_spe,2)   
        duy   = dq(i,ivx_spe,2)  
        dvy   = dq(i,ivy_spe,2)
        dwy   = dq(i,ivz_spe,2)
#endif
        sr0    = -u*drx-v*dry - (dux+dvy)*r_rho
#if GEOM==1
        !Spherical geometry source term
        sr0    = sr0-r_rho*u/radii_c(i)
#endif

        su0    = -u*dux-v*duy    
#if DUST_PRESSURE==1
        su0  = -u*dux-v*duy - (dPd       )/r_rho  
#endif 
        sv0    = -u*dvx-v*dvy 
        sw0    = -u*dwx-v*dwy

#if GEOM==2
        !Polar geometry source terms
        sr0    = sr0 - r_rho*u/radius_polar
        su0    = su0 + v**2.  /radius_polar
        sv0    = sv0 - u*v    /radius_polar
#endif

#if GEOM==4
        !Polar geometry source terms -- TODO add the missing source terms
        sr0    = sr0 - r_rho*u/radii_c(i)
        su0    = su0 + w**2.  /radii_c(i)
        sw0    = sw0 - u*w    /radii_c(i)
#endif

#if MHD==1
!Valid only for GEOM==0 since the s are overwritten

!!!If ideal_MHD or dusty_nonideal_MHD, there is nothing more to do. No magnetic terms in the flux!!!



    if (ideal_MHD .eqv. .false.) then 

    !By default, if MHD==1 and ideal_MHD .eqv. .false., then B coupled to the dust fluid. Addition terms and the multifluid case are treated a bit further in the code.
        if (idust==i_coupled_species) then

            su0   = -u*dux-v*duy - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x)

#if DUST_PRESSURE==1
                su0   = -u*dux-v*duy - (dPd)/r_rho - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x)
#endif
       
            sv0   = -u*dvx-v*dvy + 1/(4*pi)*(Bx*dBy_x/r_rho)
            sw0   = -u*dwx-v*dwy + 1/(4*pi)*(Bx*dBz_x/r_rho)

        endif


        !Within the dusty_nonideal_MHD_no_electron setup, the dust fluid has conservative magnetic forces in its momentum equation.
        if (dusty_nonideal_MHD_no_electron) then 

            if (idust==i_coupled_species) then


                su0   = -u*dux-v*duy - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x)
#if DUST_PRESSURE==1
                su0   = -u*dux-v*duy - (dPd)/r_rho - 1/(4*pi)*(By/r_rho*dBy_x - Bz/r_rho*dBz_x - Bx*dBx_x/r_rho + 2.0d0*Bx*dBx_x)
#endif
                sv0   = -u*dvx-v*dvy + 1/(4*pi)*(Bx*dBy_x/r_rho)
                sw0   = -u*dwx-v*dwy + 1/(4*pi)*(Bx*dBz_x/r_rho)
       
            endif    
        endif
    endif

#endif


#if GRAVITY==1
#if NY==1
        !Gravity source term in 1D
        su0=su0+(-Mc(i)/(radii_c(i)**2.+(l_soft/unit_l)**2.))
#endif
#endif   

    ! if(force_kick) then
    !     su0    = su0 + force_dust(i,1,idust)
    !     sv0    = sv0 + force_dust(i,2,idust)
    !     sw0    = sw0 + force_dust(i,3,idust)
    ! endif

    !Direction x
    dx_loc=dx(i,1)
    qm(i,irho_spe,1)   = r_rho     + half*dt*sr0  + half*drx   *dx_loc
    qm(i,ivx_spe,1)    = u         + half*dt*su0  + half*dux   *dx_loc
    qm(i,ivy_spe,1)    = v         + half*dt*sv0  + half*dvx   *dx_loc
    qm(i,ivz_spe,1)    = w         + half*dt*sw0  + half*dwx   *dx_loc 
    qp(i,irho_spe,1)   = r_rho     + half*dt*sr0  - half*drx   *dx_loc
    qp(i,ivx_spe,1)    = u         + half*dt*su0  - half*dux   *dx_loc
    qp(i,ivy_spe,1)    = v         + half*dt*sv0  - half*dvx   *dx_loc
    qp(i,ivz_spe,1)    = w         + half*dt*sw0  - half*dwx   *dx_loc


#if DUST_PRESSURE==1
        if(iso_cs==1) then

            qp(i,iPd_spe,1)   = (delta_dust_cs(i,idust)*cs(i))**2*qp(i,irho_spe,1)
            qm(i,iPd_spe,1)   = (delta_dust_cs(i,idust)*cs(i))**2*qm(i,irho_spe,1)
        endif
#endif

    !direction y
#if NY>1
    dx_loc=radius_polar*dx(i,2)
    qm(i,irho_spe,2)   = r_rho     + half*dt*sr0  + half*dry   *dx_loc
    qm(i,ivx_spe,2)    = u         + half*dt*su0  + half*duy   *dx_loc
    qm(i,ivy_spe,2)    = v         + half*dt*sv0  + half*dvy   *dx_loc
    qm(i,ivz_spe,2)    = w         + half*dt*sw0  + half*dwy   *dx_loc 
    qp(i,irho_spe,2)   = r_rho     + half*dt*sr0  - half*dry   *dx_loc
    qp(i,ivx_spe,2)    = u         + half*dt*su0  - half*duy   *dx_loc
    qp(i,ivy_spe,2)    = v         + half*dt*sv0  - half*dvy   *dx_loc
    qp(i,ivz_spe,2)    = w         + half*dt*sw0  - half*dwy   *dx_loc

#endif

#if NDUSTPSCAL>0
    do ipscal= 1, ndustpscal
        r_rho = q(i,idust_pscal(idust,ipscal))

        drx   = dq(i,idust_pscal(idust,ipscal),1)
#if NY>1
        dry   = dq(i,idust_pscal(idust,ipscal),2)
#endif

        sr0   = -u*drx-v*dry 

#if GEOM==2
        !Polar geometry source terms
        sr0    = sr0 - r_rho*u/radius_polar
#endif
#if GEOM==4
        !Polar geometry source terms
        sr0    = sr0 - r_rho*u/radii_c(i)
#endif
        ! Direction x

        dx_loc=dx(i,1)
        qm(i,idust_pscal(idust,ipscal),1)   = r_rho + half*dt*sr0  + half*drx   *dx_loc
        qp(i,idust_pscal(idust,ipscal),1)   = r_rho + half*dt*sr0  - half*drx   *dx_loc
        
        ! Direction y
#if NY>1
       dx_loc=radius_polar*dx(i,2)
       qm(i,idust_pscal(idust,ipscal),2)   = r_rho + half*dt*sr0  + half*dry   *dx_loc
       qp(i,idust_pscal(idust,ipscal),2)   = r_rho + half*dt*sr0  - half*dry   *dx_loc
#endif
    end do
#endif

      end do !dust loop
#endif


!------------------------------------------
!------------------------------------------
!Now we deal with the induction equation
!------------------------------------------
!------------------------------------------

#if MHD==1

#if NDUST==0

      r_rho = q(i,irho)
      u     = q(i,ivx)
      dux   = dq(i,ivx,1)
      drx   = dq(i,irho,1)
      w     = q(i,ivz)
      dwx   = dq(i,ivz,1)
      v     = q(i,ivy)
      dvx   = dq(i,ivy,1)

    sBy   = -u*dBy_x + Bx*dvx - By*dux
    sBz   = -u*dBz_x + Bx*dwx - Bz*dux

#endif


#if NDUST>0

    if (ideal_MHD .eqv. .true.) then

      r_rho = q(i,irho)
      u     = q(i,ivx)
      dux   = dq(i,ivx,1)
      drx   = dq(i,irho,1)
      w     = q(i,ivz)
      dwx   = dq(i,ivz,1)
      v     = q(i,ivy)
      dvx   = dq(i,ivy,1)

    sBy   = -u*dBy_x + Bx*dvx - By*dux
    sBz   = -u*dBz_x + Bx*dwx - Bz*dux

    endif


    if (ideal_MHD .eqv. .false.) then

        idust = i_coupled_species


        irho_spe = irhod(idust)
        ivx_spe  = ivdx(idust)
        ivy_spe  = ivdy(idust) 
        ivz_spe  = ivdz(idust)

        r_rho = q(i,irho_spe)
        u     = q(i,ivx_spe)
        dux   = dq(i,ivx_spe,1)
        drx   = dq(i,irho_spe,1)
        v     = q(i,ivy_spe)
        dvx   = dq(i,ivy_spe,1)
        w     = q(i,ivz_spe)
        dwx   = dq(i,ivz_spe,1)

        sBy   = -u*dBy_x + Bx*dvx - By*dux
        sBz   = -u*dBz_x + Bx*dwx - Bz*dux

        if (dusty_nonideal_MHD_no_electron .eqv. .true.) then !A single grain only



            sBy = -(u*dBy_x + By*dux) + Bx*dvx !"ideal term" with dust velocities.
            !sBy = sBy + B_norm/Hall_i(i)*(-dwx + dq(i,ivz,1)) 
            sBy = sBy + dB_over_hall*(w - q(i,ivz)) + B_norm/Hall_i(i)*(dwx - dq(i,ivz,1)) 


            !!change signs for extra non-ideal term
            sBz =  -(u*dBz_x + Bz*dux) + Bx*dwx !"ideal term" 
            sBz = sBz - dB_over_hall*(v - q(i,ivy)) - B_norm/Hall_i(i)*(dvx - dq(i,ivy,1))
            !sBz = sBz - B_norm/Hall_i(i)*(-dvx + dq(i,ivy,1)) 

            !Hall effect as conservative term

            if (Hall_effect) then
                sBy = sBy - (deta_Hall_y*Jy(i) + dJy*eta_eff_Hall_y(i))
                sBz = sBz + (deta_Hall_z*Jz(i) + dJz*eta_eff_Hall_z(i))
            endif


        endif



        if (dusty_nonideal_MHD .eqv. .true.) then !With electrons and NDUST grains

            sBy = -(q(i,ivx)*dBy_x + By*dq(i,ivx,1)) + Bx*dq(i,ivy,1) !"ideal term" with the GAS velocities!
            sBz =  -(q(i,ivx)*dBz_x + Bz*dq(i,ivx,1)) + Bx*dq(i,ivz,1) !"ideal term" 


            !Ohm
            sBy = sBy - clight*eta_o(i)*dJdz_tot
            sBz = sBz + clight*eta_o(i)*dJdy_tot

            !AD
            sBy = sBy - clight*eta_a(i)*( (2*b_unit_x(i)*db_unit_x + 2*b_unit_y(i)*db_unit_y)*Jdz_tot(i) + (b_unit_x(i)**2 + b_unit_y(i)**2)*dJdz_tot )
            sBy = sBy + clight*eta_a(i)*(dbxbz*Jdx_tot(i) + b_unit_x(i)*b_unit_z(i)*dJdx_tot)       
            sBy = sBy + clight*eta_a(i)*(dbybz*Jdy_tot(i) + b_unit_y(i)*b_unit_z(i)*dJdy_tot) 
            sBy = sBy - clight**2/(4*pi)*eta_a(i)*(dbybz*Jy(i) + b_unit_y(i)*b_unit_z(i)*dJy)

            sBz = sBz + clight*eta_a(i)*( (2*b_unit_x(i)*db_unit_x + 2*b_unit_z(i)*db_unit_z)*Jdy_tot(i) + (b_unit_x(i)**2 + b_unit_z(i)**2)*dJdy_tot )
            sBz = sBz - clight*eta_a(i)*(dbxby*Jdx_tot(i) + b_unit_x(i)*b_unit_y(i)*dJdx_tot)       
            sBz = sBz - clight*eta_a(i)*(dbybz*Jdz_tot(i) + b_unit_y(i)*b_unit_z(i)*dJdz_tot) 
            sBz = sBz + clight**2/(4*pi)*eta_a(i)*(dbybz*Jz(i) + b_unit_y(i)*b_unit_z(i)*dJz)

            if (Hall_effect) then
                sBy = sBy - clight*eta_H(i)*(db_unit_y*Jdx_tot(i) + b_unit_y(i)*dJdx_tot)
                sBy = sBy + clight*eta_H(i)*(db_unit_x*Jdy_tot(i) + b_unit_x(i)*dJdy_tot)
                sBy = sBy  - clight**2/(4*pi)*eta_H(i)*(db_unit_x*Jy(i) + b_unit_x(i)*dJy)

                sBz = sBz - clight*eta_H(i)*(db_unit_z*Jdx_tot(i) + b_unit_z(i)*dJdx_tot)
                sBz = sBz + clight*eta_H(i)*(db_unit_x*Jdz_tot(i) + b_unit_x(i)*dJdz_tot)
                sBz = sBz  - clight**2/(4*pi)*eta_H(i)*(db_unit_x*Jz(i) + b_unit_x(i)*dJz)

            endif


        endif
   endif 
#endif



    do idim=1,ndim
        ddxm = dx(i,idim)
        ddxp = dx(i,idim)
#if GEOM==1 
        !THis is a correction for log grids dx_l =!= dx_r
#if NY==1
        ddxm=dx_l_cell(i)
        ddxp=dx_r_cell(i)
#endif
#endif

        qm(i,iBx,idim)    = q(i,iBx)     + half*dt*sBx + half*dq(i,iBx,idim)  * ddxm 
        qm(i,iBy,idim)    = q(i,iBy)     + half*dt*sBy + half*dq(i,iBy,idim)  * ddxm 
        qm(i,iBz,idim)    = q(i,iBz)     + half*dt*sBz + half*dq(i,iBz,idim)  * ddxm 
        qp(i,iBx,idim)    = q(i,iBx)     + half*dt*sBx - half*dq(i,iBx,idim)  * ddxp
        qp(i,iBy,idim)    = q(i,iBy)     + half*dt*sBy - half*dq(i,iBy,idim)  * ddxp
        qp(i,iBz,idim)    = q(i,iBz)     + half*dt*sBz - half*dq(i,iBz,idim)  * ddxp

    end do
#endif
! We recompute the thermal pressure if we don't solve for the NRJ equation
if(iso_cs==1) then
    do idim =1,ndim
        qp(i,iP,idim)   = cs(i)**2*qp(i,irho,idim)
        qm(i,iP,idim)   = cs(i)**2*qm(i,irho,idim)


    end do
end if
if(non_standard_eos==1) then
    do idim=1,ndim
        qp(i,iP,idim)   = cs_eos(barotrop(qp(i,irho,idim)))**2*qp(i,irho,idim)
        qm(i,iP,idim)   = cs_eos(barotrop(qm(i,irho,idim)))**2*qm(i,irho,idim)
   end do
end if
end if !End of very first if loop
end do !End of very first do loop (i)
  !$OMP END DO

  !$OMP END PARALLEL
  deallocate(dq)

#if GRAVITY==1  
  call mtot
#endif 

end subroutine predictor


! This is the Riemmann solver : llf + Godunov scheme
subroutine add_delta_u
  use parameters
  use commons
  use units
  use OMP_LIB

  implicit none
  integer :: i,idust,ivar,ix,iy,il,ily,icell
  integer :: ixx,iyy

  real(dp), dimension(1:nvar) :: qleft,qright,flx
  real(dp) :: csr,csl,barotrop,cs_eos


  if(static) return

  flux       = 0.0d0
! #if GEOM==2
!     allocate(source_loc(1:ncells,1:nvar))
!     source_loc=0.0d0
! #endif

  !$OMP PARALLEL &
  !$OMP DEFAULT(SHARED)&
  !$OMP PRIVATE(i,idust,ivar,ix,iy,il,ily,qleft,qright,flx,csr,csl)
  !$OMP DO
  do i = 1, ncells
    if(active_cell_predictor(i)==1) then

#if NY==1
    if(active_cell(i)==1 .or. active_cell(max(i-1,1))==1) then !Working with i = 2 (first ghost cell), leads to a call to il - 1 = i - 2 = 0 in the solvers (solve_wrapper). We thus use this trick (work in 1D only).
#endif
      ix=ixx(i)
      iy=iyy(i)

      !First direction x
      il = icell(ix-1,iy)
      do ivar=1,nvar
            qleft(ivar)  = qm(il,ivar,1)
            qright(ivar) = qp(i,ivar,1)
            flx(ivar)    = 0.0d0
      end do

      if(iso_cs==1) then
            csl=cs(il)
            csr=cs(i)
      else if(non_standard_eos==1) then
            csl=cs_eos(barotrop(qleft(irho)))
            csr=cs_eos(barotrop(qright(irho)))
      else      
          csl=sqrt(gamma*qleft(iP)/qleft(irho))
          csr=sqrt(gamma*qright(iP)/qright(irho))
      endif

      call solve_wrapper(qleft,qright,flx,csl,csr,1,i)

      do ivar=1,nvar
            flux(i,ivar,1)=flx(ivar) 
      end do

    ! Then direction y
#if NY>1
    il = icell(ix,iy-1)

        do ivar=1,nvar
            qleft(ivar)  = qm(il,ivar,2)
            qright(ivar) = qp(i,ivar, 2)
            flx(ivar)    = 0.0d0
        end do

        if(iso_cs==1) then
            csl = cs(il)
            csr = cs(i)
        else if(non_standard_eos==1) then

            csl = cs_eos(barotrop(qleft(irho)))
            csr = cs_eos(barotrop(qright(irho)))

        else      

          csl = sqrt(gamma*qleft(iP)/qleft(irho))
          csr = sqrt(gamma*qright(iP)/qright(irho))
          
        endif

        call solve_wrapper(qleft,qright,flx,csl,csr,2,i)

        do ivar=1,nvar
            flux(i,ivar,2)=flx(ivar) 
        end do
#endif

#if NY==1
    endif !end of if loop set at line 694
#endif

    end if
  end do
  !$OMP END DO
  !$OMP BARRIER

  !Update state vector 
  !$OMP DO
  do i=1,ncells
    if(active_cell(i)==1) then
        ix = ixx(i)
        iy = iyy(i)
#if NY==1
        il  = icell(ix+1,iy) !It is confusing to call il the cell to the right (ix + 1)
        ! 1D case
        do ivar = 1, nvar
            u_prim(i,ivar)=u_prim(i,ivar)+(flux(i,ivar,1)*surf(i,1)-flux(il,ivar,1)*surf(il,1))/vol(i)*dt
        end do
#endif
#if NY>1
        ! 2D case : we do both fluxes at the same time to be more efficient
        il  = icell(ix+1,iy)
        ily = icell(ix,iy+1)
        do ivar = 1, nvar
              u_prim(i,ivar)=u_prim(i,ivar) + (flux(i,ivar,1)*surf(i,1)-flux(il,ivar,1)*surf(il,1))  /vol(i)*dt&
              &                             + (flux(i,ivar,2)*surf(i,2)-flux(ily,ivar,2)*surf(ily,2))/vol(i)*dt
        end do
#endif

      endif
    end do

  !$OMP END DO
  !$OMP END PARALLEL


! #if GEOM==2
!   deallocate(source_loc)
! #endif

end subroutine add_delta_u







subroutine solve_wrapper(qleft,qright,flx,csl,csr,idim,i)
 use hydro_solvers
 use parameters
 use commons

 implicit none

 real(dp),dimension(1:nvar),intent(in) :: qright,qleft
 real(dp),dimension(1:nvar),intent(inout) :: flx
 real(dp) :: csl,csr

 integer  :: idim,i


 ! First the gas
#if SOLVER==0        
    call solver_llf(qleft,qright,flx,csl,csr,idim,i)
#endif
#if SOLVER==1       
    call solver_hll(qleft,qright,flx,csl,csr,idim,i)
#endif
#if SOLVER==2        
    call solver_hllc(qleft,qright,flx,csl,csr,idim,i)
#endif

 ! Then the dust

#if NDUST>0

#if SOLVERDUST==0

    call solver_dust_Huang_Bai(qleft,qright,flx,idim,i)

#endif

#if SOLVERDUST==1
    call solver_dust_llf(qleft,qright,flx,idim,i)
#endif

#if SOLVERDUST==2
    call solver_dust_hll(qleft,qright,csl,csr,flx,idim,i)
#endif

#if SOLVERDUST==3
    call solver_common_dust_multifluid_hll(qleft,qright,csl,csr,flx,idim,i)
#endif


#endif

! Then te magnetic field
#if MHD==1
     
#if SOLVERB==0
    call solver_induction_llf(qleft,qright,flx,csl,csr,idim,i)
#endif

#if SOLVERB==1

    call solver_induction_Huang_Bai(qleft,qright,flx,idim,i)
#endif

#if SOLVERB==2
    call solver_induction_hll(qleft,qright,flx,csl,csr,idim,i)
#endif

#if SOLVERB==3
    call solver_common_induction_multifluid_hll(qleft,qright,flx,csl,csr,idim,i)
#endif

#endif
end subroutine solve_wrapper













! ! Old solver

! subroutine predictor
!   use parameters
!   use commons
!   use units
!   use OMP_LIB
!   implicit none
!   integer  :: i,ix,iy,icell,iymin,iymax,idust
!   integer  :: ixx,iyy
!   integer  :: ivar,idim,ix0,iy0
!   real(dp) :: slope_lft,slope_rgt,slope_lim
!   real(dp) :: drx,dry,dpx,dpy,dux,duy,dvx,dvy,dwx,dwy,r_rho,u,v,w,p,sr0,sp0,su0,sv0,sw0,dcen,dsgn,dlim,slop
!   real(dp) :: slope_theta=1.5d0
!   real(dp), dimension(:,:,:),allocatable :: dq
!   real(dp), dimension(:,:)  ,allocatable :: qpred
!   if(static) return


!   ! Initialise to zero
!   allocate(dq(1:ncells,1:nvar,1:ndim))
!   allocate(qpred(1:ncells,1:nvar))

!   dq    = 0.0d0
!   qp    = 0.0d0
!   qm    = 0.0d0
!   ! Computes primitive variables
!   qpred = q
!   !call dust_drag_pred(qpred) ! Predictor step for the drag
!   !$OMP PARALLEL &
!   !$OMP DEFAULT(SHARED)&
!   !$OMP PRIVATE(i,ivar,ix,iy,idim,ix0,iy0,idust,slope_lft,slope_rgt,slop,dcen,dsgn,dlim,drx,dry,dpx,dpy,dux,duy,dvx,dvy,dwx,dwy,r_rho,u,v,w,p,sr0,sp0,su0,sv0,sw0)
  
!   dry = 0.0d0 
!   dpy = 0.0d0
!   duy = 0.0d0
!   dvx = 0.0d0
!   dvy = 0.0d0
!   dwx = 0.0d0
!   dwy = 0.0d0
!   v   = 0.0d0
!   w   = 0.0d0
!   !$OMP DO
!   do i=1,ncells
!     if(active_cell_predictor(i)==1) then
!       ix=ixx(i)
!       iy=iyy(i)

!       ! We compute the slope with a slope limiter
!       ! Note that in cylindrical coordinates all idim=2 derivative are divided by r (r=1 if GEOM=0)
!       if(slope_type==1) then
!       do ivar = 1,nvar
!         slope_lft    = 2.0d0*(q(i,ivar)   - q(icell(ix-1,iy),ivar))/(dx(i,1)+dx(icell(ix-1,iy),1))
!         slope_rgt    = 2.0d0*(q(icell(ix+1,iy),ivar) - q(i,ivar))/(dx(icell(ix+1,iy),1)+dx(i,1))
!         dq(i,ivar,1) = slope_lft
!         if(abs(slope_rgt)<abs(slope_lft)) dq(i,ivar,1) = slope_rgt
!         if(slope_rgt*slope_lft<0.0d0) dq(i,ivar,1) = 0.0d0
! #if NY>1
!         slope_lft    = 2.0d0*(q(i,ivar) - q(icell(ix,iy-1),ivar))/(dx(i,2)+dx(icell(ix,iy-1),2))
!         slope_rgt    = 2.0d0*(q(icell(ix,iy+1),ivar) - q(i,ivar))/(dx(icell(ix,iy+1),2)+dx(i,2))
!         dq(i,ivar,2) = slope_lft
!         if(abs(slope_rgt)<abs(slope_lft)) dq(i,ivar,2) = slope_rgt
!         if(slope_rgt*slope_lft<0.0d0) dq(i,ivar,2) = 0.0d0
! #endif        
!     end do
!       else if (slope_type==2) then ! VL
!       do ivar=1,nvar
!         slope_lft    = 2.0d0*(q(i,ivar)   - q(icell(ix-1,iy),ivar))/(dx(i,1)+dx(icell(ix-1,iy),1))
!         slope_rgt    = 2.0d0*(q(icell(ix+1,iy),ivar) - q(i,ivar))/(dx(icell(ix+1,iy),1)+dx(i,1))
!         dq(i,ivar,1) = 2.0d0*slope_lft*slope_rgt/(slope_lft+slope_rgt)
!         if(slope_rgt*slope_lft<=0.0d0) dq(i,ivar,1) = 0.0d0
! #if NY>1
!         slope_lft    = 2.0d0*(q(i,ivar) - q(icell(ix,iy-1),ivar))/(dx(i,2)+dx(icell(ix,iy-1),2))
!         slope_rgt    = 2.0d0*(q(icell(ix,iy+1),ivar) - q(i,ivar))/(dx(icell(ix,iy+1),2)+dx(i,2))
!         dq(i,ivar,2) = 2.0d0*slope_lft*slope_rgt/(slope_lft+slope_rgt)
!         if(slope_rgt*slope_lft<=0.0d0) dq(i,ivar,2) = 0.0d0
! #endif    
!     end do
!     else if (slope_type==3) then ! Moncen
!      do ivar=1,nvar
!         slope_lft  = 2.0d0*(q(i,ivar)   - q(icell(ix-1,iy),ivar))/(dx(i,1)+dx(icell(ix-1,iy),1))
!         slope_rgt  = 2.0d0*(q(icell(ix+1,iy),ivar) - q(i,ivar))/(dx(icell(ix+1,iy),1)+dx(i,1))
!         dcen = half*(slope_lft+slope_rgt)
!         dsgn = sign(1.0d0,dcen)
!         slop = min(slope_theta*abs(slope_lft),slope_theta*abs(slope_rgt))
!         dlim = slop
!         if((slope_lft*slope_rgt)<=0.0d0)dlim=0.d0
!         dq(i,ivar,1)  = dsgn*min(dlim,abs(dcen))
! #if NY>1
!         slope_lft  = 2.0d0*(q(i,ivar)   - q(icell(ix,iy-1),ivar))/(dx(i,2)+dx(icell(ix,iy-1),2))
!         slope_rgt = 2.0d0*(q(icell(ix,iy+1),ivar) - q(i,ivar))/(dx(icell(ix,iy+1),2)+dx(i,2))
!         dcen = half*(slope_lft+slope_rgt)
!         dsgn = sign(1.0d0,dcen)
!         slop = min(slope_theta*abs(slope_lft),slope_theta*abs(slope_rgt))
!         dlim = slop
!         if((slope_lft*slope_rgt)<=0.0d0)dlim=0.d0
!         dq(i,ivar,2)  = dsgn*min(dlim,abs(dcen))
! #endif    
!      end do
!     endif    
!       r_rho = q(i,irho)
!       u     = q(i,ivx)
!       dux   = dq(i,ivx,1)
!       drx   = dq(i,irho,1)
! #if NY>1
!       v     = q(i,ivy)
!       dvx   = dq(i,ivy,1)
!       duy   = dq(i,ivx,2)
!       dry   = dq(i,irho,2)
!       dvy   = dq(i,ivy,2)
!       dpy   = dq(i,iP,2)

!       w     = q(i,ivz)
!       dwx   = dq(i,ivz,1)
!       dwy   = dq(i,ivz,2)
! #endif
!       p     = q(i,iP)
!       dPx   = dq(i,iP,1)

!       sr0    = -u*drx-v*dry - (dux+dvy)*r_rho
!       sp0    = -u*dpx-v*dpy - (dux+dvy)*gamma*p
!       su0    = -u*dux-v*duy - (dpx        )/r_rho
! #if NY>1      
!       sv0    = -u*dvx-v*dvy - (dpy        )/r_rho
!       sw0    = -u*dwx-v*dwy
! #endif
!       !First, we take care of the 1D terms 
!       qpred(i,irho) = qpred(i,irho)   + half*dt*sr0
!       qpred(i,ivx)   = qpred(i,ivx)   + half*dt*su0
!       qpred(i,iP)   = qpred(i,iP)     + half*dt*sP0
!       !We now add the terms that are specific to 2D problems
! #if NY>1
!       qpred(i,ivy)   = qpred(i,ivy)   + half*dt*sv0
!       qpred(i,ivz)   = qpred(i,ivz)   + half*dt*sw0
! #endif 
!     ! Dust terms: same remark as for the gas
! #if NDUST>0
!       do idust=1,ndust
!         r_rho = q(i,irhod(idust))
!         u     = q(i,ivdx(idust))
!         dux   = dq(i,ivdx(idust),1)
!         drx   = dq(i,irhod(idust),1)
! #if NY>1
!         v     = q(i,ivdy(idust))
!         dvx   = dq(i,ivdy(idust),1)
!         dvy   = dq(i,ivdy(idust),2)
!         duy   = dq(i,ivdx(idust),2)
!         dry   = dq(i,irhod(idust),2)

!         w     = q(i,ivdz(idust))
!         dwx   = dq(i,ivdz(idust),1)
!         dwy   = dq(i,ivdz(idust),2)
! #endif
!         sr0    = -u*drx-v*dry - (dux+dvy)*r_rho
!         su0    = -u*dux-v*duy 
! #if NY>1      
!         sv0    = -u*dvx-v*dvy 
!         sw0    = -u*dwx-v*dwy
! #endif
!         qpred(i,irhod(idust)) = qpred(i,irhod(idust))    + half*dt*sr0
!         qpred(i,ivdx(idust))   = qpred(i,ivdx(idust))    + half*dt*su0
! #if NY>1
!         qpred(i,ivdy(idust))  = qpred(i,ivdy(idust))   + half*dt*sv0
!         qpred(i,ivdz(idust))  = qpred(i,ivdz(idust))   + half*dt*sw0
! #endif 

!       end do
! #endif
!   if(iso_cs==1) qpred(i,iP)   = cs(i)**2*qpred(i,irho)

!   end if
!   end do
!   !$OMP END DO

!   !$OMP BARRIER

!   !$OMP DO
!       do i=1,ncells
!         do ivar = 1,nvar
!           qm(i,ivar,1)=qpred(i,ivar) - half*dq(i,ivar,1)*dx(i,1)
!           qp(i,ivar,1)=qpred(i,ivar) + half*dq(i,ivar,1)*dx(i,1)
! #if NY>1    
!           qm(i,ivar,2)=qpred(i,ivar) - half*dq(i,ivar,2)*dx(i,2) 
!           qp(i,ivar,2)=qpred(i,ivar) + half*dq(i,ivar,2)*dx(i,2)
! #endif          
!       end do

!     end do
!   !$OMP END DO
!   !$OMP END PARALLEL
!   deallocate(dq)
!   deallocate(qpred)
! end subroutine predictor



! This is the Riemmann solver : llf + Godunov scheme
! subroutine add_delta_u
!   use parameters
!   use commons
!   use units
!   use OMP_LIB
!   use hydro_solvers
  
!   implicit none
!   integer :: i,idust,ivar,ix,iy,il,icell,idim
!   integer :: ixx,iyy

!   real(dp), dimension(:,:)  , allocatable  :: delta_U
!   real(dp), dimension(1:nvar) :: qleft,qright,flx
!   real(dp) :: csr,csl


!   if(static) return

!   !Initialisation of the flux,lambda_llf and delta U: they must be allocatable for 2D simus with h-res


!   allocate(delta_U(1:ncells,1:nvar))
!   flux       = 0.0d0
!   delta_U    = 0.0d0

!   !$OMP PARALLEL &
!   !$OMP DEFAULT(SHARED)&
!   !$OMP PRIVATE(i,idust,ivar,ix,iy,il,idim,qleft,qright,flx,csr,csl)
!   !$OMP DO
!   do i = 1, ncells
!     if(active_cell_predictor(i)==1) then
!       ix=ixx(i)
!       iy=iyy(i)
!       do idim = 1,ndim 
!         il = icell(ix+1,iy)
!         if(idim==2) then
!           il = icell(ix,iy+1)
!         endif

!         do ivar=1,nvar
!             qleft(ivar)  = qp(i,ivar,idim)
!             qright(ivar) = qm(il,ivar,idim)
!             flx(ivar)=0.0d0
!         end do

!         csl=sqrt(gamma*qleft(iP)/qleft(irho))
!         csr=sqrt(gamma*qright(iP)/qright(irho))

!         if(iso_cs==1) then
!             csl=cs(i)
!             csr=cs(il)
!         endif

!         call solver_hllc(qleft,qright,flx,csl,csr,idim)
! #if NDUST>0
!         call solver_dust_Huang_Bai(qleft,qright,flx,idim)
! #endif
!         do ivar=1,nvar
!             flux(i,ivar,idim)=flx(ivar)
!         end do
!       end do
!     end if
!   end do
!   !$OMP END DO

!   !$OMP BARRIER

!   !$OMP DO
!   do i=1,ncells
!     if(active_cell(i)==1) then
!         ix = ixx(i)
!         iy = iyy(i)
!         do ivar = 1, nvar
!             il = icell(ix-1,iy)
!             delta_U(i,ivar)=(flux(il,ivar,1)*surf(il,1)-flux(i,ivar,1)*surf(i,1))/vol(i)*dt
!             if(ndim==2) then
!               il = icell(ix,iy-1)
!               delta_U(i,ivar)=delta_U(i,ivar)+(flux(il,ivar,2)*surf(il,2)-flux(i,ivar,2)*surf(i,2))/vol(i)*dt
!             endif
!         end do
!       endif
!     end do
!   !end do
!   !$OMP END DO
!   !$OMP END PARALLEL
!   !Update state vector 
!   u_prim=u_prim+delta_U


!   deallocate(delta_U)
! end subroutine add_delta_u



