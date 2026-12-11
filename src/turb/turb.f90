

subroutine random_acceleration_and_velocity(velocity)

!!To be called once initially to compute amplitude and phase of each turb mode
  use commons
  use parameters
  use units
  use precision
  use random

  implicit none

  logical :: velocity
  integer :: i
  integer ,dimension(1,1:IRandNumSize)    :: allseed
  integer,dimension(IRandNumSize) :: localseed=-1
  real(dp) ::  rand_nb1,rand_nb2,rand_nb3,rand_nb4,rand_nb5,rand_nb6,rand_nb7,rand_nb8,rand_nb9

  nb_turb_modes_driven = n_turb_max - n_turb_min + 1 !Note that for a given corrector number, increasing the nm of turbulent modes will increase the rms velocity.

  rand_nb8=0.0d0
  !Box harmonics k_n = 2 pi n / box_l, n = n_turb_min..n_turb_max (set in set_turb_modes), so that every mode is periodic
  do i = 1,nb_turb_modes_driven
    k_turb_driven(i) = 2.0d0*pi*dble(n_turb_min+i-1)/box_l
  end do


  
   if (localseed(1)==-1) then

    if (new_seed) then !Change iseed

      call rans(1,iseed,allseed)
      print *, 'New seed, iseed = ',iseed
      localseed = allseed(1,1:IRandNumSize)
      open(1,file="random_seed_turb.dat",status="replace",action='write')
      write(1, *) localseed
      close(1)
    end if

    if (.not. new_seed) then
      print *, 'Read existing seed, iseed =', iseed
      open(2,file="random_seed_turb.dat",status="old",action="read")
      read(2, *) localseed
      close(2)

    end if  
  end if

  do i = 1,nb_turb_modes_driven

    call gaussdev(localseed,rand_nb1) !Generate random numbers from a Gaussian for acceleration amplitudes
    random_array_ax(i) = corrector*rand_nb1 !Corrector to tune a posteriori the amplitudes to approach desired Mach
    call gaussdev(localseed,rand_nb2)
    random_array_ay(i) = corrector_sol*rand_nb2
    call gaussdev(localseed,rand_nb3)
    random_array_az(i) = corrector_sol*rand_nb3 !Independent from ay (was rand_nb2: fully helical forcing)
    call ranf(localseed,rand_nb4) !Generate random numbers from a uniform distrib for phases
    random_array_phix(i) = 2.0d0*pi*rand_nb4
    call ranf(localseed,rand_nb5)
    random_array_phiy(i) = 2.0d0*pi*rand_nb5
    call ranf(localseed,rand_nb6)
    random_array_phiz(i) = 2.0d0*pi*rand_nb6 !Independent from phiy (was rand_nb5)

  if (velocity) then

    call gaussdev(localseed,rand_nb7) !Generate random velocity modes for initial conditions
    random_array_vx(i) = rand_nb7 
    call gaussdev(localseed,rand_nb8)
    random_array_vy(i) = rand_nb8
    call gaussdev(localseed,rand_nb9)
    random_array_vz(i) = rand_nb9
  end if



  end do

  !OU forcing: start from the stationary distribution of each coefficient (drawn after the loop above
  !so that the fixed-amplitude/phase and initial-velocity draws are unchanged for a given seed)
  if (ou_forcing) then
    do i = 1,nb_turb_modes_driven
      call gaussdev(localseed,rand_nb1)
      ou_cx(i) = corrector/sqrt(2.0d0)*rand_nb1
      call gaussdev(localseed,rand_nb1)
      ou_sx(i) = corrector/sqrt(2.0d0)*rand_nb1
      call gaussdev(localseed,rand_nb1)
      ou_cy(i) = corrector_sol/sqrt(2.0d0)*rand_nb1
      call gaussdev(localseed,rand_nb1)
      ou_sy(i) = corrector_sol/sqrt(2.0d0)*rand_nb1
      call gaussdev(localseed,rand_nb1)
      ou_cz(i) = corrector_sol/sqrt(2.0d0)*rand_nb1
      call gaussdev(localseed,rand_nb1)
      ou_sz(i) = corrector_sol/sqrt(2.0d0)*rand_nb1
    end do
    if (t_corr <= 0.0d0) t_corr = turnover_time
    print *, 'Ornstein-Uhlenbeck forcing, correlation time t_corr = ',t_corr
  end if

  return

  end subroutine random_acceleration_and_velocity

subroutine initial_velocity_correction 

  !!Tune the amplitudes of each initial velocity mode to 'meet' desired Mach
  !!Velocity modes are taken to be sinusoidal
  !!Corecctions based on total root mean squared velocity

  use commons
  use parameters
  use units
  use precision

  implicit none
  integer :: i,i_turb
    

  real(dp) :: V_rms_ini,vx_mean,first_term,second_term,third_term,vel_corrector,vel_yz_corrector,vel_xyz_corrector



  if (turb_compressive) then
    if(.not. turb_solenoidal) then
      vel_corrector = Mach_nb_ini*cs_0/V_rms
      random_array_vx = vel_corrector*random_array_vx
      print *,'Initial velocity corrector (compressive) estimated to: ',vel_corrector

    end if
  end if



  if (turb_solenoidal) then
    if (.not. turb_compressive) then
      vel_yz_corrector = Mach_nb_ini*cs_0/Vtot_rms
      random_array_vy = vel_yz_corrector*random_array_vy
      random_array_vz = vel_yz_corrector*random_array_vz 
      print *,'Initial velocity corrector (solenoidal-yz) estimated to: ',vel_yz_corrector

    end if
  end if
 
 



  if (turb_solenoidal .and. turb_compressive) then
    vel_xyz_corrector = Mach_nb_ini*cs_0/Vtot_rms
    random_array_vx = vel_xyz_corrector*random_array_vx
    random_array_vy = vel_xyz_corrector*random_array_vy 
    random_array_vz = vel_xyz_corrector*random_array_vz  
    print *,'Initial velocity corrector (solenoidal-xyz) estimated to: ',vel_xyz_corrector



  endif

  


  return



end subroutine initial_velocity_correction




subroutine compute_rms_velocity


  use commons
  use parameters
  use units
  use precision

  implicit none

  real(dp) :: lenght 
  real (dp) :: vx_mean,vy_mean,vz_mean,v,vyz_mean,vtot_mean
  integer :: i


  lenght = 0.0d0 !To be reset to 0
  vx_mean=0.0d0
  vy_mean=0.0d0
  vz_mean=0.0d0
  vyz_mean=0.0d0  !Were not initialised: Vyz_rms and Vtot_rms used garbage
  vtot_mean=0.0d0

  V_rms=0.0d0
  Vy_rms=0.0d0
  Vz_rms=0.0d0
  Vyz_rms=0.0d0
  Vtot_rms=0.0d0


  do i=1,ncells
    if(active_cell(i)==1)then !Exclude ghost cells

    lenght = lenght + dx(i,1)  !Here we assume delta_x to be constant 

    endif
  end do


  do i=1,ncells
    if(active_cell(i)==1)then

    vx_mean = vx_mean + q(i,ivx)*dx(i,1)/lenght
    vy_mean = vy_mean + q(i,ivy)*dx(i,1)/lenght   
    vz_mean = vz_mean + q(i,ivz)*dx(i,1)/lenght

    vyz_mean = vyz_mean + dsqrt(q(i,ivy)**2+q(i,ivz)**2)*dx(i,1)/lenght
    vtot_mean = vtot_mean + dsqrt(q(i,ivx)**2+q(i,ivy)**2+q(i,ivz)**2)*dx(i,1)/lenght


    endif
  end do

  do i=1,ncells
    if(active_cell(i)==1)then

    V_rms = V_rms + (q(i,ivx)-vx_mean)**2*dx(i,1)/lenght !This is V_rms**2
    Vy_rms = Vy_rms + (q(i,ivy)-vy_mean)**2*dx(i,1)/lenght
    Vz_rms = Vz_rms + (q(i,ivz)-vz_mean)**2*dx(i,1)/lenght

    Vyz_rms = Vyz_rms + (dsqrt(q(i,ivy)**2+q(i,ivz)**2)-vyz_mean)**2*dx(i,1)/lenght !Those are the correct versions to keep in the future
    Vtot_rms = Vtot_rms + (dsqrt(q(i,ivx)**2+q(i,ivy)**2+q(i,ivz)**2)-vtot_mean)**2*dx(i,1)/lenght!Those are the correct versions to keep in the future


    endif
  end do




  Vtot_rms = SQRT(Vtot_rms) 
  Vyz_rms = SQRT(Vyz_rms) !Here V_rms is actually V_rms**2 !!
  V_rms = SQRT(V_rms) 
  Vy_rms = SQRT(Vy_rms)
  Vz_rms = SQRT(Vz_rms)




  return





end subroutine compute_rms_velocity





subroutine set_turb_modes

!!Called before allocation (allocate_init). Chooses the driven modes as box harmonics
!!k_n = 2 pi n / box_l, n = n_turb_min..n_turb_max, so that every mode is periodic in the box.
!!If n_turb_min/n_turb_max are not given in the namelist, they are deduced from k_min/k_max (rounded).

  use commons
  use parameters
  use units
  use precision

  implicit none

  real(dp) :: x_lo,x_hi
  integer  :: nb_old

  if (n_turb_min < 1 .or. n_turb_max < 1) then
    x_lo = k_min*box_l/(2.0d0*pi)
    x_hi = k_max*box_l/(2.0d0*pi)
    n_turb_min = max(1,nint(x_lo))
    n_turb_max = max(1,nint(x_hi))
    if (abs(x_lo-dble(nint(x_lo))) > 1.0d-6*max(1.0d0,x_lo) .or. abs(x_hi-dble(nint(x_hi))) > 1.0d-6*max(1.0d0,x_hi)) then
      print *, 'WARNING turb: k_min*L/2pi = ',x_lo,' and k_max*L/2pi = ',x_hi,' are not integers. Rounded to box harmonics.'
    end if
  end if

  if (n_turb_max < n_turb_min) then
    print *, 'Error turb: n_turb_max < n_turb_min : ',n_turb_min,n_turb_max
    stop
  end if

  nb_turb_modes_driven = n_turb_max - n_turb_min + 1
  k_min = 2.0d0*pi*dble(n_turb_min)/box_l
  k_max = 2.0d0*pi*dble(n_turb_max)/box_l

  print *, 'Driven turbulence: modes n = ',n_turb_min,' to ',n_turb_max,' (k = 2 pi n / box_l), ',nb_turb_modes_driven,' modes'
 

end subroutine set_turb_modes



subroutine turb_gaussian(g)

!!Gaussian random number for the time evolution of the forcing, with a persistent seed

  use commons
  use precision
  use random

  implicit none

  real(dp) :: g
  integer ,dimension(1,1:IRandNumSize) :: allseed

  if (seed_turb_evol(1)==-1) then
    call rans(1,iseed_phase_drift,allseed)
    seed_turb_evol = allseed(1,1:IRandNumSize)
  end if

  call gaussdev(seed_turb_evol,g)

end subroutine turb_gaussian



subroutine turb_mode_coefficients(cx,sx,cy,sy,cz,sz)

!!Acceleration of the driven modes written as a_x(x) = sum_n [ cx(n) cos(k_n x) + sx(n) sin(k_n x) ] (same for y,z)

  use commons
  use precision

  implicit none

  real(dp), dimension(nb_turb_modes_driven), intent(out) :: cx,sx,cy,sy,cz,sz

  if (ou_forcing) then
    cx = ou_cx
    sx = ou_sx
    cy = ou_cy
    sy = ou_sy
    cz = ou_cz
    sz = ou_sz
    return
  end if

  ! a_x, a_y : A sin(kx+phi) = A sin(phi) cos(kx) + A cos(phi) sin(kx)
  cx = random_array_ax*sin(random_array_phix)
  sx = random_array_ax*cos(random_array_phix)
  cy = random_array_ay*sin(random_array_phiy)
  sy = random_array_ay*cos(random_array_phiy)
  ! a_z : A cos(kx+phi) = A cos(phi) cos(kx) - A sin(phi) sin(kx)
  cz =  random_array_az*cos(random_array_phiz)
  sz = -random_array_az*sin(random_array_phiz)

end subroutine turb_mode_coefficients



subroutine add_driven_turb_kick

!!Update momentum to include turbulence kick.
!!The mass-weighted mean acceleration is removed so that the forcing injects no net momentum in the box.

  use commons
  use parameters
  use units
  use precision

  implicit none

  integer :: i,i_turb,idust
  real(dp) :: kx,ck,sk,w,mass_tot,ax_mean,ay_mean,az_mean
  real(dp), dimension(nb_turb_modes_driven) :: cx,sx,cy,sy,cz,sz
  real(dp), dimension(:), allocatable :: ax,ay,az

  allocate(ax(ncells),ay(ncells),az(ncells))
  ax = 0.0d0
  ay = 0.0d0
  az = 0.0d0

  call turb_mode_coefficients(cx,sx,cy,sy,cz,sz)

  mass_tot = 0.0d0
  ax_mean  = 0.0d0
  ay_mean  = 0.0d0
  az_mean  = 0.0d0

  do i=1,ncells
    if(active_cell(i)==1) then

      do i_turb=1,nb_turb_modes_driven
        kx = k_turb_driven(i_turb)*position(i,1)
        ck = cos(kx)
        sk = sin(kx)
        if (turb_compressive) ax(i) = ax(i) + cx(i_turb)*ck + sx(i_turb)*sk
        if (turb_solenoidal) then
          ay(i) = ay(i) + cy(i_turb)*ck + sy(i_turb)*sk
          az(i) = az(i) + cz(i_turb)*ck + sz(i_turb)*sk
        end if
      end do

      !Mass of the cell that receives the kick
      w = u_prim(i,irho)
#if NDUST>0
      if (turb_dust) then
        do idust=1,ndust
          w = w + u_prim(i,irhod(idust))
        end do
      end if
#endif
      w = w*dx(i,1)

      mass_tot = mass_tot + w
      ax_mean  = ax_mean  + w*ax(i)
      ay_mean  = ay_mean  + w*ay(i)
      az_mean  = az_mean  + w*az(i)

    end if
  end do

  ax_mean = ax_mean/mass_tot
  ay_mean = ay_mean/mass_tot
  az_mean = az_mean/mass_tot

  do i=1,ncells
    if(active_cell(i)==1) then !We subtract the mean acceleration to inject a zero net momentum

      ax(i) = ax(i) - ax_mean
      ay(i) = ay(i) - ay_mean
      az(i) = az(i) - az_mean

      if (turb_compressive) u_prim(i,ivx) = u_prim(i,ivx) + u_prim(i,irho)*ax(i)*dt
      if (turb_solenoidal) then
        u_prim(i,ivy) = u_prim(i,ivy) + u_prim(i,irho)*ay(i)*dt
        u_prim(i,ivz) = u_prim(i,ivz) + u_prim(i,irho)*az(i)*dt
      end if

#if NDUST>0
      if (turb_dust) then
        do idust=1,ndust
          if (turb_compressive) u_prim(i,ivdx(idust)) = u_prim(i,ivdx(idust)) + u_prim(i,irhod(idust))*ax(i)*dt
          if (turb_solenoidal) then
            u_prim(i,ivdy(idust)) = u_prim(i,ivdy(idust)) + u_prim(i,irhod(idust))*ay(i)*dt
            u_prim(i,ivdz(idust)) = u_prim(i,ivdz(idust)) + u_prim(i,irhod(idust))*az(i)*dt
          end if
        end do
      end if
#endif

    end if
  end do

  deallocate(ax,ay,az)

end subroutine add_driven_turb_kick



subroutine kick_phase_drift

!!Random walk of the phase of each mode (Brownian motion, zero mean):
!!  dphi = sqrt(2 dt / turnover_time) * N(0,1)
!!so that <exp(i [phi(t+tau)-phi(t)])> = exp(-tau/turnover_time): each mode loses memory of its phase
!!after one turnover_time, independently of dt, and the modes no longer travel in a preferred direction.

  use commons
  use parameters
  use units
  use precision

  implicit none

  integer :: i_turb
  real(dp) :: dphi,g

  dphi = sqrt(2.0d0*dt/turnover_time)

  do i_turb=1,nb_turb_modes_driven
    call turb_gaussian(g)
    random_array_phix(i_turb) = random_array_phix(i_turb) + dphi*g
    call turb_gaussian(g)
    random_array_phiy(i_turb) = random_array_phiy(i_turb) + dphi*g
    call turb_gaussian(g)
    random_array_phiz(i_turb) = random_array_phiz(i_turb) + dphi*g
  end do

end subroutine kick_phase_drift










subroutine ou_update

!!Advance the Ornstein-Uhlenbeck coefficients of the forcing by dt (exact update, valid for any dt):
!!  c(t+dt) = f c(t) + sigma sqrt(1-f^2) N(0,1),  f = exp(-dt/t_corr)
!!Stationary rms sigma, autocorrelation <c(t)c(t+tau)> = sigma^2 exp(-|tau|/t_corr)

  use commons
  use parameters
  use units
  use precision

  implicit none

  integer :: i_turb
  real(dp) :: f,amp_x,amp_yz,g

  f      = exp(-dt/t_corr)
  amp_x  = corrector/sqrt(2.0d0)*sqrt(1.0d0-f*f)
  amp_yz = corrector_sol/sqrt(2.0d0)*sqrt(1.0d0-f*f)

  do i_turb=1,nb_turb_modes_driven
    call turb_gaussian(g)
    ou_cx(i_turb) = f*ou_cx(i_turb) + amp_x*g
    call turb_gaussian(g)
    ou_sx(i_turb) = f*ou_sx(i_turb) + amp_x*g
    call turb_gaussian(g)
    ou_cy(i_turb) = f*ou_cy(i_turb) + amp_yz*g
    call turb_gaussian(g)
    ou_sy(i_turb) = f*ou_sy(i_turb) + amp_yz*g
    call turb_gaussian(g)
    ou_cz(i_turb) = f*ou_cz(i_turb) + amp_yz*g
    call turb_gaussian(g)
    ou_sz(i_turb) = f*ou_sz(i_turb) + amp_yz*g
  end do

end subroutine ou_update
