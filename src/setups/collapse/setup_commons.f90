module setup_parameters
  use precision
  implicit none

  ! Axisymmetric collapse on a spherical (r,theta) grid (GEOM=3)
  ! radii = r, phi = theta, ivx = v_r, ivy = v_theta, ivz = v_phi
  ! Phase 1: uniform isothermal medium at rest, no gravity yet

  real(dp), parameter :: mu_gas = 2.31d0      ! mean molecular weight (also used by the dust growth module)

  ! Grid
  real(dp) :: r_in   = 5.0d0                  ! inner radius [au] (future sink)
  real(dp) :: r_out  = 1.0d4                  ! outer radius [au]
  real(dp) :: th_min = 0.0d0                  ! [rad]
  real(dp) :: th_max = 3.141592653589793d0    ! [rad], pi/2 for equatorial symmetry

  ! Theta boundaries: 1 = axis (flip v_theta, v_phi), 2 = equator (flip v_theta)
  integer  :: bc_th_min = 1
  integer  :: bc_th_max = 1

  ! Cloud: uniform isothermal sphere, R from alpha_th = E_th/|E_grav| = 5 cs^2 R/(2 G M)
  real(dp) :: M_cloud  = 1.0d0                ! [Msun]
  real(dp) :: alpha_th = 0.5d0                ! thermal-to-gravitational energy ratio
  real(dp) :: T_cloud  = 10.0d0               ! [K]
  real(dp) :: R_cloud, rho_cloud, t_ff        ! derived, code units

  ! Central point mass (mass inside r_in at t=0; sink from Phase 3)
  real(dp) :: M_sink = 0.0d0                  ! code units (Msun)
  real(dp) :: sph_fac                         ! full sphere / domain solid angle (1 for [0,pi], 2 for [0,pi/2])
  
  real(dp) :: Mdot_sink = 0.0d0               ! accretion rate of the last step (code units)
  real(dp) :: M_outer   = 0.0d0               ! cumulative mass entered through the outer boundary
  real(dp), dimension(:,:,:), allocatable :: uprim_condinit   ! (ivar,ix,iy) initial state

  ! Barotropic EOS: cs^2 = cs0^2 sqrt(1 + (rho/rho_ad)^(2(gamma_b-1)))
  real(dp) :: rho_ad  = 1.0d-13               ! [g/cm^3], converted to code units in setup
  real(dp) :: gamma_b = 5.0d0/3.0d0
  real(dp) :: cs0                             ! isothermal sound speed (code units)
end module setup_parameters
