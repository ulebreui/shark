  module ionisation_commons
  use precision
  implicit none

  logical             ::  charging              = .false.   ! Charging is activated (Marchand 2021 by default)
  logical             ::  analytical_charging    = .false.   ! Analytical charging is activated

  logical             ::  charging_all_the_time = .false.   ! Charging is activated
  logical             ::  analytical_charging_Wurster = .false.   ! Prescription from (Fujii et. al 2011) and see Lebreuilly 2020.
  logical             ::  analytical_charging_Shu = .false.   ! Prescription from (Shu 1987) and see Hennebelle & Lebreuilly 2023.

  logical             ::  electrons = .true.   ! To include electrons in the resistivitiy computation
  logical             ::  ions = .true.   
  logical             ::  ideal_MHD = .false. !Allows to couple B to the gas and consider neutral grains in t he Riemann solver with NDUST>0. If true, make sure that dusty_nonideal_MHD_no_electron = false.
  logical             ::  dusty_nonideal_MHD = .false.
  logical             ::  dusty_nonideal_MHD_no_electron = .false.   
  logical             ::  hyper_diffusion             = .false.   ! 
  logical             ::  hyper_diffusion_with_electrons = .false. 
  logical             ::  apply_Lorentz_force_explicit              = .false. !Compute Lorentz-force-related source terms treated explicitly
  logical             ::  apply_Lorentz_force_implicit             = .false. !Compute Lorentz-force-related source terms treated implicitly
  logical             ::  only_Hall_effect              = .false.   ! !Set ion Hall factor to a very high value --> Diffusion/dissipative terms vanish
  logical             ::  Hall_effect         = .true.   !Activate or deactivate Hall effect
  logical             ::  call_electric_field         = .false.   !To compute and write E in outputs

  ! Logical to write our not a given quantity related to chemistry
  logical             ::  write_electric_field         = .false.   
  logical             ::  write_resistivities        = .false.   
  logical             ::  write_Hall_factors       = .false.   

  logical             :: CFL_deactivate_diffusion = .false.




  real(dp), dimension(:), allocatable      :: eta_a
  real(dp), dimension(:), allocatable      :: eta_o
  real(dp), dimension(:), allocatable      :: eta_h



  real(dp), dimension(:), allocatable      :: eta_eff_ohm
  real(dp), dimension(:), allocatable      :: eta_eff_Hall_y
  real(dp), dimension(:), allocatable      :: eta_eff_Hall_z

  real(dp), dimension(:), allocatable      :: Jz
  real(dp), dimension(:), allocatable      :: Jy





  real(dp), dimension(:), allocatable      :: sigma_o
  real(dp), dimension(:), allocatable      :: sigma_p
  real(dp), dimension(:), allocatable      :: sigma_h

  real(dp), dimension(:), allocatable      :: ni
  real(dp), dimension(:), allocatable      :: ne
  real(dp), dimension(:), allocatable      :: Hall_e
  real(dp), dimension(:), allocatable      :: Hall_i

  real(dp), dimension(:), allocatable      :: E_x
  real(dp), dimension(:), allocatable      :: E_y
  real(dp), dimension(:), allocatable      :: E_z

  real(dp), dimension(:), allocatable      :: v_i_x
  real(dp), dimension(:), allocatable      :: v_i_y
  real(dp), dimension(:), allocatable      :: v_i_z

  real(dp), dimension(:), allocatable      :: v_e_x
  real(dp), dimension(:), allocatable      :: v_e_y
  real(dp), dimension(:), allocatable      :: v_e_z

  real(dp), dimension(:), allocatable      :: FLor_x
  real(dp), dimension(:), allocatable      :: FLor_y
  real(dp), dimension(:), allocatable      :: FLor_z

  real(dp), dimension(:), allocatable      :: b_unit_x
  real(dp), dimension(:), allocatable      :: b_unit_y
  real(dp), dimension(:), allocatable      :: b_unit_z


  real(dp), dimension(:), allocatable      :: psi_old

#if NDUST>0
  real(dp), dimension(:,:), allocatable    :: zd, gamma_d
  real(dp), dimension(:,:), allocatable      :: FLor_x_d
  real(dp), dimension(:,:), allocatable      :: FLor_y_d
  real(dp), dimension(:,:), allocatable      :: FLor_z_d
  real(dp), dimension(:), allocatable      :: Jdx_tot
  real(dp), dimension(:), allocatable      :: Jdy_tot
  real(dp), dimension(:), allocatable      :: Jdz_tot

  real(dp), dimension(:), allocatable      :: c_ms_d !Magnetocompressive speed (see Verrier+26)


#endif

  real(dp), dimension(:), allocatable      :: deltaJ_light_x
  real(dp), dimension(:), allocatable      :: deltaJ_light_y
  real(dp), dimension(:), allocatable      :: deltaJ_light_z

  real(dp) :: B_0_lee       = 3d-5   ! Value of the B field at 10^4
  real(dp) :: B_threshold   = 0.1d0  ! Value of the B field threshold
  real(dp)::  mu_ions       = 25.0d0 ! Mean ion mass (in units of mh)
  real(dp):: stickeff_el    = 0.5d0  ! Sticking coefficient of electrions
  real(dp):: epsilon_ionis  = 1d-6   ! Tolerance of the ionisation scheme
  integer :: nitermax_ionis = 1000   ! Maximum number of iterations
  real(dp):: x              = 5d-17  ! CR Ionisation rate
  real(dp):: ni_coeff              = 1.0  ! ion abundance
  real(dp):: eta_AD_cap              = 1.0  ! Forcing eta_a (value in seconds) to not exceed a given threshold in order to avoid to small timesteps. This is needed when accounting for grain inertia, because the dust contribution no longer apepars in the computation of the resistivities.


  real(dp) :: f_dust_charge = 0.0d0 !Derivative of function to solve in analytical charge scheme
  real(dp) :: fprime_dust_charge = 0.0d0 !function to solve in analytical charge scheme

end module ionisation_commons