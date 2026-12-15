module dust_parameters
  use precision 
  implicit none

  !Flags
  logical             ::  drag                  = .true.      ! Dust growth is activated  
  logical             ::  growth                = .false.     ! Dust growth is activated
  logical             ::  growth_step           = .false.     ! Dust growth is activated with Stepinski solver
  logical             ::  frag_step             = .false.     ! Limit Stepinski max dust size due to fragmentation
  logical             ::  fragmentation         = .false.     ! Fragmentation is activated
  logical             ::  drift_in_growth       = .false.     ! Drift velocity included in growth
  logical             ::  turb_in_growth        = .false.     ! Turb velocity included in growth /!\ this is similar to drift
  logical             ::  brownian_in_growth    = .false.     ! Brownian velocity included in growth
  logical             ::  ambipolar_in_growth   = .false.     ! Ambipolar velocity included in growth
  logical             ::  lorentz_dust          = .false.     ! Add the lorentz force on the dust
  logical             ::  dust_back_reaction    = .true.      ! Add the dust back-reaction
  logical             ::  electrostatic_barrier = .false.     ! Add the electrostatic barrier for dust growth
  logical             ::  modified_Ormel        = .false.     ! Modify soundspeed of the mixture due to dust mass loading 
  logical             ::  write_Ormel_velocity         = .false.   
  logical             ::  dust_soundspeed_Ormel = .false.

  real(dp)            ::  alpha_turb  = 1.5d0

  real(dp)            ::  sticking_efficiency   = 1.0d0       ! Add the electrostatic barrier for dust growth
  real(dp)            ::  clustered_fraction    = 1.0d0       ! Fraction of the dust that is clustered / ! \ must be equal or > 1

  real(dp)            ::  dtcontrol_growth  = -1.0d0
  real(dp)            ::  delta_vambi       = 1.0
  logical             ::  call_dust_distribution = .true.
  character (len=60)  ::  dust_distribution = 'mrn'
  
  real(dp):: CFL_growth         = 0.1d0 ! CFL for smoluchowski
  real(dp):: eps_threshold      = 1d-10
  real(dp):: eps_threshold_frag = 1d-10

  real(dp):: rhodust_threshold  = 1d-27 !Is virtually not used. The dust density floor is set by dust_ratio_min (see dust_drag.f90 and ctoprim in solve.f90).
  real(dp):: dust_ratio_min     = 1d-11
  integer :: kernel_type        = 0 ! 0 = physical, 1= constant, 2 = additive


  integer ::  frag_thre       = 0   ! 0 = NRJ, 1= velocity
  integer ::  i_coupled_species = 1 ! Index of the dust species coupled to B in the induction eq
  logical ::  dust_growth_disk = .false.

  real(dp) :: delta_dust_cs_0 = 0.01d0 !dust soundspeed defined by hand as a fraction delta_dust_cs of the gas soundspeed


  
  !Dust distribution
  real(dp)::  smin            = 1d-7    ! Minimum possible dust size 
  real(dp)::  scutmin         = 5d-7    ! MRN - Minimum dust size of the initial distribution
  real(dp)::  scut            = 250d-7  ! MRN - Maximum dust size of the initial distribution
  real(dp)::  smax            = 1d-2    ! Maximum possible dust size
  real(dp)::  mrn             = 3.5d0   ! MRN power law slope 
  real(dp)::  aO_themis       = 1d-4    ! Themis - Average size
  real(dp)::  acut_themis     = 10d-7   ! Themis - End of monomers
  real(dp)::  awidthcut_themis= 50d-7   ! Themis - End of monomers width
  real(dp)::  themis_slope    = 5.0
  real(dp)::  sigma_themis    = 1.0d0   ! Themis - STDev
  real(dp)::  ice_mantle      = 8.7d-7  ! Ice mantle size
  real(dp)::  rhograin        = 2.7d0   ! Grain intrinsic density
  real(dp)::  dust2gas        = 0.01d0  ! Dust-to-gas ratio

  !Frag parameters (mostly from Ormel's paper)
  real(dp)::  Abr     = 2.8d3 ! Blum & Wurm 2000
  real(dp)::  ksicrit = 2d-7  ! Blum & Wurm 2000
  !real(dp)::  gamma_grains = 370.0d0 ! erg cm-2
  !real(dp)::  estar_grains = 3.7d10 ! dyn cm-2
  real(dp)::  gamma_grains = 25.0d0 ! erg cm-2
  real(dp)::  estar_grains = 2.8d11 ! dyn cm-2  

  real(dp)::  vfrag = 100 ! cm/s
  !Monomer properties
  real(dp):: size_mono   = 1d-5    ! 0.1 micron
  real(dp):: slope_mono  = 3.5d0   ! Index of power law monomer size distribution
  real(dp):: sminstep    = 1d-5


  logical  :: Ebr_prescription = .false. !To use results from laboratory experiments or simulations
  real(dp) :: Ebr_mono_MD = 1.0d0 !Breaking energy between two monomers computed from molecular dynamics (MD) simulations. 
end module dust_parameters

module dust_commons
  use precision  
  implicit none

 ! Dust related arrays

  real(dp), dimension(:)  , allocatable    :: aplus
  real(dp), dimension(:)  , allocatable    :: aminus
  real(dp), dimension(:)  , allocatable    :: mplus
  real(dp), dimension(:)  , allocatable    :: mminus
  real(dp), dimension(:,:), allocatable    :: epsilondust
  real(dp), dimension(:,:), allocatable    :: sdust
  real(dp), dimension(:,:), allocatable    :: mdust
  real(dp), dimension(:,:,:), allocatable  :: force_dust
  real(dp), dimension(:,:), allocatable    :: tstop
  real(dp), dimension(:,:), allocatable    :: tcoag
  real(dp), dimension(:,:), allocatable    :: St
  real(dp), dimension(:,:), allocatable    :: size_frag_Ormel
  real(dp), dimension(:,:), allocatable    :: dv_ormel_step
  real(dp), dimension(:,:), allocatable    :: delta_dust_cs



  ! Indices of the variables
  integer,  dimension(:),  allocatable     :: irhod
  integer,  dimension(:),  allocatable     :: ivdx
  integer,  dimension(:),  allocatable     :: ivdy
  integer,  dimension(:),  allocatable     :: ivdz ! Z - velocity component
  integer,  dimension(:),  allocatable     :: iPd ! Dust pressure (user-defined)
  integer,  dimension(:,:),  allocatable   :: idust_pscal
  real(dp) :: dt_cfl_dust=1d140


end module dust_commons
