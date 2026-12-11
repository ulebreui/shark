module turb_commons

use precision
use phys_const
use random, only : IRandNumSize
implicit none

real(dp):: k_min = 2.0d0*pi/1.0d0    !Used only if n_turb_min/n_turb_max are not given (rounded to the closest box harmonic)
real(dp):: k_max = 2.0d0*pi/(1.0d0/10.0d0)
!Driven modes are the box harmonics k_n = 2*pi*n/box_l, n = n_turb_min..n_turb_max (integers, periodic in the box)
integer :: n_turb_min = -1 !The nb of modes is given by nb = n_turb_max - n_turb_min + 1
integer :: n_turb_max = -1
integer :: nb_turb_modes_driven = 1
logical :: new_seed = .false.
integer :: iseed=0
logical :: phase_drift = .true.
integer :: iseed_phase_drift=0
integer, dimension(IRandNumSize) :: seed_turb_evol = -1 !Persistent RNG state for the time evolution of the forcing
integer :: count=0
integer :: count_bis=0



logical :: driven_turb = .false.
logical :: turb_compressive = .false.
logical :: turb_solenoidal = .false.

logical :: turb_dust = .false.


logical :: ini_random = .true.

real(dp) , dimension(:)  ,allocatable    :: k_turb_driven 
real(dp) :: Mach_nb_ini = 0.d0
real(dp) :: Mach_yz_target = 1.0d0
real(dp) :: Mach_x_target = 1.0d0


real(dp) :: corrector = 1.0d0
real(dp) :: corrector_sol = 1.0d-1

real(dp) :: V_rms = 1.0d0

real(dp) :: Vy_rms = 1.0d0
real(dp) :: Vz_rms = 1.0d0	
real(dp) :: Vtot_rms = 1.0d0
real(dp) :: Vyz_rms = 1.0d0

logical  ::  write_rms_velocities = .false.   


real(dp) :: turnover_time = 1.0d0

!Ornstein-Uhlenbeck forcing (Eswaran & Pope 1988, Schmidt et al. 2009, Federrath et al. 2010)
!a(x,t) = sum_n [ c_n(t) cos(k_n x) + s_n(t) sin(k_n x) ], each coefficient being an OU process:
!c(t+dt) = f c(t) + sigma sqrt(1-f^2) N(0,1), f = exp(-dt/t_corr)
!sigma = corrector/sqrt(2) (x) and corrector_sol/sqrt(2) (y,z): same rms as the fixed-amplitude forcing
logical  :: ou_forcing = .false.
real(dp) :: t_corr = -1.0d0 !Correlation time of the forcing. If <= 0, t_corr = turnover_time
real(dp) , dimension(:)  , allocatable    :: ou_cx,ou_sx,ou_cy,ou_sy,ou_cz,ou_sz




real(dp) , dimension(:)  , allocatable    :: random_array_vx
real(dp) , dimension(:)  , allocatable    :: random_array_vy
real(dp) , dimension(:)  , allocatable    :: random_array_vz
real(dp) , dimension(:)  , allocatable    :: random_array_ax
real(dp) , dimension(:)  , allocatable    :: random_array_ay
real(dp) , dimension(:)  , allocatable    :: random_array_az
real(dp) , dimension(:)  , allocatable    :: random_array_phix
real(dp) , dimension(:)  , allocatable    :: random_array_phiy
real(dp) , dimension(:)  , allocatable    :: random_array_phiz
real(dp) , dimension(:)  , allocatable    :: random_array_phix_d
real(dp) , dimension(:)  , allocatable    :: random_array_phiy_d
real(dp) , dimension(:)  , allocatable    :: random_array_phiz_d


end module turb_commons