! Axisymmetric collapse on a spherical (r,theta) grid (GEOM=3).
! Phase 1: uniform isothermal medium at rest, no gravity.
subroutine setup
  use parameters
  use commons
  use units
  implicit none
  integer  :: ix, iy
  real(dp) :: cs_baro

  call allocate_init

  cs0       = sqrt(kB*T_cloud/(mu_gas*mH))/unit_v
  rho_ad    = rho_ad/unit_d
  R_cloud   = 0.4d0*alpha_th*M_cloud/cs0**2                   ! G = 1
  rho_cloud = 3.0d0*M_cloud/(4.0d0*pi*R_cloud**3)
  t_ff      = sqrt(3.0d0*pi/(32.0d0*rho_cloud))
  r_out     = R_cloud
  M_sink    = 4.0d0/3.0d0*pi*rho_cloud*r_in**3                ! mass of the hole r < r_in
  sph_fac   = 2.0d0/(cos(th_min) - cos(th_max))
  print *, 'Uniform cloud: R = ', R_cloud, ' au, rho = ', rho_cloud*unit_d, ' g/cm3'
  print *, '               cs = ', cs0*unit_v/1d5, ' km/s, t_ff = ', t_ff, ' (code) = ', t_ff*unit_t/3.15576d7, ' yr'

  call gridinit_sph(r_in, r_out, th_min, th_max)
  allocate(uprim_condinit(1:nvar,1:nx_max,1:ny_max))

  q = 0.0d0
  iso_cs = 1
  do iy = 1, ny_max
     do ix = 1, nx_max
        cs(ix,iy)     = cs_baro(rho_cloud)
        q(irho,ix,iy) = rho_cloud
        q(ivx ,ix,iy) = 0.0d0
        q(ivy ,ix,iy) = 0.0d0
        q(ivz ,ix,iy) = 0.0d0
        q(iP  ,ix,iy) = q(irho,ix,iy)*cs0**2
     end do
  end do

  call primtoc
  uprim_condinit = u_prim
#if NDUST>0
  call compute_tstop
#endif
end subroutine setup


subroutine get_rhoturb(pert,del)
  use random
  use precision
  implicit none
  integer :: iseed = 0
  integer, dimension(1,1:IRandNumSize) :: allseed
  integer, dimension(IRandNumSize)     :: localseed = -1
  real(dp) :: pert, del, randno
  if (localseed(1) == -1) then
     call rans(1,iseed,allseed)
     localseed = allseed(1,1:IRandNumSize)
  end if
  call ranf(localseed,randno)
  del = randno*pert - 0.5d0*pert
end subroutine get_rhoturb

! Barotropic sound speed from the current density, all cells (ghosts included)
subroutine update_cs_baro
  use parameters
  use commons
  implicit none
  integer  :: ix, iy
  real(dp) :: cs_baro
  !$omp parallel do default(shared) schedule(static) private(ix,iy)
  do iy = 1, ny_max
     do ix = 1, nx_max
        cs(ix,iy) = cs_baro(u_prim(irho,ix,iy))
     end do
  end do
  !$omp end parallel do
end subroutine update_cs_baro


subroutine write_setup_info(ilun)
  use parameters
  use commons
  use units
  implicit none
  integer :: ilun
  write(ilun,*) time, M_sink, M_outer

end subroutine write_setup_info


subroutine read_setup_info(ilun)
  use parameters
  use commons
  use units
  implicit none
  integer  :: ilun
  real(dp) :: info1, info2, info3
  read(ilun,*) info1, info2, info3
  time = info1; M_sink = info2; M_outer = info3
  
  close(ilun)
end subroutine read_setup_info


subroutine read_setup_params(ilun,nmlfile)
  use parameters
  use commons
  implicit none
  character(len=70)  :: nmlfile
  character(len=200) :: msg
  integer :: io, ilun
  namelist/setup_params/r_in,th_min,th_max,bc_th_min,bc_th_max,M_cloud,alpha_th,T_cloud,rho_ad,gamma_b
  msg = ''
  read(13,setup_params,IOSTAT=io,IOMSG=msg)
  rewind(13)
  if (io /= 0) then
     write(*,*) 'Invalid line in the setup namelist: io =', io, ' ', trim(msg)
     stop
  end if
end subroutine read_setup_params


subroutine flag_continue(continue_sim)
  use parameters
  use commons
  use units
  implicit none
  logical :: continue_sim
  if (time >= tend) continue_sim = .false.
end subroutine flag_continue


subroutine check_output(icount,iout,outputing,verbose)
  use parameters
  use commons
  use units
  implicit none
  integer :: icount, iout
  logical :: outputing, verbose
  if (icount .eq. freq_out) then
     verbose    = .true.
     outputing  = .true.
     icount     = 0
  end if
  if (time .eq. 0) outputing = .true.
  if (outputing) then
      call update_cs_baro
      call output(iout)
      call write_sink_log
     iout = iout + 1
  end if
  outputing = .false.
end subroutine check_output

! time, M_sink, Mdot_sink, M_grid, M_outer (code units: Msun, Msun per code time)
subroutine write_sink_log
  use parameters
  use commons
  use units
  implicit none
  integer  :: ix, iy, idust
  real(dp) :: M_grid, rho_tot
  M_grid = 0.0d0
  do iy = first_active_y, last_active_y
     do ix = first_active, last_active
        rho_tot = u_prim(irho,ix,iy)
#if NDUST>0
        do idust = 1, ndust
           rho_tot = rho_tot + u_prim(irhod(idust),ix,iy)
        end do
#endif
        M_grid = M_grid + rho_tot*vol(ix,iy)
     end do
  end do
  M_grid = 2.0d0*pi*sph_fac*M_grid
  open(unit=77, file='sink.dat', position='append')
  write(77,'(5es24.15)') time, M_sink, Mdot_sink, M_grid, M_outer
  close(77)
end subroutine write_sink_log


subroutine setup_preloop
  use parameters
  use commons
  use units
  implicit none
end subroutine setup_preloop


subroutine setup_inloop
  use parameters
  use commons
  use units
  implicit none
  integer  :: iy, idust
  real(dp) :: dm_in, dm_out, f_in, f_out

  dm_in = 0.0d0; dm_out = 0.0d0
  do iy = first_active_y, last_active_y
     f_in  = flux_x(irho,first_active,iy)
     f_out = flux_x(irho,last_active+1,iy)
#if NDUST>0
     do idust = 1, ndust
        f_in  = f_in  + flux_x(irhod(idust),first_active,iy)
        f_out = f_out + flux_x(irhod(idust),last_active+1,iy)
     end do
#endif
     dm_in  = dm_in  - f_in *surf(first_active ,iy,1)     ! > 0: mass leaving the grid into the sink
     dm_out = dm_out - f_out*surf(last_active+1,iy,1)     ! > 0: mass leaving through r_out
  end do
  dm_in  = 2.0d0*pi*sph_fac*dm_in *dt
  dm_out = 2.0d0*pi*sph_fac*dm_out*dt
  M_sink    = M_sink + dm_in
  Mdot_sink = dm_in/dt
  M_outer   = M_outer + dm_out                            ! cumulative inflow through r_out

  call update_cs_baro

end subroutine setup_inloop

! Phase 2: monopole self-gravity (+ sink mass in Phase 3)
subroutine update_force_setup
  use parameters
  use commons
  use units
  implicit none
  integer  :: ix, iy, idust
  real(dp), dimension(1:nx_max) :: m_shell, M_enc
  real(dp) :: rho_tot

  ! shell masses (active cells only), full sphere
  m_shell = 0.0d0
  do iy = first_active_y, last_active_y
     do ix = first_active, last_active
        rho_tot = u_prim(irho,ix,iy)
#if NDUST>0
        do idust = 1, ndust
           rho_tot = rho_tot + u_prim(irhod(idust),ix,iy)
        end do
#endif
        m_shell(ix) = m_shell(ix) + 2.0d0*pi*sph_fac*rho_tot*vol(ix,iy)
     end do
  end do

  ! enclosed mass at the cell centres (half of the own shell)
  M_enc(1:first_active-1) = M_sink
  M_enc(first_active) = M_sink + 0.5d0*m_shell(first_active)
  do ix = first_active+1, last_active
     M_enc(ix) = M_enc(ix-1) + 0.5d0*(m_shell(ix-1) + m_shell(ix))
  end do
  M_enc(last_active+1:nx_max) = M_enc(last_active) + 0.5d0*m_shell(last_active)

  !$omp parallel do default(shared) schedule(static) private(ix,iy,idust)
  do iy = 1, ny_max
     do ix = 1, nx_max
        force_x(ix,iy) = -M_enc(ix)/radii(ix,iy)**2
        force_y(ix,iy) = 0.0d0
        force_z(ix,iy) = 0.0d0
#if NDUST>0
        do idust = 1, ndust
           force_dust_x(idust,ix,iy) = force_x(ix,iy)
           force_dust_y(idust,ix,iy) = 0.0d0
           force_dust_z(idust,ix,iy) = 0.0d0
        end do
#endif
     end do
  end do
  !$omp end parallel do
end subroutine update_force_setup

! Barotropic sound speed (code units), rho in code units
function cs_baro(rho)
  use parameters
  use commons
  implicit none
  real(dp), intent(in) :: rho
  real(dp) :: cs_baro
  cs_baro = cs0*sqrt(sqrt(1.0d0 + (rho/rho_ad)**(2.0d0*(gamma_b - 1.0d0))))
end function cs_baro

#if NDUST>0
! Epstein stopping time (volume density)
subroutine compute_tstop
  use parameters
  use commons
  use units
  implicit none
  integer :: idust, ix, iy
  !$omp parallel do default(shared) schedule(static) private(idust,ix,iy)
  do iy = 1, ny_max
     do ix = 1, nx_max
        do idust = 1, ndust
           tstop(idust,ix,iy) = sqrt(pi/8.0d0)*(rhograin/unit_d)*sdust(idust)/(q(irho,ix,iy)*cs(ix,iy))
        end do
     end do
  end do
  !$omp end parallel do
end subroutine compute_tstop
#endif


! Not used for GEOM=3 (vertically integrated kernel of the face-on disk only)
function gas_scale_height(ix,iy)
  use parameters
  use commons
  implicit none
  integer  :: ix, iy
  real(dp) :: gas_scale_height
  gas_scale_height = 0.0d0
end function gas_scale_height
