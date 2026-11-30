! Collapse on a spherical (r,theta) grid
!   theta edges : axis (bc_th = 1, flip v_theta and v_phi) or equator (bc_th = 2, flip v_theta)
!   inner r     : reflecting (Phase 1-2; becomes the sink in Phase 3)
!   outer r     : zero gradient
subroutine apply_boundaries
  use parameters
  use commons
  use units
  implicit none
  integer :: ix, iy, k, ivar, idust
  real(dp), dimension(1:nvar) :: sgn_lo, sgn_hi
  ! sign tables
  sgn_lo = 1.0d0 ; sgn_hi = 1.0d0
  sgn_lo(ivy) = -1.0d0 ; sgn_hi(ivy) = -1.0d0
  if (bc_th_min == 1) sgn_lo(ivz) = -1.0d0
  if (bc_th_max == 1) sgn_hi(ivz) = -1.0d0
#if NDUST>0
  do idust = 1, ndust
     sgn_lo(ivdy(idust)) = -1.0d0 ; sgn_hi(ivdy(idust)) = -1.0d0
     if (bc_th_min == 1) sgn_lo(ivdz(idust)) = -1.0d0
     if (bc_th_max == 1) sgn_hi(ivdz(idust)) = -1.0d0
  end do
#endif

  ! r ghosts (active theta rows): inner = sink (outflow only), outer = zero gradient
  do iy = first_active_y, last_active_y
     do k = 1, nghost
        do ivar = 1, nvar
           u_prim(ivar,first_active-k,iy) = u_prim(ivar,first_active,iy)
           u_prim(ivar,last_active +k,iy) = u_prim(ivar,last_active-k+1,iy)          ! reflecting (closed cloud)
        end do
        u_prim(ivx,first_active-k,iy) = min(u_prim(ivx,first_active-k,iy), 0.0d0)
        u_prim(ivx,last_active +k,iy) = -u_prim(ivx,last_active-k+1,iy)
#if NDUST>0
        do idust = 1, ndust
           u_prim(ivdx(idust),first_active-k,iy) = min(u_prim(ivdx(idust),first_active-k,iy), 0.0d0)
           u_prim(ivdx(idust),last_active +k,iy) = -u_prim(ivdx(idust),last_active-k+1,iy)
        end do
#endif
     end do
  end do

  ! theta ghosts (all r columns, corners included)
  do ix = 1, nx_max
     do k = 1, nghost
        do ivar = 1, nvar
           u_prim(ivar,ix,first_active_y-k) = sgn_lo(ivar)*u_prim(ivar,ix,first_active_y+k-1)
           u_prim(ivar,ix,last_active_y +k) = sgn_hi(ivar)*u_prim(ivar,ix,last_active_y -k+1)
        end do
     end do
  end do

  call update_cs_baro
end subroutine apply_boundaries
