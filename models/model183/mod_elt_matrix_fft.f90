!> EMC3 neutral energy sink (EMC3 benchmark, tier C): fixed field, one (R,Z) table per JOREK plane, bilinear lookup.
!! Table written by make_jorek_sink_table.py: stream file, int32 nR,nZ,nP, real8 R0,dR,Z0,dZ, real8 tab(nR,nZ,nP) >= 0
!! (power density removed, code units). Read once per MPI rank on first use; 'none' = off (no effect on the model).
module mod_neutral_sink
  implicit none
  private
  public :: neutral_sink_init, neutral_sink_at, ns_active, ns_checked
  integer, parameter :: NT = 2                               ! 1 = EMC3 energy sink, 2 = EMC3 particle (ionisation) source
  logical, save :: ns_active(NT) = .false., ns_checked = .false.
  integer, save :: nR(NT) = 0, nZ(NT) = 0
  real*8,  save :: R0t(NT) = 0.d0, dRt(NT) = 1.d0, Z0t(NT) = 0.d0, dZt(NT) = 1.d0
  type :: t_tab
    real*8, allocatable :: a(:,:,:)
  end type t_tab
  type(t_tab), save :: tb(NT)
contains
  subroutine neutral_sink_init(fname_sink, fname_part)
    character(len=*), intent(in) :: fname_sink, fname_part
    call read_tab(1, fname_sink)
    call read_tab(2, fname_part)
    !$omp flush
    ns_checked = .true.
  end subroutine neutral_sink_init

  subroutine read_tab(k, fname)                              ! stream file: int32 nR,nZ,nP; real8 R0,dR,Z0,dZ; real8 tab(nR,nZ,nP)
    use mod_parameters, only: n_plane
    integer,          intent(in) :: k
    character(len=*), intent(in) :: fname
    integer :: u, ios, hdr(3)
    real*8  :: g(4)
    if (len_trim(fname) == 0 .or. trim(fname) == 'none') return
    open(newunit=u, file=trim(fname), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,*) 'ERROR neutral_sink: cannot open ', trim(fname); stop
    endif
    read(u) hdr, g
    nR(k) = hdr(1); nZ(k) = hdr(2); R0t(k) = g(1); dRt(k) = g(2); Z0t(k) = g(3); dZt(k) = g(4)
    if (hdr(3) /= n_plane) then
      write(*,*) 'ERROR neutral_sink: table', k, ' has', hdr(3), ' planes, binary n_plane =', n_plane; stop
    endif
    allocate(tb(k)%a(nR(k), nZ(k), hdr(3))); read(u) tb(k)%a; close(u)
    ns_active(k) = .true.
    write(*,'(A,I2,A,3I6,A,ES12.4)') ' neutral_sink: table', k, ' nR,nZ,nP =', nR(k), nZ(k), hdr(3), &
                                     '   max (code units) =', maxval(tb(k)%a)
  end subroutine read_tab

  pure real*8 function neutral_sink_at(k, R, Z, mp) result(s)
    integer, intent(in) :: k, mp
    real*8,  intent(in) :: R, Z
    real*8  :: x, y, fx, fy
    integer :: i, j
    s = 0.d0
    x = (R - R0t(k))/dRt(k) + 1.d0; y = (Z - Z0t(k))/dZt(k) + 1.d0
    if (x < 1.d0 .or. y < 1.d0 .or. x >= dble(nR(k)) .or. y >= dble(nZ(k))) return
    i = int(x); j = int(y); fx = x - i; fy = y - j
    s = (1.d0-fx)*(1.d0-fy)*tb(k)%a(i,j,mp)   + fx*(1.d0-fy)*tb(k)%a(i+1,j,mp) &
      + (1.d0-fx)*fy*tb(k)%a(i,j+1,mp)        + fx*fy*tb(k)%a(i+1,j+1,mp)
  end function neutral_sink_at
end module mod_neutral_sink

module mod_elt_matrix_fft
implicit none
contains
subroutine element_matrix_fft(element, nodes, xpoint2, xcase2, R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint, Z_xpoint, ELM, RHS, tid, &
  ELM_p, ELM_n, ELM_k, ELM_kn, RHS_p, RHS_k,  eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, delta_g, delta_s, delta_t, i_tor_min, i_tor_max, aux_nodes, ELM_pnn)
!---------------------------------------------------------------
! calculates the matrix contribution of one element
!
! TO BE CHECKED (see element_matrix)
!
!---------------------------------------------------------------
use constants
use mod_parameters
use data_structure
use gauss
use basis_at_gaussian
use phys_module
use tr_module
use diffusivities, only: get_dperp, get_zkperp, get_zk_iperp, get_zk_eperp
use corr_neg
use equil_info, only: get_psi_n
use mod_semianalytical
use mod_equations
use mod_chi
use mod_sources
use coupling_variables
use mod_coupling_settings
use mod_neutral_sink, only: neutral_sink_init, neutral_sink_at, ns_active, ns_checked

implicit none
 
type (type_element), intent(in)           :: element
type (type_node),    intent(in)           :: nodes(n_vertex_max)
type (type_node),    intent(in), optional :: aux_nodes(n_vertex_max) ! particle moments

#define DIM0 n_tor*n_vertex_max*(n_order+1)*n_var

real*8, dimension (DIM0,DIM0)       :: ELM
real*8, dimension (DIM0)            :: RHS
real*8                              :: T_nsink            ! T at the Gauss point for the neutral-sink fade
real*8                              :: T_pos              ! T at the Gauss point for the positivity relaxation
integer                , intent(in) :: tid
integer                , intent(in) :: i_tor_min, i_tor_max

integer    :: i, j, ms, mt, mp, k, l, index_ij, index_kl, index, index_k, index_m, m, ik, xcase2
integer    :: in, im, ij, kl, i_var, j_var, n_tor_start, n_tor_end, n_tor_local
real*8     :: wst, prefactor, xjac, xjac_x, xjac_y, xjac_s, xjac_t, BigR, r2, phi, eps_cyl
real*8     :: R_axis, Z_axis, psi_axis, psi_bnd, R_xpoint(2), Z_xpoint(2), dj_dpsi, dj_dz
real*8     :: Bgrad_rho_star,     Bgrad_rho,     Bgrad_T_star,  Bgrad_T, BB2
real*8     :: Bgrad_rho_star_psi, Bgrad_rho_psi, Bgrad_rho_rho, Bgrad_T_star_psi, Bgrad_T_psi, Bgrad_T_T, BB2_psi
real*8     :: Bgrad_rho_rho_n, Bgrad_T_T_n, Bgrad_rho_k_star, Bgrad_T_k_star
real*8     :: D_prof, ZK_prof, psi_norm

real*8     :: x_p_x, x_p_y, y_p_x, y_p_y, v_px, v_py, u_px, u_py
real*8     :: v, v_x, v_y, v_s, v_t, v_p, v_ss, v_st, v_tt, v_xx, v_yy, v_xs, v_ys, v_xt, v_yt, v_xy
real*8     :: ps0, ps0_x, ps0_y, ps0_p,ps0_s,ps0_t,  zj0, zj0_x, zj0_y, zj0_p, zj0_s, zj0_t
real*8     :: u0, u0_x, u0_y, u0_p, u0_s, u0_t,  w0, w0_x, w0_y, w0_p, w0_s, w0_t
real*8     :: r0, r0_x, r0_y, r0_p, r0_s, r0_t, r0_ss, r0_hat, r0_x_hat, r0_y_hat, T0, T0_x, T0_y, T0_p, T0_s, T0_t, T0_ss
real*8     :: psi, psi_x, psi_y, psi_p, psi_s, psi_t, psi_ss, psi_st, psi_tt, psi_xs, psi_ys, psi_xt, psi_yt, psi_xx, psi_yy
real*8     :: zj, zj_x, zj_y, zj_p, zj_s, zj_t
real*8     :: u, u_x, u_y, u_p, u_s, u_t, w, w_x, w_y, w_p, w_s, w_t, w_xx, w_yy
real*8     :: rho, rho_x, rho_y, rho_s, rho_t, rho_p, rho_hat, rho_x_hat, rho_y_hat, T, T_x, T_y, T_s, T_t, T_p
real*8     :: w0_xs, w0_xt, w0_ys, w0_yt, w0_xx, w0_yy, w0_xy, w0_ss, w0_tt, w0_st, P0, P0_s, P0_t, P0_x, P0_y
real*8     :: rho0, rho0_s, rho0_ss
real*8     :: T0_i, T0_i_s, T0_i_ss
real*8     :: T0_e, T0_e_s, T0_e_ss
real*8     :: BigR_x, vv2, eta_T, visco_T, deta_dT, d2eta_d2T, dvisco_dT
real*8     :: theta, zeta, reta
logical    :: xpoint2, use_fft

real*8     :: T0_i_corr, T0_e_corr                      !> temperature for T^(-1.5)
real*8     :: T0_e_corr_eV, dT0_e_corr_eV_dT            !> corrected T0_e in eV and derivative
real*8     :: T0_i_corr_eV, dT0_i_corr_eV_dT            !> corrected T0_i in eV and derivative
real*8     :: rho0_corr                                 !> corresponding density
real*8     :: ne_SI, lambda_e_bg, nu_e_bg, t_norm       !> parameters for temperature exchange term between ion and electrons
real*8     :: dT0_i_corr_dT, dT0_e_corr_dT              !> derivatives of corrected temperatures  
real*8     :: drho0_corr_dn                             !> derivative of corrected density
real*8     :: dnu_e_bg_dTi, dnu_e_bg_dTe                !> derivative of dnu_e_bg
real*8     :: dnu_e_bg_drho                             !> derivative of dnu_e_bg

real*8, dimension(n_var,4)       :: rhs_ij
real*8, dimension(n_var,n_var,4) :: amat_ij

integer*8  :: plan
real*8     :: in_fft(1:n_plane)
complex*16 :: out_fft(1:n_plane)

#define DIM1 n_plane
#define DIM2 1:n_vertex_max*n_var*(n_order+1)

real*8, dimension(DIM1, DIM2, DIM2) :: ELM_p
real*8, dimension(DIM1, DIM2, DIM2) :: ELM_n
real*8, dimension(DIM1, DIM2, DIM2) :: ELM_k
real*8, dimension(DIM1, DIM2, DIM2) :: ELM_kn
real*8, dimension(DIM1, DIM2)       :: RHS_p
real*8, dimension(DIM1, DIM2)       :: RHS_k
real*8, dimension(DIM1, DIM2, DIM2) :: ELM_pnn

real*8, dimension(n_plane,n_gauss,n_gauss) :: x_g, x_s, x_t, x_p, x_ss, x_st, x_tt, x_sp, x_tp, x_pp
real*8, dimension(n_plane,n_gauss,n_gauss) :: y_g, y_s, y_t, y_p, y_ss, y_st, y_tt, y_sp, y_tp, y_pp
real*8, dimension(n_plane,n_gauss,n_gauss) :: current_source, particle_source
real*8, dimension(n_plane,n_gauss,n_gauss) :: heat_source, heat_source_i, heat_source_e
real*8, dimension(n_gauss, n_gauss)        :: s_norm

real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss) :: eq_g, eq_s, eq_t, eq_p, eq_ss, eq_st, eq_tt, eq_pp, eq_sp, eq_tp
real*8, dimension(n_plane,n_eq_var,n_gauss,n_gauss) :: delta_g, delta_s, delta_t, delta_p
real*8, dimension(n_plane, n_aux_var, n_gauss, n_gauss) :: eq_aux_g

real*8, dimension(:,:,:,:,:), pointer :: eq
real*8, dimension(n_var)              :: eq_px, eq_py

real*8                                :: phi_source, dPhi_source_dpsi,dummy1,dummy2, dummy3, dummy4, dummy5, dummy6, dPhi_source_dpsi2, s_factor

real*8, dimension(4), parameter  :: vr = (/1.,0.,1.,0./), vp = (/0.,1.,0.,1./), dur = (/1.,1.,0.,0./), dup = (/0.,0.,1.,1./)

! --- Guenter 2007 hybrid parallel conduction (scheme B), Galerkin in phi: q in Q1(s,t) x {HZ(1..n_tor)}
integer, parameter   :: nqh = 4*n_tor, nph = n_vertex_max*(n_order+1)*n_tor
real*8,  allocatable :: hb_M(:,:), hb_Mk(:,:), hb_G(:,:), hb_MW(:,:)
integer, allocatable :: hb_ipiv(:)
real*8  :: hb_cq(4), hb_cqz(nqh), hb_dV, hb_dk, hb_Bm, hb_chi(3), hb_psi(3), hb_c1, hb_c2, hb_ux, hb_uy, hb_h, hb_T0(nph)
integer :: kh, lh, nh, ph, qh, hb_info, hb_nt, hb_row(nph)
logical, save :: hb_check_done = .false.

eq => thread_eq(tid)%eq

ELM_p = 0.d0; ELM_n = 0.d0; ELM_k = 0.d0; ELM_kn = 0.d0
RHS_p = 0.d0; RHS_k = 0.d0
ELM   = 0.d0; RHS   = 0.d0
rhs_ij  = 0.d0
amat_ij = 0.d0

if (hybrid_par) then
  if (with_TiTe .or. n_order /= 3) then
    write(*,*) 'ERROR hybrid_par: only single T and n_order = 3 (Q1 q-space) implemented'; stop
  endif
  allocate(hb_M(nqh,nqh), hb_Mk(nqh,nqh), hb_G(nqh,nph+1), hb_MW(nqh,nph+1), hb_ipiv(nqh))
  hb_M = 0.d0; hb_Mk = 0.d0; hb_G = 0.d0
endif

! --- Take time evolution parameters from phys_module
theta = time_evol_theta
! change zeta for variable dt
zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)

! --- Do we need to use the FFT or non-FFT version?
if ( (i_tor_min == 1) .and. (i_tor_max == n_tor) ) then
  ! In case of global matrix construction:
  use_fft = n_tor > n_tor_fft_thresh
else
  ! In case of "direct construction" of harmonic matrix never FFT:
  use_fft = .false.
end if

if (use_fft) then
  ! In case of FFT, don't loop over toroidal harmonics:
  n_tor_start = 1
  n_tor_end   = 1
else
  n_tor_start = i_tor_min
  n_tor_end   = i_tor_max
end if

n_tor_local = n_tor_end - n_tor_start + 1

if (.not. ns_checked) then                                  ! EMC3 neutral sink: read the table once per rank
  !$omp critical (ns_init_lock)
  if (.not. ns_checked) call neutral_sink_init(neutral_sink_file, particle_table_file)
  !$omp end critical (ns_init_lock)
endif

!---------------------------------------------------- value of (x,y) and derivatives on Gaussian points
x_g  = 0.d0; x_s   = 0.d0; x_t   = 0.d0; x_p = 0.d0; x_st  = 0.d0; x_ss  = 0.d0; x_tt  = 0.d0; x_sp = 0.d0; x_tp = 0.d0; x_pp = 0.d0;
y_g  = 0.d0; y_s   = 0.d0; y_t   = 0.d0; y_p = 0.d0; y_st  = 0.d0; y_ss  = 0.d0; y_tt  = 0.d0; y_sp = 0.d0; y_tp = 0.d0; y_pp = 0.d0;
eq_g = 0.d0; eq_s  = 0.d0; eq_t  = 0.d0; eq_st = 0.d0; eq_ss = 0.d0; eq_tt = 0.d0;  eq_aux_g = 0.d0;
eq_p = 0.d0; eq_pp = 0.d0; eq_sp = 0.d0; eq_tp = 0.d0

delta_g = 0.d0; delta_s = 0.d0; delta_t = 0.d0; delta_p = 0.d0

eq = 0.d0

s_factor = 1.0 * bloating_factor / (n_flux - 1)
s_norm          = 0.d0
current_source  = 0.d0
particle_source = 0.d0
heat_source     = 0.d0
heat_source_i   = 0.d0
heat_source_e   = 0.d0

! --- Integrate
do i=1,n_vertex_max
  do j=1,n_order+1
    do ms=1, n_gauss
      do mt=1, n_gauss
        s_norm(ms, mt) = s_norm(ms, mt) + nodes(i)%r_tor_eq(j)*element%size(i,j)*H(i,j,ms,mt)

        do mp=1,n_plane
          do in=1,n_coord_tor
            x_g(mp,ms,mt)  = x_g(mp,ms,mt)  + nodes(i)%x(in,j,1)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord(in,mp)
            x_s(mp,ms,mt)  = x_s(mp,ms,mt)  + nodes(i)%x(in,j,1)*element%size(i,j)*H_s(i,j,ms,mt) *HZ_coord(in,mp)
            x_t(mp,ms,mt)  = x_t(mp,ms,mt)  + nodes(i)%x(in,j,1)*element%size(i,j)*H_t(i,j,ms,mt) *HZ_coord(in,mp)
            x_p(mp,ms,mt)  = x_p(mp,ms,mt)  + nodes(i)%x(in,j,1)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord_p(in,mp)
            x_ss(mp,ms,mt) = x_ss(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H_ss(i,j,ms,mt)*HZ_coord(in,mp)
            x_st(mp,ms,mt) = x_st(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H_st(i,j,ms,mt)*HZ_coord(in,mp)
            x_tt(mp,ms,mt) = x_tt(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H_tt(i,j,ms,mt)*HZ_coord(in,mp)
            x_sp(mp,ms,mt) = x_sp(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H_s(i,j,ms,mt) *HZ_coord_p(in,mp)
            x_tp(mp,ms,mt) = x_tp(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H_t(i,j,ms,mt) *HZ_coord_p(in,mp)
            x_pp(mp,ms,mt) = x_pp(mp,ms,mt) + nodes(i)%x(in,j,1)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord_pp(in,mp)

            y_g(mp,ms,mt)  = y_g(mp,ms,mt)  + nodes(i)%x(in,j,2)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord(in,mp)
            y_s(mp,ms,mt)  = y_s(mp,ms,mt)  + nodes(i)%x(in,j,2)*element%size(i,j)*H_s(i,j,ms,mt) *HZ_coord(in,mp)
            y_t(mp,ms,mt)  = y_t(mp,ms,mt)  + nodes(i)%x(in,j,2)*element%size(i,j)*H_t(i,j,ms,mt) *HZ_coord(in,mp)
            y_p(mp,ms,mt)  = y_p(mp,ms,mt)  + nodes(i)%x(in,j,2)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord_p(in,mp)
            y_ss(mp,ms,mt) = y_ss(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H_ss(i,j,ms,mt)*HZ_coord(in,mp)
            y_st(mp,ms,mt) = y_st(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H_st(i,j,ms,mt)*HZ_coord(in,mp)
            y_tt(mp,ms,mt) = y_tt(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H_tt(i,j,ms,mt)*HZ_coord(in,mp)
            y_sp(mp,ms,mt) = y_sp(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H_s(i,j,ms,mt) *HZ_coord_p(in,mp)
            y_tp(mp,ms,mt) = y_tp(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H_t(i,j,ms,mt) *HZ_coord_p(in,mp)
            y_pp(mp,ms,mt) = y_pp(mp,ms,mt) + nodes(i)%x(in,j,2)*element%size(i,j)*H(i,j,ms,mt)   *HZ_coord_pp(in,mp)
          end do
 
          do k=1,n_eq_var
            do in=1,n_tor
              eq_g(mp,k,ms,mt) = eq_g(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ(in,mp)
              eq_s(mp,k,ms,mt) = eq_s(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt)* HZ(in,mp)
              eq_t(mp,k,ms,mt) = eq_t(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt)* HZ(in,mp)
              eq_p(mp,k,ms,mt) = eq_p(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)  * HZ_p(in,mp)
              eq_pp(mp,k,ms,mt) = eq_pp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H(i,j,ms,mt)   * HZ_pp(in,mp)
              eq_sp(mp,k,ms,mt) = eq_sp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt) * HZ_p(in,mp)
              eq_tp(mp,k,ms,mt) = eq_tp(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt) * HZ_p(in,mp)
              eq_ss(mp,k,ms,mt) = eq_ss(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_ss(i,j,ms,mt)* HZ(in,mp)
              eq_st(mp,k,ms,mt) = eq_st(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_st(i,j,ms,mt)* HZ(in,mp)
              eq_tt(mp,k,ms,mt) = eq_tt(mp,k,ms,mt) + nodes(i)%values(in,j,k) * element%size(i,j) * H_tt(i,j,ms,mt)* HZ(in,mp)

              delta_g(mp,k,ms,mt) = delta_g(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H(i,j,ms,mt)   * HZ(in,mp)
              delta_s(mp,k,ms,mt) = delta_s(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_s(i,j,ms,mt) * HZ(in,mp)
              delta_t(mp,k,ms,mt) = delta_t(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H_t(i,j,ms,mt) * HZ(in,mp)
              delta_p(mp,k,ms,mt) = delta_p(mp,k,ms,mt) + nodes(i)%deltas(in,j,k) * element%size(i,j) * H(i,j,ms,mt)   * HZ_p(in,mp)
            enddo
          enddo

          ! kinetics extension
          if (use_ncs .or. use_ics) then
            do k=1, n_aux_var
              do in=1, n_tor
                eq_aux_g(mp,k,ms,mt) = eq_aux_g(mp,k,ms,mt) + aux_nodes(i)%values(in,j,k) &
                                       * element%size(i,j) * H(i,j,ms,mt) * HZ(in,mp)
              enddo
            enddo
           endif

          if (keep_current_prof) then
            do in=1,n_tor
              current_source(mp,ms,mt) = current_source(mp,ms,mt) + nodes(i)%j_source(in,j)*element%size(i,j)*H(i,j,ms,mt)*HZ(in,mp)
            end do
          end if
        enddo
      enddo
    enddo
  enddo
enddo

if (.not. maintain_profiles) then
  do ms=1, n_gauss
    do mt=1, n_gauss
      do mp=1,n_plane
        if (with_TiTe) then
          call sources(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, s_norm(ms,mt),psi_axis,psi_bnd,particle_source(mp,ms,mt),heat_source_i(mp,ms,mt),heat_source_e(mp,ms,mt))
        else
          call sources(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, s_norm(ms,mt),0.0,1.0,particle_source(mp,ms,mt),heat_source(mp,ms,mt))
        end if
      enddo
    enddo
  enddo
endif

if (eta .ne. 0.d0) then
  reta = eta_ohmic/eta
else
  reta = 0.d0
end if

! changes deltas for variable time steps
delta_g = delta_g*tstep/tstep_prev
delta_s = delta_s*tstep/tstep_prev
delta_t = delta_t*tstep/tstep_prev

!--------------------------------------------------- sum over the Gaussian integration points
do ms=1, n_gauss
  do mt=1, n_gauss
    wst = wgauss(ms)*wgauss(mt)

    do mp = 1, n_plane
      phi = 2.d0*pi*float(mp-1)/float(n_plane*n_period)
      xjac    = x_s(mp,ms,mt)*y_t(mp,ms,mt)  - x_t(mp,ms,mt)*y_s(mp,ms,mt)
      xjac_x  = (x_ss(mp,ms,mt)*y_t(mp,ms,mt)**2 - y_ss(mp,ms,mt)*x_t(mp,ms,mt)*y_t(mp,ms,mt) - 2.d0*x_st(mp,ms,mt)*y_s(mp,ms,mt)*y_t(mp,ms,mt) &
              + y_st(mp,ms,mt)*(x_s(mp,ms,mt)*y_t(mp,ms,mt) + x_t(mp,ms,mt)*y_s(mp,ms,mt))                                                      &
              + x_tt(mp,ms,mt)*y_s(mp,ms,mt)**2 - y_tt(mp,ms,mt)*x_s(mp,ms,mt)*y_s(mp,ms,mt)) / xjac
      xjac_y  = (y_tt(mp,ms,mt)*x_s(mp,ms,mt)**2 - x_tt(mp,ms,mt)*y_s(mp,ms,mt)*x_s(mp,ms,mt) - 2.d0*y_st(mp,ms,mt)*x_t(mp,ms,mt)*x_s(mp,ms,mt) &
              + x_st(mp,ms,mt)*(y_t(mp,ms,mt)*x_s(mp,ms,mt) + y_s(mp,ms,mt)*x_t(mp,ms,mt))                                                      &
              + y_ss(mp,ms,mt)*x_t(mp,ms,mt)**2 - x_ss(mp,ms,mt)*y_t(mp,ms,mt)*x_t(mp,ms,mt)) / xjac
      x_p_x = (x_sp(mp,ms,mt)*y_t(mp,ms,mt) - x_tp(mp,ms,mt)*y_s(mp,ms,mt))/xjac
      x_p_y = (x_tp(mp,ms,mt)*x_s(mp,ms,mt) - x_sp(mp,ms,mt)*x_t(mp,ms,mt))/xjac
      y_p_x = (y_sp(mp,ms,mt)*y_t(mp,ms,mt) - y_tp(mp,ms,mt)*y_s(mp,ms,mt))/xjac
      y_p_y = (y_tp(mp,ms,mt)*x_s(mp,ms,mt) - y_sp(mp,ms,mt)*x_t(mp,ms,mt))/xjac
      BigR = x_g(mp,ms,mt)

      ! Values at current time step (u^n)
      eq(1:n_var,0,0,0,1) = eq_g(mp,:,ms,mt)
      eq(1:n_var,1,0,0,1) = (y_t(mp,ms,mt)*eq_s(mp,:,ms,mt) - y_s(mp,ms,mt)*eq_t(mp,:,ms,mt))/xjac
      eq(1:n_var,0,1,0,1) = (-x_t(mp,ms,mt)*eq_s(mp,:,ms,mt) + x_s(mp,ms,mt)*eq_t(mp,:,ms,mt))/xjac
      eq(1:n_var,0,0,1,1) = eq_p(mp,:,ms,mt) - eq(1:n_var,1,0,0,1)*x_p(mp,ms,mt) - eq(1:n_var,0,1,0,1)*y_p(mp,ms,mt)
      eq(1:n_var,2,0,0,1) = (eq_ss(mp,:,ms,mt)*y_t(mp,ms,mt)**2 - 2.d0*eq_st(mp,:,ms,mt)*y_s(mp,ms,mt)*y_t(mp,ms,mt) &
                          + eq_tt(mp,:,ms,mt)*y_s(mp,ms,mt)**2                                                       &
                          + eq_s(mp,:,ms,mt)*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt))           &
                          + eq_t(mp,:,ms,mt)*(y_st(mp,ms,mt)*y_s(mp,ms,mt) - y_ss(mp,ms,mt)*y_t(mp,ms,mt)))/xjac**2  &
                          - xjac_x*(eq_s(mp,:,ms,mt)*y_t(mp,ms,mt) - eq_t(mp,:,ms,mt)*y_s(mp,ms,mt))/xjac**2
      eq(1:n_var,0,2,0,1) = (eq_ss(mp,:,ms,mt)*x_t(mp,ms,mt)**2 - 2.d0*eq_st(mp,:,ms,mt)*x_s(mp,ms,mt)*x_t(mp,ms,mt) &
                          + eq_tt(mp,:,ms,mt)*x_s(mp,ms,mt)**2                                                       &
                          + eq_s(mp,:,ms,mt)*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt))           &
                          + eq_t(mp,:,ms,mt)*(x_st(mp,ms,mt)*x_s(mp,ms,mt) - x_ss(mp,ms,mt)*x_t(mp,ms,mt)))/xjac**2  &
                          - xjac_y*(-eq_s(mp,:,ms,mt)*x_t(mp,ms,mt) + eq_t(mp,:,ms,mt)*x_s(mp,ms,mt))/xjac**2
      eq(1:n_var,1,1,0,1) = (-eq_ss(mp,:,ms,mt)*y_t(mp,ms,mt)*x_t(mp,ms,mt) - eq_tt(mp,:,ms,mt)*x_s(mp,ms,mt)*y_s(mp,ms,mt) &
                          + eq_st(mp,:,ms,mt)*(y_s(mp,ms,mt)*x_t(mp,ms,mt) + y_t(mp,ms,mt)*x_s(mp,ms,mt))                   &
                          - eq_s(mp,:,ms,mt)*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt))                  &
                          - eq_t(mp,:,ms,mt)*(x_st(mp,ms,mt)*y_s(mp,ms,mt) - x_ss(mp,ms,mt)*y_t(mp,ms,mt)))/xjac**2         &
                          - xjac_x*(-eq_s(mp,:,ms,mt)*x_t(mp,ms,mt) + eq_t(mp,:,ms,mt)*x_s(mp,ms,mt))/xjac**2
      eq_px               = (y_t(mp,ms,mt)*eq_sp(mp,:,ms,mt) - y_s(mp,ms,mt)*eq_tp(mp,:,ms,mt))/xjac
      eq_py               = (-x_t(mp,ms,mt)*eq_sp(mp,:,ms,mt) + x_s(mp,ms,mt)*eq_tp(mp,:,ms,mt))/xjac
      ! Second derivatives wrt phi not implemented in FFT, and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
!      eq(1:n_var,0,0,2,1) = eq_pp(mp,:,ms,mt) - x_pp(mp,ms,mt)*eq(1:n_var,1,0,0,1) - 2.d0*(x_p(mp,ms,mt)*eq_px + y_p(mp,ms,mt)*eq_py)            &
!                          - y_pp(mp,ms,mt)*eq(1:n_var,0,1,0,1) + 2.d0*(x_p(mp,ms,mt)*x_p_x*eq(1:n_var,1,0,0,1) + x_p(mp,ms,mt)*y_p_x*eq(1:n_var,0,1,0,1)&
!                          + y_p(mp,ms,mt)*x_p_y*eq(1:n_var,1,0,0,1) + y_p(mp,ms,mt)*y_p_y*eq(1:n_var,0,1,0,1)) + x_p(mp,ms,mt)**2*eq(1:n_var,2,0,0,1)   &
!                          + 2.d0*x_p(mp,ms,mt)*y_p(mp,ms,mt)*eq(1:n_var,1,1,0,1) + y_p(mp,ms,mt)**2*eq(1:n_var,0,2,0,1)
      eq(1:n_var,1,0,1,1) = eq_px - x_p_x*eq(1:n_var,1,0,0,1) - x_p(mp,ms,mt)*eq(1:n_var,2,0,0,1) - y_p_x*eq(1:n_var,0,1,0,1) &
                          - y_p(mp,ms,mt)*eq(1:n_var,1,1,0,1)
      eq(1:n_var,0,1,1,1) = eq_py - x_p_y*eq(1:n_var,1,0,0,1) - x_p(mp,ms,mt)*eq(1:n_var,1,1,0,1) - y_p_y*eq(1:n_var,0,1,0,1) &
                          - y_p(mp,ms,mt)*eq(1:n_var,0,2,0,1)

      ! Increments since previous time step (delta_u^(n-1))
      eq(n_var+1:2*n_var,0,0,0,1) = delta_g(mp,:,ms,mt)
      eq(n_var+1:2*n_var,1,0,0,1) = (y_t(mp,ms,mt)*delta_s(mp,:,ms,mt) - y_s(mp,ms,mt)*delta_t(mp,:,ms,mt))/xjac
      eq(n_var+1:2*n_var,0,1,0,1) = (-x_t(mp,ms,mt)*delta_s(mp,:,ms,mt) + x_s(mp,ms,mt)*delta_t(mp,:,ms,mt))/xjac
      eq(n_var+1:2*n_var,0,0,1,1) = delta_p(mp,:,ms,mt) - eq(n_var+1:2*n_var,1,0,0,1)*x_p(mp,ms,mt) - eq(n_var+1:2*n_var,0,1,0,1)*y_p(mp,ms,mt)

      ! Vacuum scalar magnetic potential (chi) and field (grad chi)
      eq(var_chi,:,:,:,1) = element%chi(mp,ms,mt,:,:,:)
      
      ! Duplicate t^n and t^(n-1) terms in FFT matrix contributions
      do m=2,4
        eq(1:n_var,:,:,:,m) = eq(1:n_var,:,:,:,1)
        eq(n_var+1:2*n_var,:,:,:,m) = eq(n_var+1:2*n_var,:,:,:,1)
        eq(var_chi,:,:,:,m) = eq(var_chi,:,:,:,1)
      end do
      
      eq(var_R,0,0,0,:) = x_g(mp,ms,mt); eq(var_R,1,0,0,:) = 1.d0 ! Cylindrical R coordinate

      psi_norm = s_norm(ms,mt)
      
      ! The Psi in the equations differs by a factor of F0 from the normal JOREK Psi
      eq( var_Psi,:,:,:,:) = eq( var_Psi,:,:,:,:)/F0
      eq(var_dPsi,:,:,:,:) = eq(var_dPsi,:,:,:,:)/F0
      eq(  var_zj,:,:,:,:) = eq(  var_zj,:,:,:,:)/F0
      eq( var_dzj,:,:,:,:) = eq( var_dzj,:,:,:,:)/F0

      eq(var_D_perp,0,0,0,:) = get_dperp(psi_norm)         ! D_perp
      eq( var_D_par,0,0,0,:) = D_par                       ! D_par

      eq(var_S_rho,0,0,0,:) = particle_source(mp,ms,mt)   ! S_rho
      if (ns_active(2)) eq(var_S_rho,0,0,0,:) = eq(var_S_rho,0,0,0,:) &   ! EMC3 ionisation-source table (explicit)
          + particle_table_scale*neutral_sink_at(2, x_g(mp,ms,mt), y_g(mp,ms,mt), mp)
      eq(  var_S_j,0,0,0,:) = current_source(mp,ms,mt)/F0 ! S_j

      ! ############ Kinetics Particle Coupling source terms ############
      eq(var_aux_E0,0,0,0,:) = 0.d0
      if (use_ncs .or. use_ics) eq(var_aux_E0,0,0,0,:) = eq_aux_g(mp, E_idx_kin, ms, mt)

      eq(var_aux_mom_par0,0,0,0,:) = 0.d0
      if (use_ncs .or. use_ics) eq(var_aux_mom_par0,0,0,0,:) = eq_aux_g(mp, mom_par_idx_kin, ms, mt)

      eq(var_aux_rho0,0,0,0,:) = 0.d0
      if (use_ncs) eq(var_aux_rho0,0,0,0,:) = eq_aux_g(mp, rho_idx_kin, ms, mt) ! only for neutral coupling scheme
      ! ##################################################################

      ! Poloidal momentum source based on artificial ExB flow - note only first order derivatives are implemented
      call potential_source(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, psi_norm, 0.0, 1.0, phi_source, dPhi_source_dpsi,dummy1,dPhi_source_dpsi2,dummy2,dummy3,dummy4,dummy5,dummy6)
      dphi_source_dpsi = dphi_source_dpsi*s_factor ! convert to local derivative within element
      eq(var_S_phi_pol,0,0,0,:) = phi_source
      eq(var_S_phi_pol,1,0,0,:) = (y_t(mp,ms,mt)*dphi_source_dpsi)/xjac
      eq(var_S_phi_pol,0,1,0,:) = (-x_t(mp,ms,mt)*dphi_source_dpsi)/xjac
      eq(var_S_phi_pol,0,0,1,:) = -eq(var_S_Phi_pol,1,0,0,:)*x_p(mp,ms,mt) - eq(var_S_Phi_pol,0,1,0,:)*y_p(mp,ms,mt)
      ! Poloidal momentum source needs to be compared with Phi excluding t derivatives - note this assumes a flux surface aligned grid
      eq(var_Phi_pol,0,0,0,1) = eq_g(mp,var_Phi,ms,mt)
      eq(var_Phi_pol,1,0,0,1) = (y_t(mp,ms,mt)*eq_s(mp,var_Phi,ms,mt))/xjac
      eq(var_Phi_pol,0,1,0,1) = (-x_t(mp,ms,mt)*eq_s(mp,var_Phi,ms,mt))/xjac
      eq(var_Phi_pol,0,0,1,1) = eq_p(mp,var_Phi,ms,mt) - eq(var_Phi_pol,1,0,0,1)*x_p(mp,ms,mt) - eq(var_Phi_pol,0,1,0,1)*y_p(mp,ms,mt)
      
      ! Equilibrium temperature and density
      if (maintain_profiles) then
        call density(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, psi_norm, 0.0, 1.0, rho0, rho0_s,dummy1,rho0_ss,dummy2,dummy3,dummy4,dummy5,dummy6)
        rho0_s = rho0_s*s_factor; rho0_ss = rho0_ss*s_factor**2    ! convert to local derivative within element
        eq(var_rho_equil,0,0,0,:) = rho0
        eq(var_rho_equil,1,0,0,:) = (y_t(mp,ms,mt)*rho0_s)/xjac
        eq(var_rho_equil,0,1,0,:) = (-x_t(mp,ms,mt)*rho0_s)/xjac
        eq(var_rho_equil,0,0,1,:) = -eq(var_rho_equil,1,0,0,:)*x_p(mp,ms,mt) - eq(var_rho_equil,0,1,0,:)*y_p(mp,ms,mt)
        eq(var_rho_equil,2,0,0,1) = (rho0_ss*y_t(mp,ms,mt)**2 + rho0_s*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2  &
                                  - xjac_x*(rho0_s*y_t(mp,ms,mt))/xjac**2
        eq(var_rho_equil,0,2,0,1) = (rho0_ss*x_t(mp,ms,mt)**2 + rho0_s*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt)))/xjac**2  &
                                  - xjac_y*(-rho0_s*x_t(mp,ms,mt))/xjac**2
        eq(var_rho_equil,1,1,0,1) = (-rho0_ss*y_t(mp,ms,mt)*x_t(mp,ms,mt) - rho0_s*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2         &
                                  - xjac_x*(-rho0_s*x_t(mp,ms,mt))/xjac**2
        ! Second derivatives wrt phi not implemented in FFT, and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
        eq(var_rho_equil,1,0,1,1) = -x_p_x*eq(var_rho_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_rho_equil,2,0,0,1) - y_p_x*eq(var_rho_equil,0,1,0,1) &
                                  - y_p(mp,ms,mt)*eq(var_rho_equil,1,1,0,1)
        eq(var_rho_equil,0,1,1,1) = -x_p_y*eq(var_rho_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_rho_equil,1,1,0,1) - y_p_y*eq(var_rho_equil,0,1,0,1) &
                                  - y_p(mp,ms,mt)*eq(var_rho_equil,0,2,0,1)

        if (with_TiTe) then
          call temperature_i(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, psi_norm, 0.0, 1.0, T0_i, T0_i_s,dummy1,T0_i_ss,dummy2,dummy3,dummy4,dummy5,dummy6)
          T0_i_s = T0_i_s*s_factor; T0_i_ss = T0_i_ss*s_factor**2   ! convert to local derivative within element
          eq(var_Ti_equil,0,0,0,:) = T0_i
          eq(var_Ti_equil,1,0,0,:) = (y_t(mp,ms,mt)*T0_i_s)/xjac
          eq(var_Ti_equil,0,1,0,:) = (-x_t(mp,ms,mt)*T0_i_s)/xjac
          eq(var_Ti_equil,0,0,1,:) = -eq(var_Ti_equil,1,0,0,:)*x_p(mp,ms,mt) - eq(var_Ti_equil,0,1,0,:)*y_p(mp,ms,mt)
          eq(var_Ti_equil,2,0,0,1) = (T0_i_ss*y_t(mp,ms,mt)**2 + T0_i_s*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_x*(T0_i_s*y_t(mp,ms,mt))/xjac**2
          eq(var_Ti_equil,0,2,0,1) = (T0_i_ss*x_t(mp,ms,mt)**2 + T0_i_s*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_y*(-T0_i_s*x_t(mp,ms,mt))/xjac**2
          eq(var_Ti_equil,1,1,0,1) = (-T0_i_ss*y_t(mp,ms,mt)*x_t(mp,ms,mt) - T0_i_s*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2         &
                                    - xjac_x*(-T0_i_s*x_t(mp,ms,mt))/xjac**2
          ! Second derivatives wrt phi not implemented in FFT, and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
          eq(var_Ti_equil,1,0,1,1) = -x_p_x*eq(var_Ti_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_Ti_equil,2,0,0,1) - y_p_x*eq(var_Ti_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_Ti_equil,1,1,0,1)
          eq(var_Ti_equil,0,1,1,1) = -x_p_y*eq(var_Ti_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_Ti_equil,1,1,0,1) - y_p_y*eq(var_Ti_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_Ti_equil,0,2,0,1)

          call temperature_e(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, psi_norm, 0.0, 1.0, T0_e, T0_e_s,dummy1,T0_e_ss,dummy2,dummy3,dummy4,dummy5,dummy6)
          T0_e_s = T0_e_s*s_factor; T0_e_ss = T0_e_ss*s_factor**2   ! convert to local derivative within element
          eq(var_Te_equil,0,0,0,:) = T0_e
          eq(var_Te_equil,1,0,0,:) = (y_t(mp,ms,mt)*T0_e_s)/xjac
          eq(var_Te_equil,0,1,0,:) = (-x_t(mp,ms,mt)*T0_e_s)/xjac
          eq(var_Te_equil,0,0,1,:) = -eq(var_Te_equil,1,0,0,:)*x_p(mp,ms,mt) - eq(var_Te_equil,0,1,0,:)*y_p(mp,ms,mt)
          eq(var_Te_equil,2,0,0,1) = (T0_e_ss*y_t(mp,ms,mt)**2 + T0_e_s*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_x*(T0_e_s*y_t(mp,ms,mt))/xjac**2
          eq(var_Te_equil,0,2,0,1) = (T0_e_ss*x_t(mp,ms,mt)**2 + T0_e_s*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_y*(-T0_e_s*x_t(mp,ms,mt))/xjac**2
          eq(var_Te_equil,1,1,0,1) = (-T0_e_ss*y_t(mp,ms,mt)*x_t(mp,ms,mt) - T0_e_s*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2         &
                                    - xjac_x*(-T0_e_s*x_t(mp,ms,mt))/xjac**2
          ! Second derivatives wrt phi not implemented in FFT, and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
          eq(var_Te_equil,1,0,1,1) = -x_p_x*eq(var_Te_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_Te_equil,2,0,0,1) - y_p_x*eq(var_Te_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_Te_equil,1,1,0,1)
          eq(var_Te_equil,0,1,1,1) = -x_p_y*eq(var_Te_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_Te_equil,1,1,0,1) - y_p_y*eq(var_Te_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_Te_equil,0,2,0,1)
        else
          call temperature(xpoint2, xcase2, y_g(mp,ms,mt), Z_xpoint, psi_norm, 0.0, 1.0, T0, T0_s,dummy1,T0_ss,dummy2,dummy3,dummy4,dummy5,dummy6)
          T0_s = T0_s*s_factor; T0_ss = T0_ss*s_factor**2   ! convert to local derivative within element
          eq(var_T_equil,0,0,0,:) = T0
          eq(var_T_equil,1,0,0,:) = (y_t(mp,ms,mt)*T0_s)/xjac
          eq(var_T_equil,0,1,0,:) = (-x_t(mp,ms,mt)*T0_s)/xjac
          eq(var_T_equil,0,0,1,:) = -eq(var_T_equil,1,0,0,:)*x_p(mp,ms,mt) - eq(var_T_equil,0,1,0,:)*y_p(mp,ms,mt)
          eq(var_T_equil,2,0,0,1) = (T0_ss*y_t(mp,ms,mt)**2 + T0_s*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_x*(T0_s*y_t(mp,ms,mt))/xjac**2
          eq(var_T_equil,0,2,0,1) = (T0_ss*x_t(mp,ms,mt)**2 + T0_s*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt)))/xjac**2  &
                                    - xjac_y*(-T0_s*x_t(mp,ms,mt))/xjac**2
          eq(var_T_equil,1,1,0,1) = (-T0_ss*y_t(mp,ms,mt)*x_t(mp,ms,mt) - T0_s*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt)))/xjac**2         &
                                    - xjac_x*(-T0_s*x_t(mp,ms,mt))/xjac**2
          ! Second derivatives wrt phi not implemented in FFT, and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
          eq(var_T_equil,1,0,1,1) = -x_p_x*eq(var_T_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_T_equil,2,0,0,1) - y_p_x*eq(var_T_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_T_equil,1,1,0,1)
          eq(var_T_equil,0,1,1,1) = -x_p_y*eq(var_T_equil,1,0,0,1) - x_p(mp,ms,mt)*eq(var_T_equil,1,1,0,1) - y_p_y*eq(var_T_equil,0,1,0,1) &
                                    - y_p(mp,ms,mt)*eq(var_T_equil,0,2,0,1)
        end if
      endif

      if (with_TiTe) then
        
        ! Perpendicular thermal conductivity
        eq(var_k_perp_i,0,0,0,:)        = get_zk_iperp(psi_norm)  ! k_i_perp
        eq(var_k_perp_e,0,0,0,:)        = get_zk_eperp(psi_norm)  ! k_e_perp

        ! Heat sources for ions and electrons
        eq(var_S_e_i,0,0,0,:) = heat_source_i(mp,ms,mt)        ! S_e_i
        eq(var_S_e_e,0,0,0,:) = heat_source_e(mp,ms,mt)        ! S_e_e
        
        ! Resistivity
        if (eta_T_dependent) then                                                        
          eq(    var_eta,0,0,0,:) = eta*(corr_neg_temp(eq(var_Te,0,0,0,1))/Te_0)**(-1.5d0)               ! eta 
          eq(var_deta_dT,0,0,0,:) = -1.5d0*eta*corr_neg_temp(eq(var_Te,0,0,0,1))**(-2.5d0)*Te_0**(1.5d0) ! deta/dT 
        else
          eq(    var_eta,0,0,0,:) = eta
          eq(var_deta_dT,0,0,0,:) = 0.d0
        end if

        ! Perpendicular viscosity
        if (visco_T_dependent) then  
          eq(var_visco    ,0,0,0,:) = visco*(corr_neg_temp(eq(var_Te,0,0,0,1))/Te_0)**(-1.5d0)               ! visco
          eq(var_dvisco_dT,0,0,0,:) = -1.5d0*visco*corr_neg_temp(eq(var_Te,0,0,0,1))**(-2.5d0)*Te_0**(1.5d0) ! dvisco/dT
        else
          eq(var_visco    ,0,0,0,:) = visco
          eq(var_dvisco_dT,0,0,0,:) = 0.d0
        end if

        ! Parallel thermal conductivity
        if (zkpar_T_dependent) then                                                                 
          eq(    var_k_par_i,0,0,0,:) = ZK_i_par*(corr_neg_temp(eq(var_Ti,0,0,0,1))/Ti_0)**(2.5d0)                       ! k_par for ions
          eq(var_dk_par_dT_i,0,0,0,:) = 2.5d0*ZK_i_par*corr_neg_temp(eq(var_Ti,0,0,0,1))**(1.5d0)*Ti_0**(-2.5d0)         ! dk_par_i_dT_i
          eq(    var_k_par_e,0,0,0,:) = ZK_e_par*(corr_neg_temp(eq(var_Te,0,0,0,1))/Te_0)**(2.5d0)                       ! k_par for e
          eq(var_dk_par_dT_e,0,0,0,:) = 2.5d0*ZK_e_par*corr_neg_temp(eq(var_Te,0,0,0,1))**(1.5d0)*Te_0**(-2.5d0)         ! dk_par_e_dT_e
          if (eq(var_k_par_i,0,0,0,1) .gt. zk_par_max) then
            eq(    var_k_par_i,0,0,0,:) = zk_par_max
            eq(var_dk_par_dT_i,0,0,0,:) = 0.d0
          end if
          if (eq(var_k_par_e,0,0,0,1) .gt. zk_par_max) then
            eq(    var_k_par_e,0,0,0,:) = zk_par_max
            eq(var_dk_par_dT_e,0,0,0,:) = 0.d0
          end if
        else
          eq(    var_k_par_i,0,0,0,:) = zk_i_par
          eq(var_dk_par_dT_i,0,0,0,:) = 0.d0
          eq(    var_k_par_e,0,0,0,:) = zk_e_par
          eq(var_dk_par_dT_e,0,0,0,:) = 0.d0
        end if
         
        ! Thermalization in Temperature evolution

        ! see corr_neg page in the jorek wiki, short explanation in models/corr_neg_include.f90 
        T0_i_corr    = corr_neg_temp(eq(var_Ti,0,0,0,1))  ! corrected ion temperature
        T0_e_corr    = corr_neg_temp(eq(var_Te,0,0,0,1))  ! corrected electron temperature
        rho0_corr    = corr_neg_dens(eq(var_rho,0,0,0,1))  ! corrected density

        dT0_i_corr_dT= dcorr_neg_temp_dT(eq(var_Ti,0,0,0,1))   ! derivative of corrected ion temperature
        dT0_e_corr_dT= dcorr_neg_temp_dT(eq(var_Te,0,0,0,1))   ! derivative of corrected electron temperature
        drho0_corr_dn= dcorr_neg_dens_drho(eq(var_rho,0,0,0,1)) ! dericative of corrected density

        T0_e_corr_eV = T0_e_corr/(EL_CHG*MU_ZERO*central_density*1.d20) ! electron temperature in eV
        T0_i_corr_eV = T0_i_corr/(EL_CHG*MU_ZERO*central_density*1.d20) ! ion temperature in eV
        dT0_e_corr_eV_dT = dT0_e_corr_dT/(EL_CHG*MU_ZERO*central_density*1.d20)
        dT0_i_corr_eV_dT = dT0_i_corr_dT/(EL_CHG*MU_ZERO*central_density*1.d20)

        ne_SI = rho0_corr * 1.d20 * central_density  ! density in SI units
        if (ne_SI < 1.d16) ne_SI = 1.d16   ! prevent absurd number in the coulomb lambda

        ! the equations for collision frequency nu_e_bg and Coulomb lambda were taken from NRL plasmaformulary 2013 p.34
        ! equations were written down in cgs in the source and were modfied to match SI units below
        if ((T0_i_corr*MASS_ELECTRON/(central_mass*ATOMIC_MASS_UNIT)<T0_e_corr) .and. (T0_e_corr_eV<10)) then 
          lambda_e_bg  = 23.d0 - log((ne_SI*1.d-6)**0.5*T0_e_corr_eV**(-1.5)) ! Assuming bg_charge is 1! --> Coulomb lambda
        else if ((T0_i_corr_eV*MASS_ELECTRON/(central_mass*ATOMIC_MASS_UNIT) < 10) .and. (10<T0_e_corr_eV)) then
          lambda_e_bg  = 24.d0 - log((ne_SI*1.d-6)**0.5*T0_e_corr_eV**(-1.0))
        else
          lambda_e_bg  = 30.d0 - log((ne_SI*1.d-6)**0.5*T0_i_corr_eV**(-1.5)/central_mass)
        end if
        nu_e_bg      = 1.8d-19*(1.d6*MASS_ELECTRON*ATOMIC_MASS_UNIT*central_mass) ** 0.5&
                     * (1.d14*central_density*rho0_corr) * lambda_e_bg &
                     / (1.d3*(MASS_ELECTRON*T0_i_corr+T0_e_corr*ATOMIC_MASS_UNIT*central_mass)&
                     / (EL_CHG * MU_ZERO * central_density * 1.d20)) ** 1.5 ! Assuming bg_charge is 1! --> collision frequency
        if (nu_e_bg < 0.) nu_e_bg = 0.
      
        !Converting the energy transfer rate from s^-1 to JOREK unit
        t_norm   = sqrt(MU_ZERO * central_mass * ATOMIC_MASS_UNIT * central_density * 1.d20) ! normalization coefficient
        nu_e_bg  = nu_e_bg * t_norm                                                     ! normalised collision frequency

        eq(var_dTe_i,0,0,0,:) = nu_e_bg * (T0_e_corr - T0_i_corr) * rho0_corr          ! dTe_i - temperature exchange term

        ! --- derivatives of dTe_i for amats (of temperatures and density)
        ! --- We negelect the coulomb log's derivatives due to their smallness

        dnu_e_bg_dTi    = -1.5*MASS_ELECTRON*nu_e_bg*dT0_i_corr_dT / (MASS_ELECTRON*T0_i_corr + ATOMIC_MASS_UNIT*central_mass*T0_e_corr)
        dnu_e_bg_dTe    = -1.5*ATOMIC_MASS_UNIT*central_mass*nu_e_bg*dT0_e_corr_dT &
                        / (MASS_ELECTRON*T0_i_corr + ATOMIC_MASS_UNIT*central_mass*T0_e_corr)

        dnu_e_bg_drho   = nu_e_bg * drho0_corr_dn / rho0_corr

        eq(var_ddTe_i_dT_i,0,0,0,:)  = dnu_e_bg_dTi * (T0_e_corr - T0_i_corr) * rho0_corr - nu_e_bg * dT0_i_corr_dT * rho0_corr
        eq(var_ddTe_i_dT_e,0,0,0,:)  = dnu_e_bg_dTe * (T0_e_corr - T0_i_corr) * rho0_corr + nu_e_bg * dT0_e_corr_dT * rho0_corr
        eq(var_ddTe_i_drho,0,0,0,:)  = dnu_e_bg_drho * (T0_e_corr - T0_i_corr) * rho0_corr &
                                + nu_e_bg * (T0_e_corr - T0_i_corr) * drho0_corr_dn

      else !>>> if not with_TiTe
        eq(var_k_perp,0,0,0,:)        = get_zkperp(psi_norm) * corr_neg_dens(eq(var_rho,0,0,0,1))  ! Perpendicular thermal conductivity ! TEMP for EMC3: kappa_perp = (g-1) chi t_norm rho (local)    
        eq(   var_S_e,0,0,0,:)        = heat_source(mp,ms,mt)       ! S_e
        if (ns_active(1)) then                                   ! EMC3 neutral energy sink, faded as T -> 0 (explicit)
          T_nsink = corr_neg_temp(eq(var_T,0,0,0,1))
          eq(var_S_e,0,0,0,:) = eq(var_S_e,0,0,0,:) - neutral_sink_scale*neutral_sink_at(1, x_g(mp,ms,mt), y_g(mp,ms,mt), mp) &
                                * T_nsink/(T_nsink + neutral_sink_Tcut)
        endif
        if (pos_relax_tau > 0.d0) then                        ! positivity relaxation (explicit, logged in diagnose_*: P_pos)
          T_pos = eq(var_T,0,0,0,1)                           ! dT/dt = (Tfloor - T)/tau_eff where T < Tfloor; tau_eff >= tstep
          if (T_pos < pos_relax_Tfloor) eq(var_S_e,0,0,0,:) = eq(var_S_e,0,0,0,:) &
              + corr_neg_dens(eq(var_rho,0,0,0,1))*(pos_relax_Tfloor - T_pos)/max(pos_relax_tau, tstep)
        endif
        ! Resistivity
        if (eta_T_dependent) then
          eq(    var_eta,0,0,0,:) = eta*(corr_neg_temp(eq(var_T,0,0,0,1))/T_0)**(-1.5d0)               ! eta 
          eq(var_deta_dT,0,0,0,:) = -1.5d0*eta*corr_neg_temp(eq(var_T,0,0,0,1))**(-2.5d0)*T_0**(1.5d0) ! deta/dT 
        else
          eq(    var_eta,0,0,0,:) = eta
          eq(var_deta_dT,0,0,0,:) = 0.d0
        end if
        ! Viscosity
        if (visco_T_dependent) then
          eq(    var_visco,0,0,0,:) = visco*(corr_neg_temp(eq(var_T,0,0,0,1))/T_0)**(-1.5d0)               ! visco 
          eq(var_dvisco_dT,0,0,0,:) = -1.5d0*visco*corr_neg_temp(eq(var_T,0,0,0,1))**(-2.5d0)*T_0**(1.5d0) ! dvisco/dT
        else
          eq(    var_visco,0,0,0,:) = visco
          eq(var_dvisco_dT,0,0,0,:) = 0.d0
        end if
        ! Parallel thermal conductivity
        if (zkpar_T_dependent) then
          eq(    var_k_par,0,0,0,:) = zk_par*(corr_neg_temp(eq(var_T,0,0,0,1))/T_0)**(2.5d0)               ! k_par 
          eq(var_dk_par_dT,0,0,0,:) = 2.5d0*zk_par*corr_neg_temp(eq(var_T,0,0,0,1))**(1.5d0)*T_0**(-2.5d0) ! dk_par_dT 
          if (zkpar_picard) eq(var_dk_par_dT,0,0,0,:) = 0.d0     ! TEST: Picard linearization of Spitzer kappa_par
          if (eq(var_k_par,0,0,0,1) .gt. zk_par_max) then
            eq(    var_k_par,0,0,0,:) = zk_par_max
            eq(var_dk_par_dT,0,0,0,:) = 0.d0
          end if
        else
          eq(    var_k_par,0,0,0,:) = zk_par
          eq(var_dk_par_dT,0,0,0,:) = 0.d0
        end if
      end if
      
      ! --- Increase diffusivity if very small density or temperature
      if (eq(var_rho,0,0,0,1) .lt. D_prof_neg_thresh) then
        eq(var_D_perp,0,0,0,:) = D_prof_neg       
      endif
      if ( with_TiTe ) then ! (with_TiTe) ****************************************************
        if (eq(var_Ti,0,0,0,1) .lt. ZK_prof_neg_thresh) then
          eq(var_k_perp_i,0,0,0,:) = ZK_prof_neg       
        endif
        if (eq(var_Te,0,0,0,1) .lt. ZK_prof_neg_thresh) then
          eq(var_k_perp_e,0,0,0,:) = ZK_prof_neg       
        endif
      else ! (with_TiTe), i.e. with single temperature ***************************************
        if (eq(var_T,0,0,0,1) .lt. ZK_prof_neg_thresh) then
          eq(var_k_perp,0,0,0,:) = ZK_prof_neg       
        endif
        if (eq(var_T,0,0,0,1) .lt. ZK_par_neg_thresh) then        ! parallel replacement (model-600 analogue): energy-conserving,
          eq(    var_k_par,0,0,0,:) = ZK_par_neg                    ! re-opens kappa_par where corr_neg would floor it; enters the
          eq(var_dk_par_dT,0,0,0,:) = 0.d0                          ! hybrid term via hb_dk below. Preset thresh = 0: set it explicitly!
        endif
      endif ! (with_TiTe) ********************************************************************

      ! Auxiliary variables (aux)
      call get_auxiliary(eq)

      if (hybrid_par) then
        hb_dV  = wst*BigR*xjac                                              ! same weight as rhs_ij/amat_ij
        hb_Bm  = sqrt(eq(var_B2,0,0,0,1))
        hb_dk  = eq(var_k_par,0,0,0,1) - eq(var_k_perp,0,0,0,1)             ! after the neg-thresh switches, as conforming
        hb_chi = (/ eq(var_chi,1,0,0,1), eq(var_chi,0,1,0,1), eq(var_chi,0,0,1,1) /)
        hb_psi = (/ eq(var_Psi,1,0,0,1), eq(var_Psi,0,1,0,1), eq(var_Psi,0,0,1,1) /)   ! already /F0
        hb_cq  = (/ 1.d0, xgauss(ms), xgauss(mt), xgauss(ms)*xgauss(mt) /)
        do nh = 1, n_tor
          hb_cqz(4*nh-3:4*nh) = hb_cq*HZ(nh,mp)
        enddo
        do qh = 1, nqh
          hb_M (:,qh) = hb_M (:,qh) + hb_dV      *hb_cqz*hb_cqz(qh)
          hb_Mk(:,qh) = hb_Mk(:,qh) + hb_dV*hb_dk*hb_cqz*hb_cqz(qh)
        enddo
        ! g0 = int c b.grad(T0 - T0_equil), full phi derivative at fixed (R,Z)
        hb_G(:,nph+1) = hb_G(:,nph+1) + hb_dV*hb_cqz/hb_Bm*hyb_b0par(                                 &
             (/ eq(var_T,1,0,0,1)-eq(var_T_equil,1,0,0,1), eq(var_T,0,1,0,1)-eq(var_T_equil,0,1,0,1), &
                eq(var_T,0,0,1,1)-eq(var_T_equil,0,0,1,1) /), hb_chi, hb_psi, BigR)
        ! G: b.grad(H_kl Z_n) = c1 Z_n + c2 Z_n'   (c1: in-plane + moving-grid -x_p,-y_p part; c2: d/dphi coefficient)
        do kh = 1, n_vertex_max
          do lh = 1, n_order+1
            hb_h  = H(kh,lh,ms,mt)*element%size(kh,lh)
            hb_ux = ( y_t(mp,ms,mt)*h_s(kh,lh,ms,mt) - y_s(mp,ms,mt)*h_t(kh,lh,ms,mt))*element%size(kh,lh)/xjac
            hb_uy = (-x_t(mp,ms,mt)*h_s(kh,lh,ms,mt) + x_s(mp,ms,mt)*h_t(kh,lh,ms,mt))*element%size(kh,lh)/xjac
            hb_c1 = hyb_b0par((/ hb_ux, hb_uy, -hb_ux*x_p(mp,ms,mt) - hb_uy*y_p(mp,ms,mt) /), hb_chi, hb_psi, BigR)/hb_Bm
            hb_c2 = hyb_b0par((/ 0.d0, 0.d0, hb_h /), hb_chi, hb_psi, BigR)/hb_Bm
            do nh = 1, n_tor
              ph = ((kh-1)*(n_order+1) + (lh-1))*n_tor + nh
              hb_G(:,ph) = hb_G(:,ph) + hb_dV*hb_cqz*(hb_c1*HZ(nh,mp) + hb_c2*HZ_p(nh,mp))
            enddo
          enddo
        enddo
      endif

      do i=1,n_vertex_max
        do j=1,n_order+1
          do im=n_tor_start,n_tor_end
            if (use_fft) then
              index_ij =       n_var*(n_order+1)*(i-1) +       n_var*(j-1) + 1
            else
              index_ij = n_tor_local*n_var*(n_order+1)*(i-1) + n_tor_local*n_var*(j-1) + im - n_tor_start +1 
            end if
            
            ! Test function (v)
            eq(var_v,0,0,0,:) =  H(i,j,ms,mt)*element%size(i,j)*vr
            eq(var_v,1,0,0,:) = (y_t(mp,ms,mt)*h_s(i,j,ms,mt) - y_s(mp,ms,mt)*h_t(i,j,ms,mt))*element%size(i,j)*vr/xjac
            eq(var_v,0,1,0,:) = (-x_t(mp,ms,mt)*h_s(i,j,ms,mt) + x_s(mp,ms,mt)*h_t(i,j,ms,mt))*element%size(i,j)*vr/xjac
            eq(var_v,0,0,1,:) = H(i,j,ms,mt)*element%size(i,j)*vp - eq(var_v,1,0,0,:)*x_p(mp,ms,mt) - eq(var_v,0,1,0,:)*y_p(mp,ms,mt)
            eq(var_v,2,0,0,:) = (h_ss(i,j,ms,mt)*y_t(mp,ms,mt)**2 - 2.d0*h_st(i,j,ms,mt)*y_s(mp,ms,mt)*y_t(mp,ms,mt)                       &
	                              + h_tt(i,j,ms,mt)*y_s(mp,ms,mt)**2                                                                           &
	                              + h_s(i,j,ms,mt)*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt))                               &
                                  + h_t(i,j,ms,mt)*(y_st(mp,ms,mt)*y_s(mp,ms,mt) - y_ss(mp,ms,mt)*y_t(mp,ms,mt)))*element%size(i,j)*vr/xjac**2 &
                                  - xjac_x*(h_s(i,j,ms,mt)*y_t(mp,ms,mt) - h_t(i,j,ms,mt)*y_s(mp,ms,mt))*element%size(i,j)*vr/xjac**2
            eq(var_v,0,2,0,:) = (h_ss(i,j,ms,mt)*x_t(mp,ms,mt)**2 - 2.d0*h_st(i,j,ms,mt)*x_s(mp,ms,mt)*x_t(mp,ms,mt)                    &
                                  + h_tt(i,j,ms,mt)*x_s(mp,ms,mt)**2                                                                        &
                                  + h_s(i,j,ms,mt)*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt))                            &
                                  + h_t(i,j,ms,mt)*(x_st(mp,ms,mt)*x_s(mp,ms,mt) - x_ss(mp,ms,mt)*x_t(mp,ms,mt)))*element%size(i,j)*vr/xjac**2 &
           	                      - xjac_y*(-h_s(i,j,ms,mt)*x_t(mp,ms,mt) + h_t(i,j,ms,mt)*x_s(mp,ms,mt))*element%size(i,j)*vr/xjac**2
            eq(var_v,1,1,0,:) = (-h_ss(i,j,ms,mt)*y_t(mp,ms,mt)*x_t(mp,ms,mt) - h_tt(i,j,ms,mt)*x_s(mp,ms,mt)*y_s(mp,ms,mt)                &
                                  + h_st(i,j,ms,mt)*(y_s(mp,ms,mt)*x_t(mp,ms,mt) + y_t(mp,ms,mt)*x_s(mp,ms,mt))                                &
                                  - h_s(i,j,ms,mt)*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt))                               &
                                  - h_t(i,j,ms,mt)*(x_st(mp,ms,mt)*y_s(mp,ms,mt) - x_ss(mp,ms,mt)*y_t(mp,ms,mt)))*element%size(i,j)*vr/xjac**2 &
                                  - xjac_x*(-h_s(i,j,ms,mt)*x_t(mp,ms,mt) + h_t(i,j,ms,mt)*x_s(mp,ms,mt))*element%size(i,j)*vr/xjac**2
            v_px                  = (y_t(mp,ms,mt)*h_s(i,j,ms,mt) - y_s(mp,ms,mt)*h_t(i,j,ms,mt))*element%size(i,j)/xjac
            v_py                  = (-x_t(mp,ms,mt)*h_s(i,j,ms,mt) + x_s(mp,ms,mt)*h_t(i,j,ms,mt))*element%size(i,j)/xjac
            ! Second derivatives wrt phi not implemented in FFT,
            ! and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
!            eq(var_v,0,0,2,:) = -H(i,j,ms,mt)*element%size(i,j)*vr - x_pp(mp,ms,mt)*eq(var_v,1,0,0,:) - 2.d0*(x_p(mp,ms,mt)*v_px &
!                                  + y_p(mp,ms,mt)*v_py)*vp - y_pp(mp,ms,mt)*eq(var_v,0,1,0,:) + 2.d0*(x_p(mp,ms,mt)*x_p_x*eq(var_v,1,0,0,:) &
!                                  + x_p(mp,ms,mt)*y_p_x*eq(var_v,0,1,0,:) + y_p(mp,ms,mt)*x_p_y*eq(var_v,1,0,0,:) &
!                                  + y_p(mp,ms,mt)*y_p_y*eq(var_v,0,1,0,:)) + x_p(mp,ms,mt)**2*eq(var_v,2,0,0,:) &
!                                  + 2.d0*x_p(mp,ms,mt)*y_p(mp,ms,mt)*eq(var_v,1,1,0,:) + y_p(mp,ms,mt)**2*eq(var_v,0,2,0,:)
            eq(var_v,1,0,1,:) = v_px*vp - x_p_x*eq(var_v,1,0,0,:) - x_p(mp,ms,mt)*eq(var_v,2,0,0,:) - y_p_x*eq(var_v,0,1,0,:) &
                                  - y_p(mp,ms,mt)*eq(var_v,1,1,0,:)
            eq(var_v,0,1,1,:) = v_py*vp - x_p_y*eq(var_v,1,0,0,:) - y_p(mp,ms,mt)*eq(var_v,0,2,0,:) - y_p_y*eq(var_v,0,1,0,:) &
                                  - x_p(mp,ms,mt)*eq(var_v,1,1,0,:)
            
            
          call get_rhs(rhs_ij, eq, psi_norm)
           
            ! kinetics extension - only impurities for now
            ! if (use_ncs .or. use_ics) then
              ! aux_E0 = eq_aux_g(mp, E_idx_kin, ms, mt)
              ! aux_mom_par0 = eq_aux_g(mp, mom_par_idx_kin,  ms, mt) 
              ! vpar0        = eq_g(mp, var_Vpar, ms, mt)

              ! rhs_ij(var_T, 1) = rhs_ij(var_T, 1) &
              !                   + eq(var_v,0,0,0,1) * aux_E0 * tstep ! &
              !                     ! - (gamma-1.d0) * eq(var_v,0,0,0,1) * aux_mom_par0 * vpar0 * tstep 
            ! endif

           ! Add Jacobian pre-factor to contributions
           do i_var=1,n_var
             rhs_ij(i_var,:) = rhs_ij(i_var,:)*wst*BigR*xjac
           enddo

           ! Fill up RHS
           do i_var = 1, n_var
             if (use_fft) then
                RHS_p(mp, index_ij+(i_var-1)*(n_tor_local)) = RHS_p(mp, index_ij+(i_var-1)*(n_tor_local)) + rhs_ij(i_var, 1)
                RHS_k(mp, index_ij+(i_var-1)*(n_tor_local)) = RHS_k(mp, index_ij+(i_var-1)*(n_tor_local)) + rhs_ij(i_var, 2)
             else
              RHS(index_ij+(i_var-1)*(n_tor_local)) = RHS(index_ij+(i_var-1)*(n_tor_local)) + (rhs_ij(i_var, 1)*HZ(im,mp) + rhs_ij(i_var, 2)*HZ_p(im,mp))
             endif
           enddo
            
            do k=1,n_vertex_max
              do l=1,n_order+1
                do in = n_tor_start,n_tor_end
                  if (use_fft) then
                    index_kl =       n_var*(n_order+1)*(k-1) +       n_var*(l-1) + 1
                  else
                    index_kl = n_tor_local*n_var*(n_order+1)*(k-1) + n_tor_local*n_var*(l-1) + in - n_tor_start +1
                  endif
                  
                  ! Unknown increments to next time step (delta u^n)
                  eq(var_varStar,0,0,0,:) = H(k,l,ms,mt)*element%size(k,l)*dur
                  eq(var_varStar,1,0,0,:) = (y_t(mp,ms,mt)*h_s(k,l,ms,mt) - y_s(mp,ms,mt)*h_t(k,l,ms,mt))*element%size(k,l)*dur/xjac
                  eq(var_varStar,0,1,0,:) = (-x_t(mp,ms,mt)*h_s(k,l,ms,mt) + x_s(mp,ms,mt)*h_t(k,l,ms,mt))*element%size(k,l)*dur/xjac
                  eq(var_varStar,0,0,1,:) = H(k,l,ms,mt)*element%size(k,l)*dup - eq(var_varStar,1,0,0,:)*x_p(mp,ms,mt) - eq(var_varStar,0,1,0,:)*y_p(mp,ms,mt)
                  eq(var_varStar,2,0,0,:) = (h_ss(k,l,ms,mt)*y_t(mp,ms,mt)**2 - 2.d0*h_st(k,l,ms,mt)*y_s(mp,ms,mt)*y_t(mp,ms,mt)                        &
                                        + h_tt(k,l,ms,mt)*y_s(mp,ms,mt)**2                                                                            &
                                        + h_s(k,l,ms,mt)*(y_st(mp,ms,mt)*y_t(mp,ms,mt) - y_tt(mp,ms,mt)*y_s(mp,ms,mt))                                &
                                        + h_t(k,l,ms,mt)*(y_st(mp,ms,mt)*y_s(mp,ms,mt) - y_ss(mp,ms,mt)*y_t(mp,ms,mt)))*element%size(k,l)*dur/xjac**2 &	
                                        - xjac_x*(h_s(k,l,ms,mt)*y_t(mp,ms,mt) - h_t(k,l,ms,mt)*y_s(mp,ms,mt))*element%size(k,l)*dur/xjac**2
                  eq(var_varStar,0,2,0,:) = (h_ss(k,l,ms,mt)*x_t(mp,ms,mt)**2 - 2.d0*h_st(k,l,ms,mt)*x_s(mp,ms,mt)*x_t(mp,ms,mt)                        &
                                        + h_tt(k,l,ms,mt)*x_s(mp,ms,mt)**2                                                                            &
                                        + h_s(k,l,ms,mt)*(x_st(mp,ms,mt)*x_t(mp,ms,mt) - x_tt(mp,ms,mt)*x_s(mp,ms,mt))                                &
                                        + h_t(k,l,ms,mt)*(x_st(mp,ms,mt)*x_s(mp,ms,mt) - x_ss(mp,ms,mt)*x_t(mp,ms,mt)))*element%size(k,l)*dur/xjac**2 &
                                        - xjac_y*(-h_s(k,l,ms,mt)*x_t(mp,ms,mt) + h_t(k,l,ms,mt)*x_s(mp,ms,mt))*element%size(k,l)*dur/xjac**2
                  eq(var_varStar,1,1,0,:) = (-h_ss(k,l,ms,mt)*y_t(mp,ms,mt)*x_t(mp,ms,mt) - h_tt(k,l,ms,mt)*x_s(mp,ms,mt)*y_s(mp,ms,mt)                 &
     	                                  + h_st(k,l,ms,mt)*(y_s(mp,ms,mt)*x_t(mp,ms,mt)  + y_t(mp,ms,mt)*x_s(mp,ms,mt))                                &
                                        - h_s(k,l,ms,mt)*(x_st(mp,ms,mt)*y_t(mp,ms,mt) - x_tt(mp,ms,mt)*y_s(mp,ms,mt))                                &
                                        - h_t(k,l,ms,mt)*(x_st(mp,ms,mt)*y_s(mp,ms,mt) - x_ss(mp,ms,mt)*y_t(mp,ms,mt)))*element%size(k,l)*dur/xjac**2 &
                                        - xjac_x*(-h_s(k,l,ms,mt)*x_t(mp,ms,mt) + h_t(k,l,ms,mt)*x_s(mp,ms,mt))*element%size(k,l)*dur/xjac**2
                  u_px                  = (y_t(mp,ms,mt)*h_s(k,l,ms,mt) - y_s(mp,ms,mt)*h_t(k,l,ms,mt))*element%size(k,l)/xjac
                  u_py                  = (-x_t(mp,ms,mt)*h_s(k,l,ms,mt) + x_s(mp,ms,mt)*h_t(k,l,ms,mt))*element%size(k,l)/xjac
                  ! Second derivatives wrt phi not implemented in FFT, 
                  ! and not necessary for stabilization (2nd derivatives only appear in hyperdissipation terms)
!                  eq(var_varStar,0,0,2,:) = -H(k,l,ms,mt)*element%size(k,l)*dur - x_pp(mp,ms,mt)*eq(var_varStar,1,0,0,:) - 2.d0*(x_p(mp,ms,mt)*u_px &
!                                        + y_p(mp,ms,mt)*u_py)*dup - y_pp(mp,ms,mt)*eq(var_varStar,0,1,0,:) + 2.d0*(x_p(mp,ms,mt)*x_p_x*eq(var_varStar,1,0,0,:) &
!                                        + x_p(mp,ms,mt)*y_p_x*eq(var_varStar,0,1,0,:) + y_p(mp,ms,mt)*x_p_y*eq(var_varStar,1,0,0,:) &
!                                        + y_p(mp,ms,mt)*y_p_y*eq(var_varStar,0,1,0,:)) + x_p(mp,ms,mt)**2*eq(var_varStar,2,0,0,:)             &
!                                        + 2.d0*x_p(mp,ms,mt)*y_p(mp,ms,mt)*eq(var_varStar,1,1,0,:) + y_p(mp,ms,mt)**2*eq(var_varStar,0,2,0,:)
                  eq(var_varStar,1,0,1,:) = u_px*dup - x_p_x*eq(var_varStar,1,0,0,:) - x_p(mp,ms,mt)*eq(var_varStar,2,0,0,:) - y_p_x*eq(var_varStar,0,1,0,:) &
                                        - y_p(mp,ms,mt)*eq(var_varStar,1,1,0,:)
                  eq(var_varStar,0,1,1,:) = u_py*dup - x_p_y*eq(var_varStar,1,0,0,:) - y_p(mp,ms,mt)*eq(var_varStar,0,2,0,:) - y_p_y*eq(var_varStar,0,1,0,:) &
                                        - x_p(mp,ms,mt)*eq(var_varStar,1,1,0,:)
  
                  ! Unknown increments to next time step, neglecting poloidal derivatives (for poloidal momentum source)
                  eq(var_varStar_pol,0,0,0,:) = H(k,l,ms,mt)*element%size(k,l)*dur
                  eq(var_varStar_pol,1,0,0,:) = (y_t(mp,ms,mt)*h_s(k,l,ms,mt))*element%size(k,l)*dur/xjac
                  eq(var_varStar_pol,0,1,0,:) = (-x_t(mp,ms,mt)*h_s(k,l,ms,mt))*element%size(k,l)*dur/xjac
                  eq(var_varStar_pol,0,0,1,:) = H(k,l,ms,mt)*element%size(k,l)*dup - eq(var_varStar_pol,1,0,0,:)*x_p(mp,ms,mt) - eq(var_varStar_pol,0,1,0,:)*y_p(mp,ms,mt)      

                  call get_amat(amat_ij, eq, psi_norm)                
                  
                  ! Include pre-factor to contribution
                  do i_var = 1, n_var
                    do j_var = 1, n_var 
                      if ((j_var .eq. var_Psi) .or. (j_var .eq. var_zj)) then
                        prefactor =  wst*BigR*xjac/F0
                      else
                        prefactor =  wst*BigR*xjac
                      endif
                    
                      amat_ij(i_var, j_var,:) = amat_ij(i_var, j_var,:)*prefactor
                    enddo ! j_var
                  enddo ! i_var

                  ! Fill up ELM
                  do i_var = 1, n_var
                    ij = index_ij + (i_var - 1)*n_tor_local
                    do j_var = 1, n_var 
                      kl = index_kl + (j_var - 1)*n_tor_local
                  
                      if (use_fft) then
                        ELM_p(mp,ij,kl)  =  ELM_p(mp,ij,kl)  + amat_ij(i_var, j_var, 1)
                        ELM_k(mp,ij,kl)  =  ELM_k(mp,ij,kl)  + amat_ij(i_var, j_var, 2)
                        ELM_n(mp,ij,kl)  =  ELM_n(mp,ij,kl)  + amat_ij(i_var, j_var, 3)
                        ELM_kn(mp,ij,kl) =  ELM_kn(mp,ij,kl) + amat_ij(i_var, j_var, 4)
                      else
                        ELM(ij,kl) = ELM(ij,kl) + (amat_ij(i_var,j_var,1)*HZ(im,mp)*HZ(in,mp)   + amat_ij(i_var,j_var,2)*HZ_p(im,mp)*HZ(in,mp) &
                                                 +  amat_ij(i_var,j_var,3)*HZ(im,mp)*HZ_p(in,mp) + amat_ij(i_var,j_var,4)*HZ_p(im,mp)*HZ_p(in,mp))
                      endif
                    enddo ! j_var
                  enddo ! i_var
                end do ! in loop (n_tor, or not...)
              end do ! l loop (n_order+1)
            end do ! k loop (n_vertex)
          end do ! im loop (n_tor, or not...)
        end do ! j loop
      end do ! i loop
    end do ! mp loop (n_plane)
  end do ! ms loop
end do ! mt loop


if (use_fft) then
  do i=1,n_vertex_max*n_var*(n_order+1)
    do j=1, n_vertex_max*n_var*(n_order+1)
      in_fft =  ELM_p(1:n_plane,i,j)

#ifdef USE_FFTW
      call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
      call my_fft(in_fft, out_fft, n_plane)
#endif
    
      do k=1,(n_tor+1)/2
        index_k = n_tor*(i-1) + max(2*(k-1),1)

        do m=1,(n_tor+1)/2
          index_m = n_tor*(j-1) + max(2*(m-1),1)
          l = (k-1) + (m-1)

          if ((l .ge. 0) .and. (l .le. n_plane/2)) then
            ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1))
            ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1))
            ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(l+1))
            ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(l+1))
          else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
            ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1))
            ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1))
            ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(abs(l)+1))
            ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - real(out_fft(abs(l)+1))
          end if

          l = (k-1) - (m-1)

          if ((l .ge. 0) .and. (l .le. n_plane/2)) then
            ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1))
            ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1))
            ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1))
            ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1))
          else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
            ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1))
            ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1))
            ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1))
            ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1))
          end if
        end do
      end do
    end do
  end do

  do i=1,n_vertex_max*n_var*(n_order+1)
    do j=1, n_vertex_max*n_var*(n_order+1)
      if (maxval(abs(ELM_n(1:n_plane,i,j))) .ne. 0.d0) then
        in_fft =  ELM_n(1:n_plane,i,j)

#ifdef USE_FFTW
        call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
        call my_fft(in_fft, out_fft, n_plane)
#endif

        do k=1,(n_tor+1)/2
          index_k = n_tor*(i-1) + max(2*(k-1),1)

          do m=1,(n_tor+1)/2
            im = max(2*(m-1),1)
            index_m = n_tor*(j-1) + max(2*(m-1),1)
            l = (k-1) + (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(im))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(im))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(im))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(im))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(im))
            end if

            l = (k-1) - (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(l+1)) * float(mode(im))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - real(out_fft(l+1)) * float(mode(im))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(im))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(im))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - real(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(im))
            end if
          end do
        end do
      end if
    end do
  end do

  do i=1,n_vertex_max*n_var*(n_order+1)
    do j=1, n_vertex_max*n_var*(n_order+1)
      if (maxval(abs(ELM_k(1:n_plane,i,j))) .ne. 0.d0) then
        in_fft =  ELM_k(1:n_plane,i,j)

#ifdef USE_FFTW
        call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
        call my_fft(in_fft, out_fft, n_plane)
#endif
    
        do k=1,(n_tor+1)/2
          ik      = max(2*(k-1),1)
          index_k = n_tor*(i-1) + max(2*(k-1),1)

          do m=1,(n_tor+1)/2
            index_m = n_tor*(j-1) + max(2*(m-1),1)
            l = (k-1) + (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(l+1)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(l+1)) * float(mode(ik))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + real(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(abs(l)+1)) * float(mode(ik))
            end if

            l = (k-1) - (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + imag(out_fft(l+1)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(l+1)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - real(out_fft(l+1)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + imag(out_fft(l+1)) * float(mode(ik))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - imag(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + real(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - real(out_fft(abs(l)+1)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(ik))
            end if
          end do
        end do
      end if
    end do
  end do

  do i=1,n_vertex_max*n_var*(n_order+1)
    do j=1, n_vertex_max*n_var*(n_order+1)
      if (maxval(abs(ELM_kn(1:n_plane,i,j))) .ne. 0.d0) then
        in_fft =  ELM_kn(1:n_plane,i,j)

#ifdef USE_FFTW
        call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
        call my_fft(in_fft, out_fft, n_plane)
#endif
    
        do k=1,(n_tor+1)/2
          ik      = max(2*(k-1),1)
          index_k = n_tor*(i-1) + max(2*(k-1),1)

          do m=1,(n_tor+1)/2
            im      = max(2*(m-1),1)
            index_m = n_tor*(j-1) + max(2*(m-1),1)
            l = (k-1) + (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   - real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
            end if

            l = (k-1) - (m-1)

            if ((l .ge. 0) .and. (l .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   - imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) + imag(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(l+1)) * float(mode(im)) * float(mode(ik))
            else if ((l .lt. 0) .and. (abs(l) .le. n_plane/2)) then
              ELM(index_k,  index_m  ) = ELM(index_k,  index_m)   + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m  ) = ELM(index_k+1,index_m)   + imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k,  index_m+1) = ELM(index_k,  index_m+1) - imag(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
              ELM(index_k+1,index_m+1) = ELM(index_k+1,index_m+1) + real(out_fft(abs(l)+1)) * float(mode(im)) * float(mode(ik))
            end if
          end do
        end do
      end if
    end do
  end do

  ELM = 0.5d0 * ELM

  do j=1, n_vertex_max*n_var*(n_order+1)
    in_fft = RHS_p(1:n_plane,j)

#ifdef USE_FFTW
    call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
    call my_fft(in_fft, out_fft, n_plane)
#endif
  
    index = n_tor*(j-1) + 1
    RHS(index) = real(out_fft(1))

    do k=2,(n_tor+1)/2
      index = n_tor*(j-1) + 2*(k-1)
      RHS(index)   =   real(out_fft(k))
      RHS(index+1) = - imag(out_fft(k))
    end do
  end do

  do j=1, n_vertex_max*n_var*(n_order+1)
    in_fft = RHS_k(1:n_plane,j)

#ifdef USE_FFTW
    call dfftw_execute_dft_r2c(fftw_plan, in_fft, out_fft)
#else
    call my_fft(in_fft, out_fft, n_plane)
#endif

    index = n_tor*(j-1) + 1
    ik    = 1
    RHS(index) = RHS(index) + imag(out_fft(1)) * float(mode(ik))

    do k=2,(n_tor+1)/2
      ik    = max(2*(k-1),1)
      index = n_tor*(j-1) + 2*(k-1)
      RHS(index)   = RHS(index)   + imag(out_fft(k)) * float(mode(ik))
      RHS(index+1) = RHS(index+1) + real(out_fft(k)) * float(mode(ik))
    end do
  end do
end if ! use fft

if (hybrid_par) then
  ! --- self-check (once): g0 must equal G . T0 exactly (tests G indexing, HZ/HZ_p and the moving-grid term)
  if (.not. hb_check_done .and. .not. maintain_profiles .and. maxval(abs(hb_G(:,nph+1))) > 0.d0) then
    do kh = 1, n_vertex_max; do lh = 1, n_order+1; do nh = 1, n_tor
      hb_T0(((kh-1)*(n_order+1) + (lh-1))*n_tor + nh) = nodes(kh)%values(nh,lh,var_T)
    enddo; enddo; enddo
    !$omp critical (hb_check)
    write(*,'(A,2ES12.4)') ' [hybrid_par] check |g0 - G.T0|, |g0| =', &
         maxval(abs(hb_G(:,nph+1) - matmul(hb_G(:,1:nph), hb_T0))), maxval(abs(hb_G(:,nph+1)))
    hb_check_done = .true.
    !$omp end critical (hb_check)
  endif
  ! --- Eq. 3: W = M^-1 G, w0 = M^-1 g0 (one factorisation; hb_G is overwritten by [W | w0])
  call dgesv(nqh, nph+1, hb_M, nqh, hb_ipiv, hb_G, nqh, hb_info)
  if (hb_info /= 0) then
    write(*,*) 'ERROR hybrid_par: singular q mass matrix (n_plane too small for n_tor?), info =', hb_info; stop
  endif
  hb_MW = matmul(hb_Mk, hb_G)
  ! --- row map, valid for the FFT (global) and direct (mode-family) layouts
  hb_nt = i_tor_max - i_tor_min + 1
  do kh = 1, n_vertex_max; do lh = 1, n_order+1; do nh = 1, n_tor
    ph = ((kh-1)*(n_order+1) + (lh-1))*n_tor + nh
    hb_row(ph) = 0
    if (nh >= i_tor_min .and. nh <= i_tor_max) &
      hb_row(ph) = hb_nt*(n_var*(n_order+1)*(kh-1) + n_var*(lh-1) + var_T - 1) + nh - i_tor_min + 1
  enddo; enddo; enddo
  ! --- Eq. 4: K = W^T M_k W into T-T (all harmonic pairs in range), residual -tstep*K T0 into RHS
  do ph = 1, nph
    if (hb_row(ph) == 0) cycle
    RHS(hb_row(ph)) = RHS(hb_row(ph)) - tstep*dot_product(hb_G(:,ph), hb_MW(:,nph+1))
    do qh = 1, nph
      if (hb_row(qh) == 0) cycle
      ELM(hb_row(ph),hb_row(qh)) = ELM(hb_row(ph),hb_row(qh)) + theta*tstep*dot_product(hb_G(:,ph), hb_MW(:,qh))
    enddo
  enddo
endif

return
end subroutine element_matrix_fft


subroutine my_fft(in_fft,out_fft,n)

implicit none
      
real*8     :: in_fft(*)
complex*16 :: out_fft(*)

integer    :: i, n    
real*8     :: tmp_fft(2*n+2)
      
tmp_fft(1:n) = in_fft(1:n)
      
call RFT2(tmp_fft,n,1)
      
do i=1,n
  out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i))
enddo
      
return
end subroutine my_fft

! numeric twin of B0_parderiv
pure real*8 function hyb_b0par(a, chi, psi, R)
  implicit none
  real*8, intent(in) :: a(3), chi(3), psi(3), R
  hyb_b0par = a(1)*chi(1) + a(2)*chi(2) + a(3)*chi(3)/R**2                                &
            + ((a(2)*psi(3) - a(3)*psi(2))*chi(1) + (a(3)*psi(1) - a(1)*psi(3))*chi(2)   &
            +  (a(1)*psi(2) - a(2)*psi(1))*chi(3))/R
end function hyb_b0par

subroutine get_auxiliary(eq)
  use data_structure
  use constants
  use mod_parameters
  use phys_module
  use mod_equations

  implicit none

  real*8, dimension(:,:,:,:,:), pointer, intent(inout) :: eq
  
#include "aux_automatic.h"
end subroutine

subroutine get_rhs(rhs_ij, eq, psi_norm)
  use data_structure
  use constants
  use mod_parameters
  use phys_module
  use mod_equations
  
  implicit none

  real*8, dimension(n_var,4), intent(inout)       :: rhs_ij
  real*8, dimension(:,:,:,:,:), pointer, intent(in) :: eq
  real*8, intent(in) :: psi_norm
  real*8     :: theta, zeta, reta, freeze_flag, core_freeze ! whether to freeze Psi (magnetic evolution)
  real*8 :: hyb_off
  
  ! --- Take time evolution parameters from phys_module
  theta = time_evol_theta
  ! change zeta for variable dt
  zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)
  if (eta .ne. 0.d0) then
    reta = eta_ohmic/eta
  else
    reta = 0.d0
  end if

  freeze_flag = merge(1.d0, 0.d0, freeze_psi_dynamics)
  core_freeze = merge(0.5d0 - 0.5d0*tanh((psi_norm - core_freeze_s0)/core_freeze_sig), &
                       0.d0, use_core_freeze)
  hyb_off = merge(0.d0, 1.d0, hybrid_par)
  
#include "rhs_automatic.h"
end subroutine

subroutine get_amat(amat_ij, eq, psi_norm)
  use data_structure
  use constants
  use mod_parameters
  use phys_module
  use mod_equations
  
  implicit none

  real*8, dimension(n_var,n_var,4), intent(inout) :: amat_ij
  real*8, dimension(:,:,:,:,:), pointer, intent(in) :: eq
  real*8, intent(in) :: psi_norm
  real*8     :: theta, zeta, reta, freeze_flag, core_freeze
  real*8     :: hyb_off
  
  ! --- Take time evolution parameters from phys_module
  theta = time_evol_theta
  ! change zeta for variable dt
  zeta  = time_evol_zeta * 2.0d0 * tstep / (tstep + tstep_prev)
  if (eta .ne. 0.d0) then
    reta = eta_ohmic/eta
  else
    reta = 0.d0
  end if

  freeze_flag = merge(1.d0, 0.d0, freeze_psi_dynamics)
  core_freeze = merge(0.5d0 - 0.5d0*tanh((psi_norm - core_freeze_s0)/core_freeze_sig), &
                       0.d0, use_core_freeze)
  hyb_off = merge(0.d0, 1.d0, hybrid_par)
  
#include "amat_automatic.h"
end subroutine

end module mod_elt_matrix_fft
