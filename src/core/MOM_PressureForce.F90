! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

!> A thin wrapper for Boussinesq/non-Boussinesq forms of the pressure force calculation.
module MOM_PressureForce

use MOM_diag_mediator, only : diag_ctrl, time_type
use MOM_domains, only : MOM_domain_type
use MOM_error_handler, only : MOM_error, MOM_mesg, FATAL, WARNING, is_root_pe
use MOM_file_parser, only : get_param, log_version, param_file_type
use MOM_grid, only : ocean_grid_type
use MOM_grid_containers, only : grid_core_type, grid_core
use MOM_PressureForce_FV, only : PressureForce_FV_Bouss, PressureForce_FV_nonBouss
use MOM_PressureForce_FV, only : PressureForce_FV_init
use MOM_PressureForce_FV, only : PressureForce_FV_CS, PF_FV_AD_type, PF_FV_opts_CS
use MOM_PressureForce_FV, only : PressureForce_FV_pre, PressureForce_FV_post
use MOM_PressureForce_Mont, only : PressureForce_Mont_Bouss, PressureForce_Mont_nonBouss
use MOM_PressureForce_Mont, only : PressureForce_Mont_init
use MOM_PressureForce_Mont, only : PressureForce_Mont_CS, PF_Mont_opts_CS, PF_vgrid_consts_CS
use MOM_PressureForce_Mont, only : PressureForce_Mont_pre, PressureForce_Mont_post
use MOM_self_attr_load, only : SAL_CS, SAL_scalar_CS
use MOM_tidal_forcing, only : tidal_forcing_CS, tidal_opts_CS, tidal_forcing_time
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs, accel_diag_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use array_mod, only : RealArray_t
use box_mod, only : Box_t
use MOM_density_integrals, only : PressureForce_tv_type
use MOM_ALE, only: ALE_CS
implicit none ; private

#include <MOM_memory.h>

public PressureForce, PressureForce_init

!> Pressure force control structure
type, public :: PressureForce_CS ; private
  logical :: Analytic_FV_PGF !< If true, use the analytic finite volume form
                             !! (Adcroft et al., Ocean Mod. 2008) of the PGF.
  !> Control structure for the analytically integrated finite volume pressure force
  type(PressureForce_FV_CS) :: PressureForce_FV
  !> Control structure for the Montgomery potential form of pressure force
  type(PressureForce_Mont_CS) :: PressureForce_Mont
end type PressureForce_CS

type(SAL_scalar_CS), target :: SAL_off   !< The SAL options passed to the kernels when SAL is not in use
type(tidal_opts_CS), target :: tides_off !< The tidal options passed to the kernels when tides are not in use

contains

!> A thin layer between the model and the Boussinesq and non-Boussinesq pressure force routines.
subroutine PressureForce(h, tv, PFu, PFv, G, GV, US, CS, ALE_CSp, ADp, p_atm, pbce, eta)
  type(ocean_grid_type),   intent(in)  :: G    !< The ocean's grid structure
  type(verticalGrid_type), intent(in)  :: GV   !< The ocean's vertical grid structure
  type(unit_scale_type),   intent(in)  :: US   !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                           intent(in)  :: h    !< Layer thicknesses [H ~> m or kg m-2]
  type(thermo_var_ptrs),   intent(in)  :: tv   !< A structure pointing to various thermodynamic variables
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), &
                           intent(out) :: PFu  !< Zonal pressure force acceleration [L T-2 ~> m s-2]
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), &
                           intent(out) :: PFv  !< Meridional pressure force acceleration [L T-2 ~> m s-2]
  type(PressureForce_CS),  intent(inout) :: CS !< Pressure force control structure
  type(ALE_CS),            pointer     :: ALE_CSp !< ALE control structure
  type(accel_diag_ptrs),   pointer     :: ADp !< Acceleration diagnostic pointers
  real, dimension(:,:),    pointer     :: p_atm !< The pressure at the ice-ocean or
                                               !! atmosphere-ocean interface [R L2 T-2 ~> Pa].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                 optional, intent(out) :: pbce !< The baroclinic pressure anomaly in each layer
                                               !! due to eta anomalies [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1].
  real, dimension(SZI_(G),SZJ_(G)), &
                 optional, intent(out) :: eta  !< The bottom mass used to calculate PFu and PFv,
                                               !! [H ~> m or kg m-2], with any tidal contributions.
  ! Local variables
  real, dimension(SZI_(G),SZJ_(G)) :: &
    e_sal, &          ! The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
    e_tidal_eq, &     ! The bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
    e_tidal_sal, &    ! The bottom geopotential anomaly due to harmonic self-attraction and loading
                      ! specific to tides [Z ~> m].
    e_sal_and_tide, & ! The summation of self-attraction and loading and tidal forcing [Z ~> m].
    e_sal_diag        ! e_sal as the finite volume forms post it, before any later change to it [Z ~> m].
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)) :: &
    MassWt_u    ! The fractional mass weighting at a u-point [nondim].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)) :: &
    MassWt_v    ! The fractional mass weighting at a v-point [nondim].
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)) :: &
    rho_pgf, rho_stanley_pgf ! Density [R ~> kg m-3] from EOS with and without SGS T variance
                             ! in Stanley parameterization.
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)) :: &
    p_stanley   ! Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)) :: &
    S_t, S_b, & ! Top and bottom edge values for linear reconstructions
                ! of salinity within each layer [S ~> ppt].
    T_t, T_b    ! Top and bottom edge values for linear reconstructions
                ! of temperature within each layer [C ~> degC].
  type(PressureForce_tv_type) :: tv_a ! Copies of the thermodynamic variables used by this call tree
  type(PF_FV_AD_type) :: AD_a ! Copies of the acceleration diagnostics in ADp
  type(RealArray_t) :: p_atm_a ! A copy of p_atm, if it is associated [R L2 T-2 ~> Pa]
  type(RealArray_t) :: pbce_a  ! A copy of pbce, if it is present [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1]
  type(RealArray_t) :: eta_a   ! A copy of eta, if it is present [H ~> m or kg m-2]
  type(RealArray_t) :: h_a, PFu_a, PFv_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, &
                       e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, MassWt_v_a, p_stanley_a, rho_pgf_a, &
                       rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a ! Copies of the arrays passed to PressureForce_TR
  type(Box_t) :: bxH0  ! The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t) :: bxQ0  ! The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t) :: bxU0  ! The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t) :: bxV0  ! The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
  type(Box_t) :: bxHface ! h-points on both sides of the u and v faces, [IscB:IecB+1, JscB:JecB+1, 1:nz]
  type(Box_t) :: bxHintI ! Interior interfaces, [isc:iec, jsc:jec, 2:nz]
  type(Box_t) :: bxHbuf  ! h-points beside the faces in the mixed and buffer layers,
                         ! [IscB:IecB+1, JscB:JecB+1, 1:nk_rho_varies]
  type(Box_t) :: bxHisop ! h-points beside the faces in the interior layers,
                         ! [IscB:IecB+1, JscB:JecB+1, nk_rho_varies+1:nz]
  type(Box_t) :: bxHhalo ! h-points with a halo of one point, [isc-1:iec+1, jsc-1:jec+1, 1:nz]
  type(Box_t) :: bxUintf ! u-points at every interface, [IscB:IecB, jsc:jec, 1:nz+1]
  type(Box_t) :: bxVintf ! v-points at every interface, [isc:iec, JscB:JecB, 1:nz+1]
  type(SAL_scalar_CS), pointer :: sal_opts  ! The SAL options passed to the kernels
  type(tidal_opts_CS), pointer :: tide_opts ! The tidal options passed to PressureForce_FV_nonBouss
  type(SAL_CS),        pointer :: SAL_CSp   ! The SAL control structure of the form in use, passed whole to calc_SAL
  real :: now ! The relative time compared with the tidal reference [T ~> s]

  ! The base boxes, one per stagger, over the computational domain and every layer.  Every kernel of
  ! the call tree iterates them or a box grown from them.
  call bxH0%safe_alloc(ndims=3) ; call bxQ0%safe_alloc(ndims=3)
  call bxU0%safe_alloc(ndims=3) ; call bxV0%safe_alloc(ndims=3)
  call bxH0%set(idxS=[G%isc,G%jsc,1], idxE=[G%iec,G%jec,GV%ke])
  call bxQ0%set(idxS=[G%IscB,G%JscB,1], idxE=[G%IecB,G%JecB,GV%ke])
  call bxU0%set(idxS=[G%IscB,G%jsc,1], idxE=[G%IecB,G%jec,GV%ke])
  call bxV0%set(idxS=[G%isc,G%JscB,1], idxE=[G%iec,G%JecB,GV%ke])
  ! The h-points on both sides of every u and v face, which the face pressure gradients difference;
  ! built from bxQ0 because the range starts at Isq and Jsq.  Used by PressureForce_FV_Bouss,
  ! PressureForce_FV_nonBouss, PressureForce_Mont_Bouss, PressureForce_Mont_nonBouss, Set_pbce_Bouss,
  ! Set_pbce_nonBouss, calc_SAL and the density integrals, and passed as the dza range of
  ! int_specific_vol_dp_TR by PressureForce_FV_nonBouss.
  bxHface = bxQ0%growBy(lo=[0,0,0], hi=[1,1,0])
  ! The interior interfaces, with no horizontal halo.  Used by PressureForce_Mont_nonBouss and
  ! Set_pbce_nonBouss.
  bxHintI = bxH0%growBy(lo=[0,0,-1], hi=[0,0,0])
  ! bxHface split at nk_rho_varies into the variable-density mixed and buffer layers and the interior
  ! layers below them; built from bxQ0 for the same reason as bxHface.  Used by PressureForce_FV_Bouss,
  ! PressureForce_FV_nonBouss, PressureForce_Mont_Bouss and PressureForce_Mont_nonBouss.
  bxHbuf = bxQ0%growBy(lo=[0,0,0], hi=[1,1,GV%nk_rho_varies-GV%ke])
  bxHisop = bxQ0%growBy(lo=[0,0,-GV%nk_rho_varies], hi=[1,1,0])
  ! The h-points where PressureForce_Mont_nonBouss has int_specific_vol_dp_TR compute dz_geo for the
  ! self-attraction and loading; a halo of one point covers bxHface, where dz_geo is summed into the
  ! sea surface height, in either memory mode.
  bxHhalo = bxH0%growBy(lo=[1,1,0], hi=[1,1,0])
  ! The u- and v-points at every interface, for the corrections to intx_za and inty_za in
  ! PressureForce_FV_Bouss and to intx_pa and inty_pa in PressureForce_FV_nonBouss.
  bxUintf = bxU0%growBy(lo=[0,0,0], hi=[0,0,1])
  bxVintf = bxV0%growBy(lo=[0,0,0], hi=[0,0,1])
  if (CS%Analytic_FV_PGF) then
    call PressureForce_FV_pre(bxH0, bxQ0, bxHface, h, tv, G, GV, US, CS%PressureForce_FV, ALE_CSp, e_sal, e_tidal_eq, &
                              e_tidal_sal, e_sal_and_tide, T_t, T_b, S_t, S_b)
  else
    call PressureForce_Mont_pre(bxH0, bxHface, h, tv, G, GV, US, CS%PressureForce_Mont, e_sal, e_tidal_eq, &
                                e_tidal_sal)
  endif

  call tv_a%build_from(tv)
  if (associated(ADp)) call AD_a%build_from(ADp)
  if (associated(p_atm)) call p_atm_a%alloc(lb=LBOUND(p_atm), ub=UBOUND(p_atm), source=p_atm)
  if (present(pbce)) call pbce_a%alloc(lb=LBOUND(pbce), ub=UBOUND(pbce), source=pbce)
  if (present(eta)) call eta_a%alloc(lb=LBOUND(eta), ub=UBOUND(eta), source=eta)
  call h_a%alloc(lb=LBOUND(h), ub=UBOUND(h), source=h)
  call PFu_a%alloc(lb=LBOUND(PFu), ub=UBOUND(PFu), source=PFu)
  call PFv_a%alloc(lb=LBOUND(PFv), ub=UBOUND(PFv), source=PFv)
  call e_sal_a%alloc(lb=LBOUND(e_sal), ub=UBOUND(e_sal), source=e_sal)
  call e_tidal_eq_a%alloc(lb=LBOUND(e_tidal_eq), ub=UBOUND(e_tidal_eq), source=e_tidal_eq)
  call e_tidal_sal_a%alloc(lb=LBOUND(e_tidal_sal), ub=UBOUND(e_tidal_sal), source=e_tidal_sal)
  call e_sal_and_tide_a%alloc(lb=LBOUND(e_sal_and_tide), ub=UBOUND(e_sal_and_tide), source=e_sal_and_tide)
  call e_sal_diag_a%alloc(lb=LBOUND(e_sal_diag), ub=UBOUND(e_sal_diag), source=e_sal_diag)
  call MassWt_u_a%alloc(lb=LBOUND(MassWt_u), ub=UBOUND(MassWt_u), source=MassWt_u)
  call MassWt_v_a%alloc(lb=LBOUND(MassWt_v), ub=UBOUND(MassWt_v), source=MassWt_v)
  call p_stanley_a%alloc(lb=LBOUND(p_stanley), ub=UBOUND(p_stanley), source=p_stanley)
  call rho_pgf_a%alloc(lb=LBOUND(rho_pgf), ub=UBOUND(rho_pgf), source=rho_pgf)
  call rho_stanley_pgf_a%alloc(lb=LBOUND(rho_stanley_pgf), ub=UBOUND(rho_stanley_pgf), source=rho_stanley_pgf)
  call T_t_a%alloc(lb=LBOUND(T_t), ub=UBOUND(T_t), source=T_t)
  call T_b_a%alloc(lb=LBOUND(T_b), ub=UBOUND(T_b), source=T_b)
  call S_t_a%alloc(lb=LBOUND(S_t), ub=UBOUND(S_t), source=S_t)
  call S_b_a%alloc(lb=LBOUND(S_b), ub=UBOUND(S_b), source=S_b)
  sal_opts => SAL_off ; tide_opts => tides_off ; now = 0.0
  if (CS%Analytic_FV_PGF) then
    SAL_CSp => CS%PressureForce_FV%SAL_CSp
    if (associated(CS%PressureForce_FV%SAL_CSp)) sal_opts => CS%PressureForce_FV%SAL_CSp%SAL_scalar_CS
    if (associated(CS%PressureForce_FV%tides_CSp)) tide_opts => CS%PressureForce_FV%tides_CSp%tidal_opts_CS
    if (.not.GV%Boussinesq) then
      if (CS%PressureForce_FV%PF_FV_opts_CS%tides) then
        if (.not.((CS%PressureForce_FV%PF_FV_opts_CS%tides_answer_date>20230630) .or. &
                  (.not.GV%semi_Boussinesq))) &
          now = tidal_forcing_time(CS%PressureForce_FV%Time, US, CS%PressureForce_FV%tides_CSp)
      endif
    endif
  else
    SAL_CSp => CS%PressureForce_Mont%SAL_CSp
    if (associated(CS%PressureForce_Mont%SAL_CSp)) sal_opts => CS%PressureForce_Mont%SAL_CSp%SAL_scalar_CS
  endif
  call PressureForce_TR(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, bxUintf, bxVintf, h_a, &
                        tv_a, PFu_a, PFv_a, grid_core(G), G%Domain, G%Z_ref, G%Domain%symmetric, G%HI%turns, &
                        US%L_T_to_m_s, US%RL2_T2_to_Pa, US%R_to_kg_m3, US%Z_to_m, GV%Boussinesq, CS%Analytic_FV_PGF, &
                        CS%PressureForce_FV%PF_vgrid_consts_CS, CS%PressureForce_FV%PF_FV_opts_CS, &
                        CS%PressureForce_Mont%PF_vgrid_consts_CS, CS%PressureForce_Mont%PF_Mont_opts_CS, &
                        CS%PressureForce_Mont%PFu_bc, CS%PressureForce_Mont%PFv_bc, sal_opts, SAL_CSp, tide_opts, now, &
                        associated(ALE_CSp), AD_a, p_atm_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, &
                        e_sal_diag_a, MassWt_u_a, MassWt_v_a, p_stanley_a, rho_pgf_a, rho_stanley_pgf_a, T_t_a, T_b_a, &
                        S_t_a, S_b_a, pbce_a, eta_a)
  call bxH0%free() ; call bxQ0%free() ; call bxHface%free() ; call bxHintI%free()
  call bxHbuf%free() ; call bxHisop%free() ; call bxU0%free() ; call bxV0%free()
  call bxHhalo%free() ; call bxUintf%free() ; call bxVintf%free()
  call tv_a%free()
  if (associated(ADp)) call AD_a%copy_back(ADp)
  if (present(pbce)) call pbce_a%copy2F(pbce)
  if (present(eta)) call eta_a%copy2F(eta)
  call p_atm_a%free() ; call pbce_a%free() ; call eta_a%free()
  call PFu_a%copy2F(PFu)
  call PFv_a%copy2F(PFv)
  call e_sal_a%copy2F(e_sal)
  call e_tidal_eq_a%copy2F(e_tidal_eq)
  call e_tidal_sal_a%copy2F(e_tidal_sal)
  call e_sal_and_tide_a%copy2F(e_sal_and_tide)
  call e_sal_diag_a%copy2F(e_sal_diag)
  call MassWt_u_a%copy2F(MassWt_u)
  call MassWt_v_a%copy2F(MassWt_v)
  call p_stanley_a%copy2F(p_stanley)
  call rho_pgf_a%copy2F(rho_pgf)
  call rho_stanley_pgf_a%copy2F(rho_stanley_pgf)
  call T_t_a%copy2F(T_t)
  call T_b_a%copy2F(T_b)
  call S_t_a%copy2F(S_t)
  call S_b_a%copy2F(S_b)
  call h_a%free() ; call PFu_a%free() ; call PFv_a%free() ; call e_sal_a%free() ; call e_tidal_eq_a%free()
  call e_tidal_sal_a%free() ; call e_sal_and_tide_a%free() ; call e_sal_diag_a%free() ; call MassWt_u_a%free()
  call MassWt_v_a%free() ; call p_stanley_a%free() ; call rho_pgf_a%free() ; call rho_stanley_pgf_a%free()
  call T_t_a%free() ; call T_b_a%free() ; call S_t_a%free() ; call S_b_a%free()

  if (CS%Analytic_FV_PGF) then
    call PressureForce_FV_post(G, GV, CS%PressureForce_FV, ADp, e_sal_diag, e_tidal_eq, e_tidal_sal, &
                               e_sal_and_tide, MassWt_u, MassWt_v, p_stanley, rho_pgf, rho_stanley_pgf)
  else
    call PressureForce_Mont_post(G, CS%PressureForce_Mont, e_sal, e_tidal_eq, e_tidal_sal)
  endif

end subroutine PressureForce

!> The implementation of PressureForce (the root of its call tree): calls the finite volume or
!! Montgomery potential form of the pressure force, in its Boussinesq or non-Boussinesq version.
subroutine PressureForce_TR(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, bxUintf, bxVintf, &
                            h_a, tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, L_T_to_m_s, &
                            RL2_T2_to_Pa, R_to_kg_m3, Z_to_m, Boussinesq, Analytic_FV_PGF, FV_vgrid, FV_opts, &
                            Mont_vgrid, Mont_opts, PFu_bc_a, PFv_bc_a, sal_opts, SAL_CSp, tide_opts, now, have_ALE, &
                            AD_a, p_atm_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, e_sal_diag_a, &
                            MassWt_u_a, MassWt_v_a, p_stanley_a, rho_pgf_a, rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, &
                            S_b_a, pbce_a, eta_a)
  type(Box_t),             intent(in)  :: bxH0 !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),             intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                               !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),             intent(in)  :: bxU0 !< The u-point box of the whole column,
                                               !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),             intent(in)  :: bxV0 !< The v-point box of the whole column,
                                               !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),             intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                  !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),             intent(in)  :: bxHintI !< Interior interfaces, [is:ie, js:je, ks+1:ke]
  type(Box_t),             intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer layers,
                                                 !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),             intent(in)  :: bxHisop !< h-points beside the faces in the interior layers,
                                                  !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(Box_t),             intent(in)  :: bxHhalo !< h-points with a halo of one point, [is-1:ie+1, js-1:je+1, ks:ke]
  type(Box_t),             intent(in)  :: bxUintf !< u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
  type(Box_t),             intent(in)  :: bxVintf !< v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
  type(RealArray_t),       intent(in)  :: h_a  !< Layer thicknesses [H ~> m or kg m-2]
  type(PressureForce_tv_type), intent(in)  :: tv_a !< A structure pointing to various thermodynamic variables
  type(RealArray_t),       intent(inout) :: PFu_a  !< Zonal pressure force acceleration [L T-2 ~> m s-2]
  type(RealArray_t),       intent(inout) :: PFv_a  !< Meridional pressure force acceleration [L T-2 ~> m s-2]
  type(grid_core_type),    intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(MOM_domain_type),   pointer, intent(in) :: Domain !< The ocean model domain,
                                               !! passed whole to calc_SAL
  real,                    intent(in)  :: Z_ref
    !< A reference value for all geometric height fields, such as bathyT [Z ~> m].
  logical,                 intent(in)  :: symmetric
    !< True if symmetric memory is used with this domain.
  integer,                 intent(in)  :: turns !< Number of quarter-turn rotations from input to model
  real,                    intent(in)  :: L_T_to_m_s
    !< Convert lateral velocities from L T-1 to m s-1                         [T m L-1 s-1 ~> 1]
  real,                    intent(in)  :: RL2_T2_to_Pa
    !< Convert pressures from R L2 T-2 to Pa                                [Pa T2 R-1 L-2 ~> 1]
  real,                    intent(in)  :: R_to_kg_m3
    !< A constant that translates the units of density to kilograms per meter cubed [kg m-3 R-1 ~> 1]
  real,                    intent(in)  :: Z_to_m
    !< A constant that translates distances in the units of depth to meters              [m Z-1 ~> 1]
  logical,                 intent(in)  :: Boussinesq !< If true, make the Boussinesq approximation.
  logical,                 intent(in)  :: Analytic_FV_PGF !< If true, use the analytic finite volume form
                             !! (Adcroft et al., Ocean Mod. 2008) of the PGF.
  type(PF_vgrid_consts_CS), intent(in) :: FV_vgrid !< The vertical grid constants of the finite volume form
  type(PF_FV_opts_CS),     intent(in)  :: FV_opts !< Finite volume PGF options
  type(PF_vgrid_consts_CS), intent(in) :: Mont_vgrid !< The vertical grid constants of the Montgomery form
  type(PF_Mont_opts_CS),   intent(in)  :: Mont_opts !< Montgomery potential PGF options
  type(RealArray_t),       intent(inout) :: PFu_bc_a !< Zonal accelerations due to pressure gradients
                                               !! deriving from density gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),       intent(inout) :: PFv_bc_a !< Meridional accelerations due to pressure gradients
                                               !! deriving from density gradients within layers [L T-2 ~> m s-2].
  type(SAL_scalar_CS),     intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),            pointer     :: SAL_CSp !< SAL control structure
  type(tidal_opts_CS),     intent(in)  :: tide_opts !< Tidal options and fields
  real,                    intent(in)  :: now !< The relative time compared with the tidal
                                              !! reference [T ~> s]
  logical,                 intent(in)  :: have_ALE !< True if an ALE control structure is in use
  type(PF_FV_AD_type),     intent(inout) :: AD_a !< Copies of the acceleration diagnostics
  type(RealArray_t),       intent(in)  :: p_atm_a !< The pressure at the ice-ocean or
                                               !! atmosphere-ocean interface [R L2 T-2 ~> Pa].
  type(RealArray_t),       intent(inout) :: e_sal_a !< The bottom geopotential anomaly due to
                                               !! self-attraction and loading [Z ~> m].
  type(RealArray_t),       intent(inout) :: e_tidal_eq_a !< The bottom geopotential anomaly due to tidal
                                               !! forces from astronomical sources [Z ~> m].
  type(RealArray_t),       intent(inout) :: e_tidal_sal_a !< The bottom geopotential anomaly due to harmonic
                                               !! self-attraction and loading specific to tides [Z ~> m].
  type(RealArray_t),       intent(inout) :: e_sal_and_tide_a !< The summation of self-attraction and loading
                                               !! and tidal forcing [Z ~> m].
  type(RealArray_t),       intent(inout) :: e_sal_diag_a !< e_sal as the finite volume forms post it, before
                                               !! any later change to it [Z ~> m].
  type(RealArray_t),       intent(inout) :: MassWt_u_a !< The fractional mass weighting at a u-point [nondim].
  type(RealArray_t),       intent(inout) :: MassWt_v_a !< The fractional mass weighting at a v-point [nondim].
  type(RealArray_t),       intent(inout) :: p_stanley_a !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  type(RealArray_t),       intent(inout) :: rho_pgf_a                    !< Density [R ~> kg m-3] from EOS with
                                               !! and without SGS T variance in Stanley parameterization.
  type(RealArray_t),       intent(inout) :: rho_stanley_pgf_a            !< Density [R ~> kg m-3] from EOS with
                                               !! and without SGS T variance in Stanley parameterization.
  type(RealArray_t),       intent(inout) :: S_t_a        !< Top and bottom edge values for linear reconstructions
                                               !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),       intent(inout) :: S_b_a        !< Top and bottom edge values for linear reconstructions
                                               !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),       intent(inout) :: T_t_a        !< Top and bottom edge values for linear reconstructions
                                               !! of temperature within each layer [C ~> degC].
  type(RealArray_t),       intent(inout) :: T_b_a        !< Top and bottom edge values for linear reconstructions
                                               !! of temperature within each layer [C ~> degC].
  type(RealArray_t),       intent(inout) :: pbce_a !< The baroclinic pressure anomaly in each layer
                                               !! due to eta anomalies [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1].
  type(RealArray_t),       intent(inout) :: eta_a !< The bottom mass used to calculate PFu and PFv,
                                               !! [H ~> m or kg m-2], with any tidal contributions.

  if (Analytic_FV_PGF) then
    if (Boussinesq) then
      call PressureForce_FV_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, tv_a, &
                                  PFu_a, PFv_a, Domain, Z_ref, symmetric, turns, RL2_T2_to_Pa, R_to_kg_m3, Z_to_m, &
                                  Gcore, FV_vgrid, FV_opts, sal_opts, SAL_CSp, have_ALE, AD_a, p_atm_a, e_sal_a, &
                                  e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, &
                                  MassWt_v_a, p_stanley_a, rho_pgf_a, rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a, &
                                  pbce_a, eta_a)
    else
      call PressureForce_FV_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxUintf, bxVintf, &
                                     h_a, tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, L_T_to_m_s, &
                                     RL2_T2_to_Pa, Z_to_m, FV_vgrid, FV_opts, sal_opts, SAL_CSp, tide_opts, now, &
                                     have_ALE, AD_a, p_atm_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, &
                                     e_sal_diag_a, MassWt_u_a, MassWt_v_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, &
                                     eta_a)
    endif
  else
    if (Boussinesq) then
      call PressureForce_Mont_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h_a, tv_a, PFu_a, PFv_a, &
                                    Gcore, Mont_vgrid, Mont_opts, PFu_bc_a, PFv_bc_a, p_atm_a, e_sal_a, &
                                    e_tidal_eq_a, e_tidal_sal_a, pbce_a, eta_a)
    else
      call PressureForce_Mont_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, h_a, &
                                       tv_a, PFu_a, PFv_a, Gcore, Mont_vgrid, Domain, Z_to_m, Mont_opts, sal_opts, &
                                       SAL_CSp, PFu_bc_a, PFv_bc_a, p_atm_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, &
                                       pbce_a, eta_a)
    endif
  endif

end subroutine PressureForce_TR

!> Initialize the pressure force control structure
subroutine PressureForce_init(Time, G, GV, US, param_file, diag, CS, ADp, SAL_CSp, tides_CSp)
  type(time_type), target, intent(in)    :: Time !< Current model time
  type(ocean_grid_type),   intent(in)    :: G    !< Ocean grid structure
  type(verticalGrid_type), intent(in)    :: GV   !< Vertical grid structure
  type(unit_scale_type),   intent(in)    :: US   !< A dimensional unit scaling type
  type(param_file_type),   intent(in)    :: param_file !< Parameter file handles
  type(diag_ctrl), target, intent(inout) :: diag !< Diagnostics control structure
  type(PressureForce_CS),  intent(inout) :: CS   !< Pressure force control structure
  type(accel_diag_ptrs),   pointer       :: ADp !< Acceleration diagnostic pointers
  type(SAL_CS),           intent(in), optional :: SAL_CSp !< SAL control structure
  type(tidal_forcing_CS), intent(in), optional :: tides_CSp !< Tide control structure
#include "version_variable.h"
  character(len=40)  :: mdl = "MOM_PressureForce" ! This module's name.

  ! Read all relevant parameters and write them to the model log.
  call log_version(param_file, mdl, version, "")
  call get_param(param_file, mdl, "ANALYTIC_FV_PGF", CS%Analytic_FV_PGF, &
                 "If true the pressure gradient forces are calculated "//&
                 "with a finite volume form that analytically integrates "//&
                 "the equations of state in pressure to avoid any "//&
                 "possibility of numerical thermobaric instability, as "//&
                 "described in Adcroft et al., O. Mod. (2008).", default=.true.)

  if (CS%Analytic_FV_PGF) then
    !$omp target enter data map(alloc: CS%PressureForce_FV)
    call PressureForce_FV_init(Time, G, GV, US, param_file, diag, &
             CS%PressureForce_FV, ADp, SAL_CSp, tides_CSp)
  else
    call PressureForce_Mont_init(Time, G, GV, US, param_file, diag, &
             CS%PressureForce_Mont, SAL_CSp, tides_CSp)
  endif
  !$omp target update to(CS)
end subroutine PressureForce_init

!> \namespace mom_pressureforce
!!
!! This thin module provides a branch to two forms of the horizontal accelerations
!! due to pressure gradients. The two options currently available are a
!! Montgomery potential form (used in traditional isopycnal layer models), and the
!! analytic finite volume form.

end module MOM_PressureForce
