! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

#include <do_concurrent_compat.h>

!> Finite volume pressure gradient (integrated by quadrature or analytically)
module MOM_PressureForce_FV

use iso_c_binding, only : c_bool, c_int, c_double, c_null_char, c_ptr, c_loc, c_null_ptr
use array_mod, only : RealArray_t, RealArray_C
use box_mod, only : Box_t, Box_C
use MOM_debugging, only : hchksum, uvchksum
use MOM_diag_mediator, only : post_data, register_diag_field
use MOM_diag_mediator, only : safe_alloc_ptr, diag_ctrl, time_type
use MOM_error_handler, only : MOM_error, FATAL, WARNING, is_root_pe
use MOM_file_parser, only : get_param, log_param, log_version, param_file_type
use MOM_grid, only : ocean_grid_type
use MOM_grid_containers, only : grid_core_type
use MOM_hor_index, only : hor_index_type
use MOM_domains, only : MOM_domain_type
use MOM_PressureForce_Mont, only : set_pbce_Bouss, set_pbce_nonBouss
use MOM_PressureForce_Mont, only : PF_vgrid_consts_CS, PF_vgrid_consts_build, PF_vgrid_consts_CS_C
use MOM_PressureForce_Mont, only : record_PF_vgrid_consts_CS
use MOM_self_attr_load, only : calc_SAL, SAL_CS, SAL_scalar_CS, SAL_scalar_CS_C, record_SAL_scalar_CS
use MOM_tidal_forcing, only : calc_tidal_forcing, tidal_forcing_CS, tidal_opts_CS, tidal_forcing_time
use MOM_tidal_forcing, only : calc_tidal_forcing_legacy, tidal_opts_CS_C, record_tidal_opts_CS
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs, accel_diag_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use MOM_EOS, only : calculate_density, calculate_spec_vol, EOS_domain
use MOM_density_integrals, only : int_density_dz_TR, int_specific_vol_dp_TR
use MOM_density_integrals, only : int_density_dz_generic_plm, int_density_dz_generic_ppm
use MOM_density_integrals, only : PressureForce_tv_type
use MOM_density_integrals, only : int_spec_vol_dp_generic_plm
use MOM_density_integrals, only : int_density_dz_generic_pcm, int_spec_vol_dp_generic_pcm
use MOM_density_integrals, only : diagnose_mass_weight_Z, diagnose_mass_weight_p, PressureForce_tv_C
use MOM_density_integrals, only : record_PressureForce_tv
use MOM_ALE, only : TS_PLM_edge_values, TS_PPM_edge_values, TS_PLM_WLS_edge_values, ALE_CS
use turbotmp_helperF, only : io_recorder, getenv_mode, already_recorded, mark_recorded, TIMH_runAMREX, TIMH_capture
use turbotmp_helperF, only : TIMH_runFORTRAN
use posix, only : mkdir_posix
#ifdef _TIM
use MOM_density_integrals, only : PressureForce_tv_to_c
use MOM_PressureForce_Mont, only : PF_vgrid_consts_CS_to_c
use MOM_self_attr_load, only : SAL_scalar_CS_to_c
use MOM_tidal_forcing, only : tidal_opts_CS_to_c
#endif

implicit none ; private

#include <MOM_memory.h>

public PressureForce_FV_init
public PressureForce_FV_Bouss, PressureForce_FV_nonBouss
public PressureForce_FV_pre, PressureForce_FV_post
public PF_FV_opts_CS_C, PF_FV_opts_CS_to_c, record_PF_FV_opts_CS
public PF_FV_AD_type
public PF_FV_AD_C, record_PF_FV_AD
#ifdef _TIM
public PF_FV_AD_to_c
#endif

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

#ifdef __NVCOMPILER_OPENMP_GPU
integer, parameter :: default_nkblock = 0  !< Default k block size for PLM density integrals [nondim]
integer, parameter :: default_njblock_plm = 0 !< Default j block size for PLM density integrals [nondim]
#else
integer, parameter :: default_nkblock = 1  !< Default k block size for PLM density integrals [nondim]
integer, parameter :: default_njblock_plm = 1 !< Default j block size for PLM density integrals [nondim]
#endif
integer, parameter :: default_niblock_plm = 0 !< Default i block size for PLM density integrals [nondim]

!> Options used by PressureForce_FV_Bouss and PressureForce_FV_nonBouss.
type, public :: PF_FV_opts_CS
  logical :: calculate_SAL = .false. !< If true, calculate self-attraction and loading.
  logical :: sal_use_bpa = .false. !< If true, use bottom pressure anomaly instead of SSH
                                   !! to calculate SAL.
  logical :: tides = .false.       !< If true, apply tidal momentum forcing.
  real    :: rho_ref        !< The reference density that is subtracted off when calculating pressure
                            !! gradient forces [R ~> kg m-3].
  logical :: rho_ref_bug    !< If true, recover a bug that mixes GV%Rho0 and CS%rho_ref in Boussinesq mode.
  real    :: GFS_scale      !< A scaling of the surface pressure gradients to
                            !! allow the use of a reduced gravity model [nondim].
  integer :: MassWghtInterp !< A flag indicating whether and how to use mass weighting in T/S interpolation
  logical :: correction_intxpa !< If true, apply a correction to the value of intxpa at a selected
                            !! interface under ice, using matching at the end values along with a
                            !! 5-point quadrature integral of the hydrostatic pressure or height
                            !! changes along that interface.  The selected interface is either at the
                            !! ocean's surface or in the interior, depending on reset_intxpa_integral.
  logical :: reset_intxpa_integral !< If true and the surface displacement between adjacent cells
                            !! exceeds the vertical grid spacing, reset intxpa at the interface below
                            !! a trusted interior cell.  (This often applies in ice shelf cavities.)
  logical :: MassWghtInterpVanOnly !< If true, don't do mass weighting of T/S interpolation unless vanished
  logical :: reset_intxpa_flattest !< If true, use flattest interface rather than top for reset integral
                                   !! in cases where no best nonvanished interface
  real    :: h_nonvanished  !< A minimal layer thickness that indicates that a layer is thick enough
                            !! to usefully reestimate the pressure integral across the interface
                            !! below it [H ~> m or kg m-2]
  logical :: use_inaccurate_pgf_rho_anom !< If true, uses the older and less accurate
                            !! method to calculate density anomalies, as used prior to
                            !! March 2018.
  logical :: reconstruct    !< If true, polynomial profiles of T & S will be
                            !! reconstructed and used in the integrals for the
                            !! finite volume pressure gradient calculation.
                            !! The default depends on whether regridding is being used.
  integer :: Recon_Scheme   !< Order of the polynomial of the reconstruction of T & S
                            !! for the finite volume pressure gradient calculation.
                            !! By the default (1) is for a piecewise linear method
  logical :: debug          !< If true, write verbose checksums for debugging purposes.
  logical :: use_SSH_in_Z0p !< If true, adjust the height at which the pressure used in the
                            !! equation of state is 0 to account for the displacement of the sea
                            !! surface including adjustments for atmospheric or sea-ice pressure.
  logical :: use_stanley_pgf  !< If true, turn on Stanley parameterization in the PGF
  logical :: bq_sal_tides = .false. !< If true, use an alternative method for SAL and tides
                                    !! in Boussinesq mode
  integer :: tides_answer_date = 99991231 !< Recover old answers with tides
  integer :: nkblock      !< Vertical block size for PLM density integrals [nondim]
  integer :: niblock_plm  !< i-tile size for PLM density integrals, 0 = full domain [nondim]
  integer :: njblock_plm  !< j-tile size for PLM density integrals, 0 = full domain [nondim]
  logical :: do_MassWt_diag = .false. !< If true, the MassWt_u or MassWt_v diagnostic is requested.
  logical :: do_e_tide_diag = .false. !< If true, the e_tidal diagnostic is requested.
  logical :: do_e_sal_diag = .false. !< If true, the e_sal diagnostic is requested.
  logical :: do_p_stanley_diag = .false. !< If true, the p_stanley diagnostic is requested.
  logical :: do_rho_pgf_diag = .false. !< If true, the rho_pgf diagnostic is requested.
  logical :: do_rho_stanley_pgf_diag = .false. !< If true, the rho_stanley_pgf diagnostic is requested.
end type PF_FV_opts_CS

!> bind(C) mirror of PF_FV_opts_CS, field-for-field, same order.
type, bind(C) :: PF_FV_opts_CS_C
  logical(c_bool) :: calculate_SAL               !< If true, calculate self-attraction and loading.
  logical(c_bool) :: sal_use_bpa                 !< If true, use bottom pressure anomaly instead of SSH
                                                 !! to calculate SAL.
  logical(c_bool) :: tides                       !< If true, apply tidal momentum forcing.
  real(c_double)  :: rho_ref                     !< The reference density that is subtracted off when calculating
                                                 !! pressure gradient forces [R ~> kg m-3].
  logical(c_bool) :: rho_ref_bug                 !< If true, recover a bug that mixes GV%Rho0 and CS%rho_ref in
                                                 !! Boussinesq mode.
  real(c_double)  :: GFS_scale                   !< A scaling of the surface pressure gradients to
                                                 !! allow the use of a reduced gravity model [nondim].
  integer(c_int)  :: MassWghtInterp              !< A flag indicating whether and how to use mass weighting in T/S
                                                 !! interpolation
  logical(c_bool) :: correction_intxpa           !< If true, apply a correction to the value of intxpa at a selected
                                                 !! interface under ice, using matching at the end values along with a
                                                 !! 5-point quadrature integral of the hydrostatic pressure or height
                                                 !! changes along that interface.  The selected interface is either at
                                                 !! the ocean's surface or in the interior, depending on
                                                 !! reset_intxpa_integral.
  logical(c_bool) :: reset_intxpa_integral       !< If true and the surface displacement between adjacent cells exceeds
                                                 !! the vertical grid spacing, reset intxpa at the interface below a
                                                 !! trusted interior cell.  (This often applies in ice shelf cavities.)
  logical(c_bool) :: MassWghtInterpVanOnly       !< If true, don't do mass weighting of T/S interpolation unless
                                                 !! vanished
  logical(c_bool) :: reset_intxpa_flattest       !< If true, use flattest interface rather than top for reset integral
                                                 !! in cases where no best nonvanished interface
  real(c_double)  :: h_nonvanished               !< A minimal layer thickness that indicates that a layer is thick
                                                 !! enough to usefully reestimate the pressure integral across the
                                                 !! interface below it [H ~> m or kg m-2]
  logical(c_bool) :: use_inaccurate_pgf_rho_anom !< If true, uses the older and less accurate
                                                 !! method to calculate density anomalies, as used prior to
                                                 !! March 2018.
  logical(c_bool) :: reconstruct                 !< If true, polynomial profiles of T & S will be
                                                 !! reconstructed and used in the integrals for the
                                                 !! finite volume pressure gradient calculation.
                                                 !! The default depends on whether regridding is being used.
  integer(c_int)  :: Recon_Scheme                !< Order of the polynomial of the reconstruction of T & S
                                                 !! for the finite volume pressure gradient calculation.
                                                 !! By the default (1) is for a piecewise linear method
  logical(c_bool) :: debug                       !< If true, write verbose checksums for debugging purposes.
  logical(c_bool) :: use_SSH_in_Z0p              !< If true, adjust the height at which the pressure used in the
                                                 !! equation of state is 0 to account for the displacement of the sea
                                                 !! surface including adjustments for atmospheric or sea-ice pressure.
  logical(c_bool) :: use_stanley_pgf             !< If true, turn on Stanley parameterization in the PGF
  logical(c_bool) :: bq_sal_tides                !< If true, use an alternative method for SAL and tides
                                                 !! in Boussinesq mode
  integer(c_int)  :: tides_answer_date           !< Recover old answers with tides
  integer(c_int)  :: nkblock                     !< Vertical block size for PLM density integrals [nondim]
  integer(c_int)  :: niblock_plm                 !< i-tile size for PLM density integrals, 0 = full domain [nondim]
  integer(c_int)  :: njblock_plm                 !< j-tile size for PLM density integrals, 0 = full domain [nondim]
  logical(c_bool) :: do_MassWt_diag              !< If true, the MassWt_u or MassWt_v diagnostic is requested.
  logical(c_bool) :: do_e_tide_diag              !< If true, the e_tidal diagnostic is requested.
  logical(c_bool) :: do_e_sal_diag               !< If true, the e_sal diagnostic is requested.
  logical(c_bool) :: do_p_stanley_diag           !< If true, the p_stanley diagnostic is requested.
  logical(c_bool) :: do_rho_pgf_diag             !< If true, the rho_pgf diagnostic is requested.
  logical(c_bool) :: do_rho_stanley_pgf_diag     !< If true, the rho_stanley_pgf diagnostic is requested.
end type PF_FV_opts_CS_C

!> Copies of the acceleration diagnostics that the finite volume pressure force calculations
!! fill, each allocated only if its accel_diag_ptrs counterpart is associated.
type, public :: PF_FV_AD_type
  type(RealArray_t) :: sal_u_a   !< Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2]
  type(RealArray_t) :: sal_v_a   !< Meridional acceleration due to self-attraction and loading [L T-2 ~> m s-2]
  type(RealArray_t) :: tides_u_a !< Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
  type(RealArray_t) :: tides_v_a !< Meridional acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
contains
  procedure :: build_from => PF_FV_AD_build_from !< Copy in the associated diagnostics
  procedure :: copy_back => PF_FV_AD_copy_back   !< Copy out and free the diagnostics
end type PF_FV_AD_type

!> bind(C) mirror of PF_FV_AD_type, field-for-field, same order.
type, bind(C) :: PF_FV_AD_C
  type(RealArray_C) :: sal_u   !< Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2]
  type(RealArray_C) :: sal_v   !< Meridional acceleration due to self-attraction and loading [L T-2 ~> m s-2]
  type(RealArray_C) :: tides_u !< Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
  type(RealArray_C) :: tides_v !< Meridional acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
end type PF_FV_AD_C

!> Finite volume pressure gradient control structure
type, public :: PressureForce_FV_CS ; private
  logical :: initialized = .false. !< True if this control structure has been initialized.
  type(PF_FV_opts_CS), public :: PF_FV_opts_CS !< Options used by PressureForce_FV_Bouss and
                            !! PressureForce_FV_nonBouss
  type(PF_vgrid_consts_CS), public :: PF_vgrid_consts_CS !< The vertical grid constants read by the
                            !! finite volume forms and Set_pbce_Bouss/_nonBouss
  type(time_type), pointer, public :: Time !< A pointer to the ocean model's clock.
  type(diag_ctrl), pointer :: diag !< A structure that is used to regulate the
                            !! timing of diagnostic output.
  logical :: boundary_extrap !< Indicate whether high-order boundary
                            !! extrapolation should be used within boundary cells
  integer :: id_e_tide = -1 !< Diagnostic identifier
  integer :: id_e_tidal_eq = -1 !< Diagnostic identifier
  integer :: id_e_tidal_sal = -1 !< Diagnostic identifier
  integer :: id_e_sal = -1 !< Diagnostic identifier
  integer :: id_rho_pgf = -1 !< Diagnostic identifier
  integer :: id_rho_stanley_pgf = -1 !< Diagnostic identifier
  integer :: id_p_stanley = -1 !< Diagnostic identifier
  integer :: id_MassWt_u = -1 !< Diagnostic identifier
  integer :: id_MassWt_v = -1 !< Diagnostic identifier
  integer :: id_sal_u = -1 !< Diagnostic identifier
  integer :: id_sal_v = -1 !< Diagnostic identifier
  integer :: id_tides_u = -1 !< Diagnostic identifier
  integer :: id_tides_v = -1 !< Diagnostic identifier
  type(SAL_CS), pointer, public :: SAL_CSp => NULL() !< SAL control structure
  type(tidal_forcing_CS), pointer, public :: tides_CSp => NULL() !< Tides control structure
end type PressureForce_FV_CS

  !----------------------------------------
  ! C interface (bridge to C++)
  !----------------------------------------
  interface
    !> Bridge for the PressureForce_FV_Bouss subroutine
    subroutine turbotmp_pressureforce_fv_bouss_bridge(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, &
                                                      bxVintf, h, tv, PFu, PFv, Domain, Z_ref, symmetric, turns, &
                                                      RL2_T2_to_Pa, R_to_kg_m3, Z_to_m, Gcore, vgrid, CS, sal_opts, &
                                                      SAL_CSp, have_ALE, AD, p_atm, e_sal, e_tidal_eq, e_tidal_sal, &
                                                      e_sal_and_tide, e_sal_diag, MassWt_u, MassWt_v, p_stanley, &
                                                      rho_pgf, rho_stanley_pgf, T_t, T_b, S_t, S_b, pbce, eta) bind(C)
      use iso_c_binding, only : c_bool, c_double, c_int, c_ptr
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_grid_containers, only : grid_core_C
      use MOM_PressureForce_Mont, only : PF_vgrid_consts_CS_C
      use MOM_density_integrals, only : PressureForce_tv_C
      use MOM_self_attr_load, only : SAL_scalar_CS_C
      import :: PF_FV_AD_C
      import :: PF_FV_opts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0            !< The h-point box of the whole column,
                                                                !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0            !< The B-grid-index box of the whole column,
                                                                !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxU0            !< The u-point box of the whole column,
                                                                !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxV0            !< The v-point box of the whole column,
                                                                !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface         !< h-points on both sides of the u and v faces,
                                                                !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(Box_C), intent(in)                :: bxHbuf          !< h-points beside the faces in the mixed and buffer
                                                                !! layers,
                                                                !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
      type(Box_C), intent(in)                :: bxHisop         !< h-points beside the faces in the interior
                                                                !! layers,
                                                                !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
      type(Box_C), intent(in)                :: bxUintf         !< u-points at every interface,
                                                                !! [Isq:Ieq, js:je, ks:ke+1]
      type(Box_C), intent(in)                :: bxVintf         !< v-points at every interface,
                                                                !! [is:ie, Jsq:Jeq, ks:ke+1]
      type(RealArray_C), intent(in)          :: h               !< Layer thickness [H ~> m]
      type(PressureForce_tv_C), intent(in)   :: tv              !< Thermodynamic variables
      type(RealArray_C), intent(inout)       :: PFu             !< Zonal acceleration [L T-2 ~> m s-2]
      type(RealArray_C), intent(inout)       :: PFv             !< Meridional acceleration [L T-2 ~> m s-2]
      type(c_ptr), intent(in), value         :: Domain          !< The ocean model domain,
                                                                !! passed whole to calc_SAL
      real(c_double), intent(in), value      :: Z_ref           !< A reference value for all geometric height fields,
                                                                !! such as bathyT [Z ~> m].
      logical(c_bool), intent(in), value     :: symmetric       !< True if symmetric memory is used with this domain.
      integer(c_int), intent(in), value      :: turns           !< Number of quarter-turn rotations from input to model
      real(c_double), intent(in), value      :: RL2_T2_to_Pa    !< Convert pressures from R L2 T-2 to Pa
                                                                !! [Pa T2 R-1 L-2 ~> 1]
      real(c_double), intent(in), value      :: R_to_kg_m3      !< A constant that translates the units of density to
                                                                !! kilograms per meter cubed [kg m-3 R-1 ~> 1]
      real(c_double), intent(in), value      :: Z_to_m          !< A constant that translates distances in the units of
                                                                !! depth to meters              [m Z-1 ~> 1]
      type(grid_core_C), intent(in)          :: Gcore           !< Persistent copies of the core ocean grid fields
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid           !< The vertical grid constants
      type(PF_FV_opts_CS_C), intent(in)      :: CS              !< Finite volume PGF options
      type(SAL_scalar_CS_C), intent(in)      :: sal_opts        !< SAL options and reference bottom pressure
      type(c_ptr), intent(in), value         :: SAL_CSp         !< SAL control structure
      logical(c_bool), intent(in), value     :: have_ALE        !< True if an ALE control structure is in use
      type(PF_FV_AD_C), intent(inout)        :: AD              !< Copies of the acceleration diagnostics
      type(RealArray_C), intent(in)          :: p_atm           !< The pressure at the ice-ocean
                                                                !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(inout)       :: e_sal           !< The bottom geopotential anomaly due to
                                                                !! self-attraction and loading [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tidal_eq      !< The bottom geopotential anomaly due to tidal forces
                                                                !! from astronomical sources
                                                                !! [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tidal_sal     !< The bottom geopotential anomaly due to harmonic
                                                                !! self-attraction and loading
                                                                !! specific to tides [Z ~> m].
      type(RealArray_C), intent(inout)       :: e_sal_and_tide  !< The summation of self-attraction and loading and
                                                                !! tidal forcing [Z ~> m].
      type(RealArray_C), intent(inout)       :: e_sal_diag      !< The bottom geopotential anomaly due to
                                                                !! self-attraction and loading [Z ~> m],
                                            !! copied where it is posted as a diagnostic, before any later change to it.
      type(RealArray_C), intent(inout)       :: MassWt_u        !< The fractional mass weighting at a u-point [nondim].
      type(RealArray_C), intent(inout)       :: MassWt_v        !< The fractional mass weighting at a v-point [nondim].
      type(RealArray_C), intent(inout)       :: p_stanley       !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
      type(RealArray_C), intent(inout)       :: rho_pgf         !< Density
                                                               !! [R ~> kg m-3] from EOS with and without SGS T variance
                                                                !! in Stanley parameterization.
      type(RealArray_C), intent(inout)       :: rho_stanley_pgf !< Density
                                                               !! [R ~> kg m-3] from EOS with and without SGS T variance
                                                                !! in Stanley parameterization.
      type(RealArray_C), intent(inout)       :: T_t             !< Top and bottom edge values for linear reconstructions
                                                                !! of temperature within each layer [C ~> degC].
      type(RealArray_C), intent(inout)       :: T_b             !< Top and bottom edge values for linear reconstructions
                                                                !! of temperature within each layer [C ~> degC].
      type(RealArray_C), intent(inout)       :: S_t             !< Top and bottom edge values for linear reconstructions
                                                                !! of salinity within each layer [S ~> ppt].
      type(RealArray_C), intent(inout)       :: S_b             !< Top and bottom edge values for linear reconstructions
                                                                !! of salinity within each layer [S ~> ppt].
      type(RealArray_C), intent(inout)       :: pbce            !< The baroclinic pressure
                                                                !! anomaly in each layer due to eta anomalies
                                                                !! [L2 T-2 H-1 ~> m s-2].
      type(RealArray_C), intent(inout)       :: eta             !< The sea-surface height used to
                                                                !! calculate PFu and PFv [H ~> m], with any
                                                                !! tidal contributions.
    end subroutine turbotmp_pressureforce_fv_bouss_bridge

    !> Bridge for the PressureForce_FV_nonBouss subroutine
    subroutine turbotmp_pressureforce_fv_nonbouss_bridge(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, &
                                                         bxUintf, bxVintf, h, tv, PFu, PFv, Gcore, Domain, Z_ref, &
                                                         symmetric, turns, L_T_to_m_s, RL2_T2_to_Pa, Z_to_m, vgrid, &
                                                         CS, sal_opts, SAL_CSp, tide_opts, now, have_ALE, AD, p_atm, &
                                                         e_tidal_eq, e_tidal_sal, e_sal_and_tide, e_sal_diag, &
                                                         MassWt_u, MassWt_v, T_t, T_b, S_t, S_b, pbce, eta) bind(C)
      use iso_c_binding, only : c_bool, c_double, c_int, c_ptr
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_grid_containers, only : grid_core_C
      use MOM_PressureForce_Mont, only : PF_vgrid_consts_CS_C
      use MOM_density_integrals, only : PressureForce_tv_C
      use MOM_self_attr_load, only : SAL_scalar_CS_C
      use MOM_tidal_forcing, only : tidal_opts_CS_C
      import :: PF_FV_AD_C
      import :: PF_FV_opts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0           !< The h-point box of the whole column,
                                                               !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0           !< The B-grid-index box of the whole column,
                                                               !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxU0           !< The u-point box of the whole column,
                                                               !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxV0           !< The v-point box of the whole column,
                                                               !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface        !< h-points on both sides of the u and v faces,
                                                               !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(Box_C), intent(in)                :: bxHintI        !< Interior interfaces, [is:ie, js:je, ks+1:ke]
      type(Box_C), intent(in)                :: bxHbuf         !< h-points beside the faces in the mixed and buffer
                                                               !! layers,
                                                               !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
      type(Box_C), intent(in)                :: bxHisop        !< h-points beside the faces in the interior
                                                               !! layers,
                                                               !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
      type(Box_C), intent(in)                :: bxUintf        !< u-points at every interface,
                                                               !! [Isq:Ieq, js:je, ks:ke+1]
      type(Box_C), intent(in)                :: bxVintf        !< v-points at every interface,
                                                               !! [is:ie, Jsq:Jeq, ks:ke+1]
      type(RealArray_C), intent(in)          :: h              !< Layer thickness [H ~> kg m-2]
      type(PressureForce_tv_C), intent(in)   :: tv             !< Thermodynamic variables
      type(RealArray_C), intent(inout)       :: PFu            !< Zonal acceleration [L T-2 ~> m s-2]
      type(RealArray_C), intent(inout)       :: PFv            !< Meridional acceleration [L T-2 ~> m s-2]
      type(grid_core_C), intent(in)          :: Gcore          !< Persistent copies of the core ocean grid fields
      type(c_ptr), intent(in), value         :: Domain         !< The ocean model domain,
                                                               !! passed whole to calc_SAL
      real(c_double), intent(in), value      :: Z_ref          !< A reference value for all geometric height fields,
                                                               !! such as bathyT [Z ~> m].
      logical(c_bool), intent(in), value     :: symmetric      !< True if symmetric memory is used with this domain.
      integer(c_int), intent(in), value      :: turns          !< Number of quarter-turn rotations from input to model
      real(c_double), intent(in), value      :: L_T_to_m_s     !< Convert lateral velocities from L T-1 to m s-1
                                                               !! [T m L-1 s-1 ~> 1]
      real(c_double), intent(in), value      :: RL2_T2_to_Pa   !< Convert pressures from R L2 T-2 to Pa
                                                               !! [Pa T2 R-1 L-2 ~> 1]
      real(c_double), intent(in), value      :: Z_to_m         !< A constant that translates distances in the units of
                                                               !! depth to meters              [m Z-1 ~> 1]
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid          !< The vertical grid constants
      type(PF_FV_opts_CS_C), intent(in)      :: CS             !< Finite volume PGF options
      type(SAL_scalar_CS_C), intent(in)      :: sal_opts       !< SAL options and reference bottom pressure
      type(c_ptr), intent(in), value         :: SAL_CSp        !< SAL control structure
      type(tidal_opts_CS_C), intent(in)      :: tide_opts      !< Tidal options and fields
      real(c_double), intent(in), value      :: now            !< The relative time compared with the tidal
                                                               !! reference [T ~> s]
      logical(c_bool), intent(in), value     :: have_ALE       !< True if an ALE control structure is in use
      type(PF_FV_AD_C), intent(inout)        :: AD             !< Copies of the acceleration diagnostics
      type(RealArray_C), intent(in)          :: p_atm          !< The pressure at the ice-ocean
                                                               !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(inout)       :: e_tidal_eq     !< The bottom geopotential anomaly due to tidal forces
                                                               !! from astronomical sources [Z ~> m].
      type(RealArray_C), intent(inout)       :: e_tidal_sal    !< The bottom geopotential anomaly due to harmonic
                                                               !! self-attraction and loading
                                                               !! specific to tides [Z ~> m].
      type(RealArray_C), intent(inout)       :: e_sal_and_tide !< The summation of self-attraction and loading and
                                                               !! tidal forcing, used for recovering
                                                               !! old answers only [Z ~> m].
      type(RealArray_C), intent(inout)       :: e_sal_diag     !< The bottom geopotential anomaly due to
                                                               !! self-attraction and loading [Z ~> m],
                                            !! copied where it is posted as a diagnostic, before any later change to it.
      type(RealArray_C), intent(inout)       :: MassWt_u       !< The fractional mass weighting at a u-point [nondim].
      type(RealArray_C), intent(inout)       :: MassWt_v       !< The fractional mass weighting at a v-point [nondim].
      type(RealArray_C), intent(inout)       :: T_t            !< Top and bottom edge values for linear reconstructions
                                                               !! of temperature within each layer [C ~> degC].
      type(RealArray_C), intent(inout)       :: T_b            !< Top and bottom edge values for linear reconstructions
                                                               !! of temperature within each layer [C ~> degC].
      type(RealArray_C), intent(inout)       :: S_t            !< Top and bottom edge values for linear reconstructions
                                                               !! of salinity within each layer [S ~> ppt].
      type(RealArray_C), intent(inout)       :: S_b            !< Top and bottom edge values for linear reconstructions
                                                               !! of salinity within each layer [S ~> ppt].
      type(RealArray_C), intent(inout)       :: pbce           !< The baroclinic pressure
                                                               !! anomaly in each layer due to eta anomalies
                                                               !! [L2 T-2 H-1 ~> m4 s-2 kg-1].
      type(RealArray_C), intent(inout)       :: eta            !< The total column mass used to
                                                               !! calculate PFu and PFv [H ~> kg m-2].
    end subroutine turbotmp_pressureforce_fv_nonbouss_bridge
  end interface

contains

!> Converts a PF_FV_opts_CS to its bind(C) mirror.
function PF_FV_opts_CS_to_c(opts) result(cdesc)
  type(PF_FV_opts_CS), intent(in) :: opts !< Options to convert
  type(PF_FV_opts_CS_C) :: cdesc !< bind(C) mirror of opts
  cdesc%calculate_SAL = opts%calculate_SAL
  cdesc%sal_use_bpa = opts%sal_use_bpa
  cdesc%tides = opts%tides
  cdesc%rho_ref = opts%rho_ref
  cdesc%rho_ref_bug = opts%rho_ref_bug
  cdesc%GFS_scale = opts%GFS_scale
  cdesc%MassWghtInterp = opts%MassWghtInterp
  cdesc%correction_intxpa = opts%correction_intxpa
  cdesc%reset_intxpa_integral = opts%reset_intxpa_integral
  cdesc%MassWghtInterpVanOnly = opts%MassWghtInterpVanOnly
  cdesc%reset_intxpa_flattest = opts%reset_intxpa_flattest
  cdesc%h_nonvanished = opts%h_nonvanished
  cdesc%use_inaccurate_pgf_rho_anom = opts%use_inaccurate_pgf_rho_anom
  cdesc%reconstruct = opts%reconstruct
  cdesc%Recon_Scheme = opts%Recon_Scheme
  cdesc%debug = opts%debug
  cdesc%use_SSH_in_Z0p = opts%use_SSH_in_Z0p
  cdesc%use_stanley_pgf = opts%use_stanley_pgf
  cdesc%bq_sal_tides = opts%bq_sal_tides
  cdesc%tides_answer_date = opts%tides_answer_date
  cdesc%nkblock = opts%nkblock
  cdesc%niblock_plm = opts%niblock_plm
  cdesc%njblock_plm = opts%njblock_plm
  cdesc%do_MassWt_diag = opts%do_MassWt_diag
  cdesc%do_e_tide_diag = opts%do_e_tide_diag
  cdesc%do_e_sal_diag = opts%do_e_sal_diag
  cdesc%do_p_stanley_diag = opts%do_p_stanley_diag
  cdesc%do_rho_pgf_diag = opts%do_rho_pgf_diag
  cdesc%do_rho_stanley_pgf_diag = opts%do_rho_stanley_pgf_diag
end function PF_FV_opts_CS_to_c

!> Records the members of a PF_FV_opts_CS in a capture file, with names starting with prefix.
subroutine record_PF_FV_opts_CS(rec, prefix, opts)
  type(io_recorder),  intent(inout) :: rec    !< The capture file being written
  character(len=*),   intent(in)    :: prefix !< The start of each record name
  type(PF_FV_opts_CS), intent(in)    :: opts   !< The options to record

  call rec%add(prefix//"_calculate_SAL", opts%calculate_SAL)
  call rec%add(prefix//"_sal_use_bpa", opts%sal_use_bpa)
  call rec%add(prefix//"_tides", opts%tides)
  call rec%add(prefix//"_rho_ref", opts%rho_ref)
  call rec%add(prefix//"_rho_ref_bug", opts%rho_ref_bug)
  call rec%add(prefix//"_GFS_scale", opts%GFS_scale)
  call rec%add(prefix//"_MassWghtInterp", opts%MassWghtInterp)
  call rec%add(prefix//"_correction_intxpa", opts%correction_intxpa)
  call rec%add(prefix//"_reset_intxpa_integral", opts%reset_intxpa_integral)
  call rec%add(prefix//"_MassWghtInterpVanOnly", opts%MassWghtInterpVanOnly)
  call rec%add(prefix//"_reset_intxpa_flattest", opts%reset_intxpa_flattest)
  call rec%add(prefix//"_h_nonvanished", opts%h_nonvanished)
  call rec%add(prefix//"_use_inaccurate_pgf_rho_anom", opts%use_inaccurate_pgf_rho_anom)
  call rec%add(prefix//"_reconstruct", opts%reconstruct)
  call rec%add(prefix//"_Recon_Scheme", opts%Recon_Scheme)
  call rec%add(prefix//"_debug", opts%debug)
  call rec%add(prefix//"_use_SSH_in_Z0p", opts%use_SSH_in_Z0p)
  call rec%add(prefix//"_use_stanley_pgf", opts%use_stanley_pgf)
  call rec%add(prefix//"_bq_sal_tides", opts%bq_sal_tides)
  call rec%add(prefix//"_tides_answer_date", opts%tides_answer_date)
  call rec%add(prefix//"_nkblock", opts%nkblock)
  call rec%add(prefix//"_niblock_plm", opts%niblock_plm)
  call rec%add(prefix//"_njblock_plm", opts%njblock_plm)
  call rec%add(prefix//"_do_MassWt_diag", opts%do_MassWt_diag)
  call rec%add(prefix//"_do_e_tide_diag", opts%do_e_tide_diag)
  call rec%add(prefix//"_do_e_sal_diag", opts%do_e_sal_diag)
  call rec%add(prefix//"_do_p_stanley_diag", opts%do_p_stanley_diag)
  call rec%add(prefix//"_do_rho_pgf_diag", opts%do_rho_pgf_diag)
  call rec%add(prefix//"_do_rho_stanley_pgf_diag", opts%do_rho_stanley_pgf_diag)
end subroutine record_PF_FV_opts_CS

!> Copies each associated acceleration diagnostic in AD into this container set.
subroutine PF_FV_AD_build_from(this, AD)
  class(PF_FV_AD_type),   intent(inout) :: this !< Copies of the acceleration diagnostics
  type(accel_diag_ptrs),  intent(in)    :: AD   !< Storage for acceleration diagnostics

  if (associated(AD%sal_u)) &
    call this%sal_u_a%alloc(lb=LBOUND(AD%sal_u), ub=UBOUND(AD%sal_u), source=AD%sal_u)
  if (associated(AD%sal_v)) &
    call this%sal_v_a%alloc(lb=LBOUND(AD%sal_v), ub=UBOUND(AD%sal_v), source=AD%sal_v)
  if (associated(AD%tides_u)) &
    call this%tides_u_a%alloc(lb=LBOUND(AD%tides_u), ub=UBOUND(AD%tides_u), source=AD%tides_u)
  if (associated(AD%tides_v)) &
    call this%tides_v_a%alloc(lb=LBOUND(AD%tides_v), ub=UBOUND(AD%tides_v), source=AD%tides_v)
end subroutine PF_FV_AD_build_from

!> Copies each allocated acceleration diagnostic back into AD and frees it.
subroutine PF_FV_AD_copy_back(this, AD)
  class(PF_FV_AD_type),   intent(inout) :: this !< Copies of the acceleration diagnostics
  type(accel_diag_ptrs),  intent(inout) :: AD   !< Storage for acceleration diagnostics

  if (this%sal_u_a%associated()) then
    call this%sal_u_a%copy2F(AD%sal_u) ; call this%sal_u_a%free()
  endif
  if (this%sal_v_a%associated()) then
    call this%sal_v_a%copy2F(AD%sal_v) ; call this%sal_v_a%free()
  endif
  if (this%tides_u_a%associated()) then
    call this%tides_u_a%copy2F(AD%tides_u) ; call this%tides_u_a%free()
  endif
  if (this%tides_v_a%associated()) then
    call this%tides_v_a%copy2F(AD%tides_v) ; call this%tides_v_a%free()
  endif
end subroutine PF_FV_AD_copy_back

!> Converts a PF_FV_AD_type to its bind(C) mirror.
#ifdef _TIM
function PF_FV_AD_to_c(AD_a) result(cdesc)
  type(PF_FV_AD_type), intent(in) :: AD_a !< Copies of the acceleration diagnostics
  type(PF_FV_AD_C) :: cdesc               !< bind(C) mirror of AD_a
  cdesc%sal_u = AD_a%sal_u_a%to_c()
  cdesc%sal_v = AD_a%sal_v_a%to_c()
  cdesc%tides_u = AD_a%tides_u_a%to_c()
  cdesc%tides_v = AD_a%tides_v_a%to_c()
end function PF_FV_AD_to_c
#endif

!> Records which acceleration diagnostics in a PF_FV_AD_type are allocated (with an empty
!! suffix), or the values of the allocated ones (with a non-empty suffix), in a capture file.
subroutine record_PF_FV_AD(rec, prefix, AD_a, suffix)
  type(io_recorder),     intent(inout) :: rec    !< The capture file being written
  character(len=*),      intent(in)    :: prefix !< The start of each record name
  type(PF_FV_AD_type),   intent(in)    :: AD_a   !< Copies of the acceleration diagnostics
  character(len=*),      intent(in)    :: suffix !< The end of each value record name, or empty
                                                 !! to record which diagnostics are allocated

  if (len(suffix) == 0) then
    call rec%add(prefix//"_sal_u_allocated", AD_a%sal_u_a%associated())
  elseif (AD_a%sal_u_a%associated()) then
    call rec%add(prefix//"_sal_u"//suffix, AD_a%sal_u_a)
  endif
  if (len(suffix) == 0) then
    call rec%add(prefix//"_sal_v_allocated", AD_a%sal_v_a%associated())
  elseif (AD_a%sal_v_a%associated()) then
    call rec%add(prefix//"_sal_v"//suffix, AD_a%sal_v_a)
  endif
  if (len(suffix) == 0) then
    call rec%add(prefix//"_tides_u_allocated", AD_a%tides_u_a%associated())
  elseif (AD_a%tides_u_a%associated()) then
    call rec%add(prefix//"_tides_u"//suffix, AD_a%tides_u_a)
  endif
  if (len(suffix) == 0) then
    call rec%add(prefix//"_tides_v_allocated", AD_a%tides_v_a%associated())
  elseif (AD_a%tides_v_a%associated()) then
    call rec%add(prefix//"_tides_v"//suffix, AD_a%tides_v_a)
  endif
end subroutine record_PF_FV_AD

!> \brief Non-Boussinesq analytically-integrated finite volume form of pressure gradient
!!
!! Determines the acceleration due to hydrostatic pressure forces, using
!! the analytic finite volume form of the Pressure gradient, and does not
!! make the Boussinesq approximation.
!!
!! To work, the following fields must be set outside of the usual (is:ie,js:je)
!! range before this subroutine is called:
!!   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
subroutine PressureForce_FV_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxUintf, &
                                     bxVintf, h_a, tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, &
                                     L_T_to_m_s, RL2_T2_to_Pa, Z_to_m, vgrid, CS, sal_opts, SAL_CSp, tide_opts, now, &
                                     have_ALE, AD_a, p_atm_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, &
                                     e_sal_diag_a, MassWt_u_a, MassWt_v_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, eta_a)
  type(Box_t),                                intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                                  !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                                  !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                                  !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                                  !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                                intent(in)  :: bxHintI !< Interior interfaces, [is:ie, js:je, ks+1:ke]
  type(Box_t),                                intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                    !! layers,
                                                                    !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                                intent(in)  :: bxHisop !< h-points beside the faces in the interior
                                                                     !! layers,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(Box_t),                                intent(in)  :: bxUintf !< u-points at every interface,
                                                                     !! [Isq:Ieq, js:je, ks:ke+1]
  type(Box_t),                                intent(in)  :: bxVintf !< v-points at every interface,
                                                                     !! [is:ie, Jsq:Jeq, ks:ke+1]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_ref
    !< A reference value for all geometric height fields, such as bathyT [Z ~> m].
  logical,                                  intent(in)  :: symmetric
    !< True if symmetric memory is used with this domain.
  integer,                                  intent(in)  :: turns !< Number of quarter-turn rotations from input to model
  real,                                     intent(in)  :: L_T_to_m_s
    !< Convert lateral velocities from L T-1 to m s-1                         [T m L-1 s-1 ~> 1]
  real,                                     intent(in)  :: RL2_T2_to_Pa
    !< Convert pressures from R L2 T-2 to Pa                                [Pa T2 R-1 L-2 ~> 1]
  real,                                     intent(in)  :: Z_to_m
    !< A constant that translates distances in the units of depth to meters              [m Z-1 ~> 1]
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> kg m-2]
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration [L T-2 ~> m s-2]
  type(RealArray_t),                          intent(inout) :: PFv_a !< Meridional acceleration [L T-2 ~> m s-2]
  type(PF_FV_opts_CS),                        intent(in)  :: CS  !< Finite volume PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  type(tidal_opts_CS),                        intent(in)  :: tide_opts !< Tidal options and fields
  real,                                       intent(in)  :: now !< The relative time compared with the tidal
                                                                 !! reference [T ~> s]
  logical,                                    intent(in)  :: have_ALE !< True if an ALE control structure is in use
  type(PF_FV_AD_type),                        intent(inout) :: AD_a !< Copies of the acceleration diagnostics
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean
                                                           !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_tidal_eq_a   !< The bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_tidal_sal_a  !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_and_tide_a !< The summation of self-attraction and loading and tidal forcing, used for recovering
                   !! old answers only [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_diag_a   !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
                   !! copied where it is posted as a diagnostic, before any later change to it.
  type(RealArray_t),                          intent(inout) :: &
    MassWt_u_a     !< The fractional mass weighting at a u-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    MassWt_v_a     !< The fractional mass weighting at a v-point [nondim].
  type(RealArray_t),                         intent(inout) :: &
    S_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    S_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    T_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                         intent(inout) :: &
    T_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure
                                                           !! anomaly in each layer due to eta anomalies
                                                           !! [L2 T-2 H-1 ~> m4 s-2 kg-1].
  type(RealArray_t),                          intent(inout) :: eta_a      !< The total column mass used to
                                                           !! calculate PFu and PFv [H ~> kg m-2].
  ! Local variables
  real, dimension(:,:), contiguous, pointer :: bathyT ! Gcore%bathyT viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: meanSL ! Gcore%meanSL viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: IdxCu ! Gcore%IdxCu viewed as an array [L-1 ~> m-1]
  real, dimension(:,:), contiguous, pointer :: IdyCv ! Gcore%IdyCv viewed as an array [L-1 ~> m-1]
  real, dimension(:), contiguous, pointer :: Rlay ! vgrid%Rlay_a viewed as an array [R ~> kg m-3]
  real, dimension(:,:), contiguous, pointer :: mask2dCu ! Gcore%mask2dCu viewed as an array [nondim]
  real, dimension(:,:), contiguous, pointer :: mask2dCv ! Gcore%mask2dCv viewed as an array [nondim]
  type(hor_index_type) :: HI ! Index ranges rebuilt from the boxes and container bounds for the
                             ! checksums and EOS_domain
  type(RealArray_t) :: SSH_a, pbot_a, e_sal_a ! The containers holding SSH, pbot and e_sal
  real, dimension(:,:,:), contiguous, pointer :: &
    p ! Interface pressure [R L2 T-2 ~> Pa].
  real, dimension(:,:,:), pointer :: &
    T_tmp, &    ! Temporary array of temperatures where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [C ~> degC].
    S_tmp       ! Temporary array of salinities where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [S ~> ppt].
  real, dimension(:,:,:), contiguous, pointer :: &
    dza, &      ! The change in geopotential anomaly between the top and bottom
                ! of a layer [L2 T-2 ~> m2 s-2].
    intp_dza    ! The vertical integral in depth of the pressure anomaly less
                ! the pressure anomaly at the top of the layer [R L4 T-4 ~> Pa m2 s-2].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2))  :: &
    dp, &       ! The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
    dM          ! The barotropic adjustment to the Montgomery potential to
                ! account for a reduced gravity model [L2 T-2 ~> m2 s-2].
  real, dimension(:,:), contiguous, pointer :: &
    SSH, &      ! Sea surfae height anomaly for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is False [Z ~> m].
    pbot, &     ! Total bottom pressure for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is True [R L2 T-2 ~> Pa].
    e_sal       ! The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    za          ! The geopotential anomaly (i.e. g*e + alpha_0*pressure) at the
                ! interfaces [L2 T-2 ~> m2 s-2].

  real, dimension(h_a%lb(1):h_a%ub(1)) :: Rho_cv_BL !  The coordinate potential density in the deepest variable
                ! density near-surface layer [R ~> kg m-3].
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    intx_za     ! The zonal integral of the geopotential anomaly along the
                ! interfaces, divided by the grid spacing [L2 T-2 ~> m2 s-2].
  real, dimension(:,:,:), contiguous, pointer :: &
    intx_dza    ! The change in intx_za through a layer [L2 T-2 ~> m2 s-2].
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    inty_za     ! The meridional integral of the geopotential anomaly along the
                ! interfaces, divided by the grid spacing [L2 T-2 ~> m2 s-2].
  real, dimension(:,:,:), contiguous, pointer :: &
    inty_dza    ! The change in inty_za through a layer [L2 T-2 ~> m2 s-2].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    T_top, &    ! Temperature of top layer used with correction_intxpa [C ~> degC]
    S_top       ! Salinity of top layer used with correction_intxpa [S ~> ppt]
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    intx_za_cor ! Correction for curvature in intx_za [L2 T-2 ~> m2 s-2]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    inty_za_cor ! Correction for curvature in inty_za [L2 T-2 ~> m2 s-2]

  ! These variables are used with reset_intxpa_integral.  The values are taken from different
  ! interfaces as a function of position.
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    T_int_W, T_int_E, & ! Temperatures on the reference interface to the east and west of a u-point [C ~> degC]
    S_int_W, S_int_E, & ! Salinities on the reference interface to the east and west of a u-point [S ~> ppt]
    p_int_W, p_int_E, & ! Pressures on the reference interface to the east and west of a u-point [R L2 T-2 ~> Pa]
    intx_za_nonlin, &   ! Deviations in the previous version of intx_pa for the reference interface
                        ! from the value that would be obtained from assuming that pressure varies
                        ! linearly with depth along that interface [R L2 T-2 ~> Pa].
    dp_int_x, &         ! The change in x in pressure along the reference interface [R L2 T-2 ~> Pa]
    intx_za_cor_ri      ! The correction to intx_za based on the reference interface calculations [L2 T-2 ~> m2 s-2]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    T_int_S, T_int_N, & ! Temperatures on the reference interface to the north and south of a v-point [C ~> degC]
    S_int_S, S_int_N, & ! Salinities on the reference interface to the north and south of a v-point [S ~> ppt]
    p_int_S, p_int_N, & ! Pressures on the reference interface to the north and south of a v-point [R L2 T-2 ~> Pa]
    inty_za_nonlin, &   ! Deviations in the previous version of intx_pa for the reference interface
                        ! from the value that would be obtained from assuming that pressure varies
                        ! linearly with depth along that interface [L2 T-2 ~> m2 s-2].
    dp_int_y, &         ! The change in y in geopotenial height along the reference interface [R L2 T-2 ~> Pa]
    inty_za_cor_ri      ! The correction to inty_za based on the reference interface calculations [L2 T-2 ~> m2 s-2]
  logical, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    seek_x_cor          ! If true, try to find a u-point interface that would provide a better estimate
                        ! of the curvature terms in the intx_pa.
  logical, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    seek_y_cor          ! If true, try to find a v-point interface that would provide a better estimate
                        ! of the curvature terms in the inty_pa.
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    delta_p_x           ! If using flattest interface for reset integral, store x interface
                        ! differences [R L2 T-2 ~> Pa]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    delta_p_y           ! If using flattest interface for reset integral, store y interface
                        ! differences [R L2 T-2 ~> Pa]
  real :: p_ref(h_a%lb(1):h_a%ub(1))     !   The pressure used to calculate the coordinate
                             ! density, [R L2 T-2 ~> Pa] (usually 2e7 Pa = 2000 dbar).
  real :: dp_sfc             ! The change in surface pressure between adjacent cells [R L2 T-2 ~> Pa]

  real :: dp_neglect         ! A thickness that is so small it is usually lost
                             ! in roundoff and can be neglected [R L2 T-2 ~> Pa].
  real :: p_nonvanished      ! nonvanshed pressure [R L2 T-2 ~> Pa]
  real :: I_gEarth           ! The inverse of GV%g_Earth [T2 Z L-2 ~> s2 m-1]
  real :: alpha_anom         ! The in-situ specific volume, averaged over a
                             ! layer, less alpha_ref [R-1 ~> m3 kg-1].
  real, dimension(:,:), pointer :: p_atm ! p_atm_a viewed as an array [R L2 T-2 ~> Pa]
  type(RealArray_t) :: p_a ! The container holding p
  type(RealArray_t) :: dza_a, intp_dza_a, intx_dza_a, inty_dza_a ! The containers holding dza, intp_dza,
                                                     ! intx_dza and inty_dza
  type(RealArray_t) :: p_top_a, p_bot_a ! Copies of p(:,:,1) and p(:,:,nz+1) passed to the density
                                        ! integrals
  type(RealArray_t) :: alpha_star_a ! Never allocated: set_pbce_nonBouss gets no alpha_star from this form
  real, dimension(:,:), pointer :: eta ! eta_a viewed as an array [H ~> kg m-2]
  real, dimension(:,:,:), contiguous, pointer :: h ! h_a viewed as an array [H ~> kg m-2]
  real, dimension(:,:,:), contiguous, pointer :: PFu ! PFu_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: PFv ! PFv_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:), contiguous, pointer :: e_tidal_eq ! e_tidal_eq_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tidal_sal ! e_tidal_sal_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_sal_and_tide ! e_sal_and_tide_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_sal_diag ! e_sal_diag_a viewed as an array [Z ~> m]
  real, dimension(:,:,:), contiguous, pointer :: MassWt_u ! MassWt_u_a viewed as an array [nondim]
  real, dimension(:,:,:), contiguous, pointer :: MassWt_v ! MassWt_v_a viewed as an array [nondim]
  real, dimension(:,:,:), contiguous, pointer :: T_t ! T_t_a viewed as an array [C ~> degC]
  real, dimension(:,:,:), contiguous, pointer :: T_b ! T_b_a viewed as an array [C ~> degC]
  real, dimension(:,:,:), contiguous, pointer :: S_t ! S_t_a viewed as an array [S ~> ppt]
  real, dimension(:,:,:), contiguous, pointer :: S_b ! S_b_a viewed as an array [S ~> ppt]
  real, dimension(:,:,:), contiguous, pointer :: sal_u ! AD_a%sal_u_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: sal_v ! AD_a%sal_v_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: tides_u ! AD_a%tides_u_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: tides_v ! AD_a%tides_v_a viewed as an array [L T-2 ~> m s-2]
  logical :: use_p_atm       ! If true, use the atmospheric pressure.
  logical :: use_ALE         ! If true, use an ALE pressure reconstruction.
  logical :: use_EOS         ! If true, density is calculated from T & S using an equation of state.
  logical :: do_more_k       ! If true, there are still points where a flatter interface remains to be found.
  type(PressureForce_tv_type), target :: tv_tmp_a ! A structure of temporary T & S.
  type(PressureForce_tv_type), pointer :: tv_use ! tv_tmp_a, or tv_a when no layers are replaced.
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S, &        ! The salinity in tv_a [S ~> ppt].
    T_use, &    ! T_tmp, or T when no layers are replaced [C ~> degC].
    S_use       ! S_tmp, or S when no layers are replaced [S ~> ppt].

  real :: alpha_ref     ! A reference specific volume [R-1 ~> m3 kg-1] that is used
                        ! to reduce the impact of truncation errors.
  real :: rho_in_situ(h_a%lb(1):h_a%ub(1)) ! The in situ density [R ~> kg m-3].
  real :: Pa_to_H       ! A factor to convert from Pa to the thickness units (H)
                        ! [H T2 R-1 L-2 ~> m Pa-1 or kg m-2 Pa-1].
  real :: H_to_RL2_T2   ! A factor to convert from thickness units (H) to pressure
                        ! units [R L2 T-2 H-1 ~> Pa m-1 or Pa m2 kg-1].
  real :: T5(5)         ! Temperatures and salinities at five quadrature points [C ~> degC]
  real :: S5(5)         ! Salinities at five quadrature points [S ~> ppt]
  real :: p5(5)         ! Pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
  real :: SpV5(5)       ! Specific volume anomalies at five quadrature points [R-1 ~> m3 kg-1]
  real :: wt_R          ! A weighting factor [nondim]

  !  real :: oneatm       ! 1 standard atmosphere of pressure in [R L2 T-2 ~> Pa]
  real, parameter :: C1_6 = 1.0/6.0  ! [nondim]
  real, parameter :: C1_90 = 1.0/90.0  ! A rational constant [nondim]
  integer :: is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, nkmb
  integer, dimension(2) :: EOSdom ! The i-computational domain for the equation of state
  integer, dimension(2) :: EOSdom_u ! The i-computational domain for the equation of state at u-velocity points
  integer, dimension(2) :: EOSdom_v ! The i-computational domain for the equation of state at v-velocity points
  integer :: i, j, k, m

  is = bxH0%idxS(1) ; ie = bxH0%idxE(1) ; js = bxH0%idxS(2) ; je = bxH0%idxE(2) ; nz = bxH0%idxE(3)
  nkmb=vgrid%nk_rho_varies
  Isq = bxQ0%idxS(1) ; Ieq = bxQ0%idxE(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2)
  EOSdom(1) = Isq - (h_a%lb(1)-1) ;  EOSdom(2) = bxH0%idxE(1)+1 - (h_a%lb(1)-1)
  EOSdom_u(1) = Isq - (PFu_a%lb(1)-1) ; EOSdom_u(2) = Ieq - (PFu_a%lb(1)-1)
  EOSdom_v(1) = is - (h_a%lb(1)-1)   ; EOSdom_v(2) = ie - (h_a%lb(1)-1)

  call h_a%view(h)
  call Gcore%bathyT%view(bathyT)
  call Gcore%meanSL%view(meanSL)
  call Gcore%IdxCu%view(IdxCu)
  call Gcore%IdyCv%view(IdyCv)
  call vgrid%Rlay_a%view(Rlay)
  call Gcore%mask2dCu%view(mask2dCu)
  call Gcore%mask2dCv%view(mask2dCv)
  HI%isc = bxH0%idxS(1) ; HI%iec = bxH0%idxE(1) ; HI%jsc = bxH0%idxS(2) ; HI%jec = bxH0%idxE(2)
  HI%isd = h_a%lb(1) ; HI%ied = h_a%ub(1) ; HI%jsd = h_a%lb(2) ; HI%jed = h_a%ub(2)
  HI%IscB = bxQ0%idxS(1) ; HI%IecB = bxQ0%idxE(1) ; HI%JscB = bxQ0%idxS(2) ; HI%JecB = bxQ0%idxE(2)
  HI%IsdB = PFu_a%lb(1) ; HI%IedB = PFu_a%ub(1) ; HI%JsdB = PFv_a%lb(2) ; HI%JedB = PFv_a%ub(2)
  HI%isg = 0 ; HI%ieg = 0 ; HI%jsg = 0 ; HI%jeg = 0 ; HI%IsgB = 0 ; HI%IegB = 0 ; HI%JsgB = 0 ; HI%JegB = 0
  HI%idg_offset = 0 ; HI%jdg_offset = 0 ; HI%niglobal = 0 ; HI%njglobal = 0
  HI%symmetric = symmetric ; HI%turns = turns
  call PFu_a%view(PFu)
  call PFv_a%view(PFv)
  call e_tidal_eq_a%view(e_tidal_eq)
  call e_tidal_sal_a%view(e_tidal_sal)
  call e_sal_and_tide_a%view(e_sal_and_tide)
  call e_sal_diag_a%view(e_sal_diag)
  call MassWt_u_a%view(MassWt_u)
  call MassWt_v_a%view(MassWt_v)
  call T_t_a%view(T_t)
  call T_b_a%view(T_b)
  call S_t_a%view(S_t)
  call S_b_a%view(S_b)
  call dza_a%allocView(dza, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call intp_dza_a%allocView(intp_dza, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call intx_dza_a%allocView(intx_dza, lb=[PFu_a%lb(1),h_a%lb(2),1], ub=[PFu_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call inty_dza_a%allocView(inty_dza, lb=[h_a%lb(1),PFv_a%lb(2),1], ub=[h_a%ub(1),PFv_a%ub(2),bxH0%idxE(3)])
  call p_a%allocView(p, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)+1])
  call SSH_a%allocView(SSH, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  call pbot_a%allocView(pbot, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  call e_sal_a%allocView(e_sal, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  nullify(p_atm, eta)
  if (p_atm_a%associated()) call p_atm_a%view(p_atm)
  if (eta_a%associated()) call eta_a%view(eta)
  nullify(sal_u, sal_v, tides_u, tides_v)
  if (AD_a%sal_u_a%associated()) call AD_a%sal_u_a%view(sal_u)
  if (AD_a%sal_v_a%associated()) call AD_a%sal_v_a%view(sal_v)
  if (AD_a%tides_u_a%associated()) call AD_a%tides_u_a%view(tides_u)
  if (AD_a%tides_v_a%associated()) call AD_a%tides_v_a%view(tides_v)
  use_p_atm = associated(p_atm)
  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S, T_use, S_use, T_tmp, S_tmp)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  tv_use => tv_tmp_a
  use_ALE = .false.
  if (have_ALE) use_ALE = CS%reconstruct .and. use_EOS

  H_to_RL2_T2 = vgrid%g_Earth*vgrid%H_to_RZ
  dp_neglect = vgrid%g_Earth*vgrid%H_to_RZ * vgrid%H_subroundoff
  alpha_ref = 1.0 / CS%rho_ref
  I_gEarth = 1.0 / vgrid%g_Earth
  p_nonvanished = vgrid%g_Earth*vgrid%H_to_RZ*CS%h_nonvanished

  if (CS%do_MassWt_diag) then
    MassWt_u(:,:,:) = 0.0 ; MassWt_v(:,:,:) = 0.0
  endif

  if (use_p_atm) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      p(i,j,1) = p_atm(i,j)
    enddo
  else
    ! oneatm = 101325.0 * US%Pa_to_RL2_T2 ! 1 atm scaled to [R L2 T-2 ~> Pa]
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      p(i,j,1) = 0.0 ! or oneatm
    enddo
  endif
  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
    do k=2,nz+1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
    p(i,j,K) = p(i,j,K-1) + H_to_RL2_T2 * h(i,j,k-1)
  enddo ; enddo ; enddo

  if (use_EOS) then
  !   With a bulk mixed layer, replace the T & S of any layers that are
  ! lighter than the buffer layer with the properties of the buffer
  ! layer.  These layers will be massless anyway, and it avoids any
  ! formal calculations with hydrostatically unstable profiles.
    if (nkmb>0) then
      call tv_tmp_a%T_a%allocView(T_tmp, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),nz])
      call tv_tmp_a%S_a%allocView(S_tmp, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),nz])
      T_use => T_tmp ; S_use => S_tmp
      tv_tmp_a%eqn_of_state => tv_a%eqn_of_state
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        p_ref(i) = tv_a%P_Ref ; enddo
      !$OMP parallel do default(shared) private(Rho_cv_BL)
      do j=Jsq,Jeq+1
        do concurrent (k=bxHbuf%idxS(3):bxHbuf%idxE(3), i=bxHbuf%idxS(1):bxHbuf%idxE(1))
          T_use(i,j,k) = T(i,j,k) ; S_use(i,j,k) = S(i,j,k)
        enddo
        call calculate_density(T(:,j,nkmb), S(:,j,nkmb), p_ref, Rho_cv_BL(:), &
                               tv_a%eqn_of_state, EOSdom)
        do concurrent (k=bxHisop%idxS(3):bxHisop%idxE(3), i=bxHisop%idxS(1):bxHisop%idxE(1))
          if (Rlay(k) < Rho_cv_BL(i)) then
            T_use(i,j,k) = T(i,j,nkmb) ; S_use(i,j,k) = S(i,j,nkmb)
          else
            T_use(i,j,k) = T(i,j,k) ; S_use(i,j,k) = S(i,j,k)
          endif
        enddo
      enddo
    else
      T_use => T ; S_use => S
      tv_use => tv_a
    endif
  endif

  ! T_t, T_b, S_t and S_b were set by PressureForce_FV_pre when use_ALE and CS%Recon_Scheme is 1, 2 or 3.
  if (CS%reset_intxpa_integral .and. .not.(use_ALE .and. ((CS%Recon_Scheme == 1) .or. &
      (CS%Recon_Scheme == 2) .or. (CS%Recon_Scheme == 3)))) then
    do concurrent (k=bxHface%idxS(3):bxHface%idxE(3), j=bxHface%idxS(2):bxHface%idxE(2), &
                   i=bxHface%idxS(1):bxHface%idxE(1))
      T_b(i,j,k) = T(i,j,k) ; S_b(i,j,k) = S(i,j,k)
    enddo
  endif

  if (use_EOS) then
    call p_top_a%alloc(lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)], source=p(:,:,1))
    call p_bot_a%alloc(lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)], source=p(:,:,nz+1))
  endif
  ! Calculate 4 integrals through the layer that are required in the
  ! subsequent calculation.
  if (use_EOS) then
    if ( use_ALE .and. CS%Recon_Scheme > 0 ) then
      if ( CS%Recon_Scheme == 1 .or. CS%Recon_Scheme == 3 ) then
        call int_spec_vol_dp_generic_plm(bxH0, bxQ0, bxHface, T_t_a, T_b_a, S_t_a, S_b_a, p_a, alpha_ref, dp_neglect, &
                                         p_bot_a, tv_a%eqn_of_state, dza_a, intp_dza_a, intx_dza_a, inty_dza_a, &
                                         P_surf_a=p_top_a, MassWghtInterp=CS%MassWghtInterp, &
                                         MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, p_nv=p_nonvanished)
      elseif ( CS%Recon_Scheme == 2 ) then
      !  call int_spec_vol_dp_generic_ppm ( tv%T(:,:,k), T_t(:,:,k), T_b(:,:,k), &
      !            tv%S(:,:,k), S_t(:,:,k), S_b(:,:,k), p(:,:,K), p(:,:,K+1), &
      !            alpha_ref, G%HI, tv%eqn_of_state, dza(:,:,k), intp_dza(:,:,k), &
      !            intx_dza(:,:,k), inty_dza(:,:,k), P_surf=p(:,:,1), MassWghtInterp=CS%MassWghtInterp)
      endif
    else
      call int_specific_vol_dp_TR(bxH0, bxQ0, bxU0, bxV0, bxHface, tv_use%T_a, tv_use%S_a, p_a, alpha_ref, &
                                  tv_a%eqn_of_state, dza_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a=p_bot_a, &
                                  P_surf_a=p_top_a, dP_tiny=dp_neglect, MassWghtInterp=CS%MassWghtInterp, &
                                  MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, p_nv=p_nonvanished)
    endif
    if (CS%do_MassWt_diag) &
      call diagnose_mass_weight_p(bxH0, bxU0, bxV0, p_a, p_bot_a, p_top_a, dp_neglect, CS%MassWghtInterp, MassWt_u_a, &
                                  MassWt_v_a, MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, p_nv=p_nonvanished)
  else
    !$OMP parallel do default(shared) private(alpha_anom,dp)
    do k=1,nz
      alpha_anom = 1.0 / Rlay(k) - alpha_ref
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dp(i,j) = H_to_RL2_T2 * h(i,j,k)
        dza(i,j,k) = alpha_anom * dp(i,j)
        intp_dza(i,j,k) = 0.5 * alpha_anom * dp(i,j)**2
      enddo
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
        intx_dza(i,j,k) = 0.5 * alpha_anom * (dp(i,j)+dp(i+1,j))
      enddo
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
        inty_dza(i,j,k) = 0.5 * alpha_anom * (dp(i,j)+dp(i,j+1))
      enddo
    enddo
  endif
  call p_top_a%free() ; call p_bot_a%free()

  !   The bottom geopotential anomaly is calculated first so that the increments
  ! to the geopotential anomalies can be reused.  Alternately, the surface
  ! geopotential could be calculated directly with separate calls to
  ! int_specific_vol_dp with alpha_ref=0, and the anomalies used going
  ! downward, which would relieve the need for dza, intp_dza, intx_dza, and
  ! inty_dza to be 3-D arrays.

  ! Sum vertically to determine the surface geopotential anomaly.
  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
    do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
      za(i,j,nz+1) = alpha_ref*p(i,j,nz+1) - vgrid%g_Earth*bathyT(i,j)
    enddo
    do k=nz,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
      za(i,j,K) = za(i,j,K+1) + dza(i,j,k)
    enddo ; enddo
  enddo

  ! Calculate and add self-attraction and loading (SAL) geopotential height anomaly to interface height.
  if (CS%calculate_SAL) then
    if (CS%sal_use_bpa) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        pbot(i,j) = p(i,j,nz+1)
      enddo
      call calc_SAL(bxH0, bxHface, pbot_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        SSH(i,j) = (za(i,j,1) - alpha_ref*p(i,j,1)) * I_gEarth - Z_ref
        ! Remove above sea level topography at floodable cells
        SSH(i,j) = SSH(i,j) - max(-bathyT(i,j)-meanSL(i,j), 0.0)
      enddo
      call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
    endif

    ! This gives new answers after the change of separating SAL from tidal forcing module.
    if ((CS%tides_answer_date>20230630) .or. (.not.vgrid%semi_Boussinesq) .or. (.not.CS%tides)) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        za(i,j,1) = za(i,j,1) - vgrid%g_Earth * e_sal(i,j)
      enddo
    endif
  endif

  ! Calculate and add tidal geopotential height anomaly to interface height.
  if (CS%tides) then
    if ((CS%tides_answer_date>20230630) .or. (.not.vgrid%semi_Boussinesq)) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        za(i,j,1) = za(i,j,1) - vgrid%g_Earth * (e_tidal_eq(i,j) + e_tidal_sal(i,j))
      enddo
    else  ! This block recreates older answers with tides.
      if (.not.CS%calculate_SAL) e_sal(:,:) = 0.0
      call calc_tidal_forcing_legacy(bxHface, e_sal_a, e_sal_and_tide_a, e_tidal_eq_a, e_tidal_sal_a, &
                                     now, tide_opts)
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        za(i,j,1) = za(i,j,1) - vgrid%g_Earth * e_sal_and_tide(i,j)
      enddo
    endif
  endif

  ! Find the height anomalies at the interfaces.  If there are no tides and no SAL,
  ! there is no need to correct za, but omitting this changes answers at roundoff.
  do k=1,nz
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      za(i,j,K+1) = za(i,j,K) - dza(i,j,k)
    enddo
  enddo

  if (CS%debug) then
    call hchksum(za, "Pre-correction za", HI, haloshift=1, unscale=L_T_to_m_s**2)
    call hchksum(p, "Pre-correction p", HI, haloshift=1, unscale=RL2_T2_to_Pa)
  endif

  !   With an ice-shelf or icebergs, this linearity condition might need to be applied
  ! to a sub-surface interface.
  if (CS%correction_intxpa .or. CS%reset_intxpa_integral) then
    ! Determine surface temperature and salinity for use in the pressure gradient corrections
    if (use_ALE .and. (CS%Recon_Scheme > 0)) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        T_top(i,j) = T_t(i,j,1) ; S_top(i,j) = S_t(i,j,1)
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        T_top(i,j) = T(i,j,1) ; S_top(i,j) = S(i,j,1)
      enddo
    endif
  endif

  if (CS%correction_intxpa) then
    ! This version makes a 5 point quadrature correction for hydrostatic variations in surface
    ! pressure under ice.
    !$OMP parallel do default(shared) private(dp_sfc,T5,S5,p5,wt_R,SpV5)
    do j=js,je ; do I=Isq,Ieq
      intx_za_cor(I,j) = 0.0
      dp_sfc = (p(i+1,j,1) - p(i,j,1))
      ! If the changes in pressure and height anomaly were explicable by just a hydrostatic balance,
      ! the implied specific volume would be   SpV_implied = alpha_ref - (dza_x / dp_x)
      if (dp_sfc * (alpha_ref*dp_sfc - (za(i+1,j,1)-za(i,j,1))) > 0.0) then
        T5(1) = T_top(i,j) ; T5(5) = T_top(i+1,j)
        S5(1) = S_top(i,j) ; S5(5) = S_top(i+1,j)
        p5(1) = p(i,j,1)   ; p5(5) = p(i+1,j,1)
        do m=2,4
          wt_R =  0.25*real(m-1)
          T5(m) = T5(1) + (T5(5)-T5(1))*wt_R
          S5(m) = S5(1) + (S5(5)-S5(1))*wt_R
          p5(m) = p5(1) + (p5(5)-p5(1))*wt_R
        enddo !m
        call calculate_spec_vol(T5, S5, p5, SpV5, tv_a%eqn_of_state, spv_ref=alpha_ref)
        ! See the Boussinesq calculation of inty_pa_cor for the derivation of the following expression.
        intx_za_cor(I,j) = C1_90 * (4.75*(SpV5(5)-SpV5(1)) + 5.5*(SpV5(4)-SpV5(2))) * dp_sfc
        ! Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
      endif
      intx_za(I,j,1) = 0.5*(za(i,j,1) + za(i+1,j,1)) + intx_za_cor(I,j)
    enddo ; enddo
    !$OMP parallel do default(shared) private(dp_sfc,T5,S5,p5,wt_R,SpV5)
    do J=Jsq,Jeq ; do i=is,ie
      inty_za_cor(i,J) = 0.0
      dp_sfc = (p(i,j+1,1) - p(i,j,1))
      if (dp_sfc * (alpha_ref*dp_sfc - (za(i,j+1,1)-za(i,j,1))) > 0.0) then
        ! The pressure/depth relationship has a positive implied specific volume.
        T5(1) = T_top(i,j) ; T5(5) = T_top(i,j+1)
        S5(1) = S_top(i,j) ; S5(5) = S_top(i,j+1)
        p5(1) = p(i,j,1)   ; p5(5) = p(i,j+1,1)
        do m=2,4
          wt_R =  0.25*real(m-1)
          T5(m) = T5(1) + (T5(5)-T5(1))*wt_R
          S5(m) = S5(1) + (S5(5)-S5(1))*wt_R
          p5(m) = p5(1) + (p5(5)-p5(1))*wt_R
        enddo !m
        call calculate_spec_vol(T5, S5, p5, SpV5, tv_a%eqn_of_state, spv_ref=alpha_ref)
        ! See the Boussinesq calculation of inty_pa_cor for the derivation of the following expression.
        inty_za_cor(i,J) = C1_90 * (4.75*(SpV5(5)-SpV5(1)) + 5.5*(SpV5(4)-SpV5(2))) * dp_sfc
      endif
      inty_za(i,J,1) = 0.5*(za(i,j,1) + za(i,j+1,1)) + inty_za_cor(i,J)
    enddo ; enddo
  else
    !   This order of integrating upward and then downward again is necessary with
    ! a nonlinear equation of state, so that the surface geopotentials will go
    ! linearly between the values at thickness points, but the bottom geopotentials
    ! will not now be linear at the sub-grid-scale.  Doing this ensures no motion
    ! with flat isopycnals, even with a nonlinear equation of state.
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      intx_za(I,j,1) = 0.5*(za(i,j,1) + za(i+1,j,1))
    enddo
    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      inty_za(i,J,1) = 0.5*(za(i,j,1) + za(i,j+1,1))
    enddo
  endif

  do k=1,nz
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      intx_za(I,j,K+1) = intx_za(I,j,K) - intx_dza(I,j,k)
    enddo
  enddo
  do k=1,nz
    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      inty_za(i,J,K+1) = inty_za(i,J,K) - inty_dza(i,J,k)
    enddo
  enddo

  if (CS%debug) then
    call uvchksum("Prelim int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
                  symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
    call uvchksum("Prelim int[xy]_dza", intx_dza, inty_dza, HI, haloshift=0, &
                  symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
  endif

  if (CS%reset_intxpa_integral) then
    ! Having stored the pressure gradient info, we can work out where the first nonvanished layers is
    ! reset intx_za there, then adjust intx_za throughout the water column.

    ! Zero out the 2-d arrays that will be set from various reference interfaces.
    T_int_W(:,:) = 0.0 ; S_int_W(:,:) = 0.0 ; p_int_W(:,:) = 0.0
    T_int_E(:,:) = 0.0 ; S_int_E(:,:) = 0.0 ; p_int_E(:,:) = 0.0
    intx_za_nonlin(:,:) = 0.0 ; intx_za_cor_ri(:,:) = 0.0 ; dp_int_x(:,:) = 0.0
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      seek_x_cor(I,j) = (mask2dCu(I,j) > 0.)
      delta_p_x(I,j)  = 0.0
    enddo

    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      if (seek_x_cor(I,j)) then
      if ((p(i+1,j,2) >= p(i,j,1)) .and. (p(i,j,2) >= p(i+1,j,1))) then
        ! This is the typical case in the open ocean, so use the topmost interface.
        T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
        S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
        p_int_W(I,j) = p(i,j,1) ; p_int_E(I,j) = p(i+1,j,1)
        intx_za_nonlin(I,j) = intx_za(I,j,1) - 0.5*(za(i,j,1) + za(i+1,j,1))
        dp_int_x(I,j) = p(i+1,j,1)-p(i,j,1)
        seek_x_cor(I,j) = .false.
      endif
    endif ; enddo

    do k=1,nz
      do_more_k = .false.
      do j=js,je ; do I=Isq,Ieq ; if (seek_x_cor(I,j)) then
        ! Find the topmost layer for which both sides are nonvanished and mass-weighting is not
        ! activated in the subgrid interpolation.
        if (((h(i,j,k) > CS%h_nonvanished) .and. (h(i+1,j,k) > CS%h_nonvanished)) .and. &
            (max(0., p(i,j,1)-p(i+1,j,K+1), p(i+1,j,1)-p(i,j,K+1)) <= 0.0)) then
          ! Store properties at the bottom of this cell to get a "good estimate" for intxpa at
          ! the interface below this cell (it might have quadratic pressure dependence if sloped)
          T_int_W(I,j) = T_b(i,j,k) ; T_int_E(I,j) = T_b(i+1,j,k)
          S_int_W(I,j) = S_b(i,j,k) ; S_int_E(I,j) = S_b(i+1,j,k)
          p_int_W(I,j) = p(i,j,K+1) ; p_int_E(I,j) = p(i+1,j,K+1)

          intx_za_nonlin(I,j) = intx_za(I,j,K+1) - 0.5*(za(i,j,K+1) + za(i+1,j,K+1))
          dp_int_x(I,j) = p(i+1,j,K+1)-p(i,j,K+1)
          seek_x_cor(I,j) = .false.
        else
          do_more_k = .true.
        endif
      endif ; enddo ; enddo
      if (.not.do_more_k) exit  ! All reference interfaces have been found, so stop working downward.
    enddo

    if (do_more_k) then
      if (CS%reset_intxpa_flattest) then
      ! There are still points where a correction is needed, so use flattest interface
        do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1)) DO_LOCALITY(local(k))
          if (seek_x_cor(I,j)) then
          ! choose top layer first
          T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
          S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
          p_int_W(I,j) = p(i,j,1) ; p_int_E(I,j) = p(i+1,j,1)
          intx_za_nonlin(I,j) = intx_za(I,j,1) - 0.5*(za(i,j,1) + za(i+1,j,1))
          dp_int_x(I,j) = p(i+1,j,1)-p(i,j,1)
          delta_p_x(I,j) = abs(p(i+1,j,1)-p(i,j,1))
          do k=1,nz
            if (abs(p(i+1,j,k+1)-p(i,j,k+1)) < delta_p_x(I,j)) then
              ! bottom of layer is less sloped than top. Use this layer
              delta_p_x(I,j) = abs(p(i+1,j,k+1)-p(i,j,k+1))
              T_int_W(I,j) = T_b(i,j,k) ; T_int_E(I,j) = T_b(i+1,j,k)
              S_int_W(I,j) = S_b(i,j,k) ; S_int_E(I,j) = S_b(i+1,j,k)
              p_int_W(I,j) = p(i,j,K+1) ; p_int_E(I,j) = p(i+1,j,K+1)
              intx_za_nonlin(I,j) = intx_za(I,j,K+1) - 0.5*(za(i,j,K+1) + za(i+1,j,K+1))
              dp_int_x(I,j) = p(i+1,j,K+1)-p(i,j,K+1)
            endif
          enddo
        seek_x_cor(I,j) = .false.
        endif ; enddo
      else
        ! There are still points where a correction is needed, so use the top interface.
        do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
          if (seek_x_cor(I,j)) then
          T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
          S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
          p_int_W(I,j) = p(i,j,1) ; p_int_E(I,j) = p(i+1,j,1)
          intx_za_nonlin(I,j) = intx_za(I,j,1) - 0.5*(za(i,j,1) + za(i+1,j,1))
          dp_int_x(I,j) = p(i+1,j,1)-p(i,j,1)
          seek_x_cor(I,j) = .false.
        endif ; enddo
      endif
    endif

    do j=js,je
      do I=Isq,Ieq
        ! This expression assumes that temperature and salinity vary linearly with pressure
        ! between the corners of the reference interfaces found above to get a correction to
        ! intx_pa that takes nonlinearities in the equation of state into account.
        ! It is derived from a 5 point quadrature estimate of the integral with a large-scale
        ! linear correction so that the pressures and heights match at the end-points.  It turns
        ! out that this linear correction cancels out the mid-point specific volume.
        ! This can be used without masking because dp_int_x and intx_za_nonlin are 0 over land.
        T5(1) = T_Int_W(I,j) ; S5(1) = S_Int_W(I,j) ; p5(1) = p_Int_W(I,j)
        T5(5) = T_Int_E(I,j) ; S5(5) = S_Int_E(I,j) ; p5(5) = p_Int_E(I,j)
        T5(2) = 0.25*(3.0*T5(1) + T5(5)) ; T5(4) = 0.25*(3.0*T5(5) + T5(1)) ; T5(3) = 0.5*(T5(5) + T5(1))
        S5(2) = 0.25*(3.0*S5(1) + S5(5)) ; S5(4) = 0.25*(3.0*S5(5) + S5(1)) ; S5(3) = 0.5*(S5(5) + S5(1))
        p5(2) = 0.25*(3.0*p5(1) + p5(5)) ; p5(4) = 0.25*(3.0*p5(5) + p5(1)) ; p5(3) = 0.5*(p5(5) + p5(1))
        call calculate_spec_vol(T5, S5, p5, SpV5, tv_a%eqn_of_state, spv_ref=alpha_ref)

        ! Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        intx_za_cor_ri(I,j) = C1_90 * (4.75*(SpV5(5)-SpV5(1)) + 5.5*(SpV5(4)-SpV5(2))) * &
                                      dp_int_x(I,j) - intx_za_nonlin(I,j)
      enddo
    enddo

    ! Repeat the calculations above for v-velocity points.
    T_int_S(:,:) = 0.0 ; S_int_S(:,:) = 0.0 ; p_int_S(:,:) = 0.0
    T_int_N(:,:) = 0.0 ; S_int_N(:,:) = 0.0 ; p_int_N(:,:) = 0.0
    inty_za_nonlin(:,:) = 0.0 ; inty_za_cor_ri(:,:) = 0.0 ; dp_int_y(:,:) = 0.0
    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      seek_y_cor(i,J) = (mask2dCv(i,J) > 0.)
      delta_p_y(i,J) = 0.0
    enddo

    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      if (seek_y_cor(i,J)) then
      if ((p(i,j+1,2) >= p(i,j,1)) .and. (p(i,j,2) >= p(i,j+1,1))) then
        ! This is the typical case in the open ocean, so use the topmost interface.
        T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
        S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
        p_int_S(i,J) = p(i,j,1) ; p_int_N(i,J) = p(i,j+1,1)
        inty_za_nonlin(i,J) = inty_za(i,J,1) - 0.5*(za(i,j,1) + za(i,j+1,1))
        dp_int_y(i,J) = p(i,j+1,1) - p(i,j,1)
        seek_y_cor(i,J) = .false.
      endif
    endif ; enddo

    do k=1,nz
      do_more_k = .false.
      do J=Jsq,Jeq ; do i=is,ie ; if (seek_y_cor(i,J)) then
        ! Find the topmost layer for which both sides are nonvanished and mass-weighting is not
        ! activated in the subgrid interpolation.
        if (((h(i,j,k) > CS%h_nonvanished) .and. (h(i,j+1,k) > CS%h_nonvanished)) .and. &
            (max(0., p(i,j,1)-p(i,j+1,K+1), p(i,j+1,1)-p(i,j,K+1)) <= 0.0)) then
          ! Store properties at the bottom of this cell to get a "good estimate" for intypa at
          ! the interface below this cell (it might have quadratic pressure dependence if sloped)
          T_int_S(i,J) = T_b(i,j,k) ; T_int_N(i,J) = T_b(i,j+1,k)
          S_int_S(i,J) = S_b(i,j,k) ; S_int_N(i,J) = S_b(i,j+1,k)
          p_int_S(i,J) = p(i,j,K+1) ; p_int_N(i,J) = p(i,j+1,K+1)
          inty_za_nonlin(i,J) = inty_za(i,J,K+1) - 0.5*(za(i,j,K+1) + za(i,j+1,K+1))
          dp_int_y(i,J) = p(i,j+1,K+1) - p(i,j,K+1)
          seek_y_cor(i,J) = .false.
        else
          do_more_k = .true.
        endif
      endif ; enddo ; enddo
      if (.not.do_more_k) exit  ! All reference interfaces have been found, so stop working downward.
    enddo

    if (do_more_k) then
      if (CS%reset_intxpa_flattest) then
        ! There are still points where a correction is needed, so use flattest interface.
        do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1)) DO_LOCALITY(local(k))
          if (seek_y_cor(i,J)) then
          ! choose top interface first
          T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
          S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
          p_int_S(i,J) = p(i,j,1) ; p_int_N(i,J) = p(i,j+1,1)
          inty_za_nonlin(i,J) = inty_za(i,J,1) - 0.5*(za(i,j,1) + za(i,j+1,1))
          dp_int_y(i,J) = p(i,j+1,1) - p(i,j,1)
          delta_p_y(i,J) = abs(p(i,j+1,1)-p(i,j,1))
          do k=1,nz
            if (abs(p(i,j+1,k+1)-p(i,j,k+1)) < delta_p_y(i,J)) then
              ! bottom of layer is less sloped than top. Use this layer
              delta_p_y(i,J) = abs(p(i,j+1,k+1)-p(i,j,k+1))
              T_int_S(i,J) = T_b(i,j,k) ; T_int_N(i,J) = T_b(i,j+1,k)
              S_int_S(i,J) = S_b(i,j,k) ; S_int_N(i,J) = S_b(i,j+1,k)
              p_int_S(i,J) = p(i,j,K+1) ; p_int_N(i,J) = p(i,j+1,K+1)
              inty_za_nonlin(i,J) = inty_za(i,J,K+1) - 0.5*(za(i,j,K+1) + za(i,j+1,K+1))
              dp_int_y(i,J) = p(i,j+1,K+1) - p(i,j,K+1)
            endif
          enddo
          seek_y_cor(i,J) = .false.
        endif ; enddo
      else
        ! There are still points where a correction is needed, so use the top interface.
        do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
          if (seek_y_cor(i,J)) then
          T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
          S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
          p_int_S(i,J) = p(i,j,1) ; p_int_N(i,J) = p(i,j+1,1)
          inty_za_nonlin(i,J) = inty_za(i,J,1) - 0.5*(za(i,j,1) + za(i,j+1,1))
          dp_int_y(i,J) = p(i,j+1,1) - p(i,j,1)
          seek_y_cor(i,J) = .false.
        endif ; enddo
      endif
    endif

    do J=Jsq,Jeq
      do i=is,ie
        ! This expression assumes that temperature and salinity vary linearly with pressure
        ! between the corners of the reference interfaces found above to get a correction to
        ! intx_pa that takes nonlinearities in the equation of state into account.
        ! It is derived from a 5 point quadrature estimate of the integral with a large-scale
        ! linear correction so that the pressures and heights match at the end-points.  It turns
        ! out that this linear correction cancels out the mid-point specific volume.
        ! This can be used without masking because dp_int_x and intx_za_nonlin are 0 over land.
        T5(1) = T_Int_S(i,J) ; S5(1) = S_Int_S(i,J) ; p5(1) = p_Int_S(i,J)
        T5(5) = T_Int_N(i,J) ; S5(5) = S_Int_N(i,J) ; p5(5) = p_Int_N(i,J)
        T5(2) = 0.25*(3.0*T5(1) + T5(5)) ; T5(4) = 0.25*(3.0*T5(5) + T5(1)) ; T5(3) = 0.5*(T5(5) + T5(1))
        S5(2) = 0.25*(3.0*S5(1) + S5(5)) ; S5(4) = 0.25*(3.0*S5(5) + S5(1)) ; S5(3) = 0.5*(S5(5) + S5(1))
        p5(2) = 0.25*(3.0*p5(1) + p5(5)) ; p5(4) = 0.25*(3.0*p5(5) + p5(1)) ; p5(3) = 0.5*(p5(5) + p5(1))
        call calculate_spec_vol(T5, S5, p5, SpV5, tv_a%eqn_of_state, spv_ref=alpha_ref)

        ! Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        inty_za_cor_ri(i,J) = C1_90 * (4.75*(SpV5(5)-SpV5(1)) + 5.5*(SpV5(4)-SpV5(2))) * &
                                      dp_int_y(i,J) - inty_za_nonlin(i,J)
      enddo
    enddo

    if (CS%debug) then
      call uvchksum("Pre-reset int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
      call uvchksum("int[xy]_za_cor", intx_za_cor_ri, inty_za_cor_ri, HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
      call uvchksum("int[xy]_za_nonlin", intx_za_nonlin, inty_za_nonlin, HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
      call uvchksum("dp_int_[xy]", dp_int_x, dp_int_y, HI, haloshift=0, &
                    symmetric=symmetric, unscale=RL2_T2_to_Pa)
    endif

    ! Correct intx_pa and inty_pa at each interface using vertically constant corrections.
    do concurrent (K=bxUintf%idxS(3):bxUintf%idxE(3), j=bxUintf%idxS(2):bxUintf%idxE(2), &
                   I=bxUintf%idxS(1):bxUintf%idxE(1))
      intx_za(I,j,K) = intx_za(I,j,K) + intx_za_cor_ri(I,j)
    enddo

    do concurrent (K=bxVintf%idxS(3):bxVintf%idxE(3), J=bxVintf%idxS(2):bxVintf%idxE(2), &
                   i=bxVintf%idxS(1):bxVintf%idxE(1))
      inty_za(i,J,K) = inty_za(i,J,K) + inty_za_cor_ri(i,J)
    enddo

    if (CS%debug) then
      call uvchksum("Post-reset int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
    endif

  endif ! intx_za and inty_za have now been reset to reflect the properties of an unimpeded interface.

  !$OMP parallel do default(shared) private(dp)
  do k=1,nz
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      dp(i,j) = H_to_RL2_T2 * h(i,j,k)
    enddo

    ! Find the horizontal pressure gradient accelerations.
    ! These expressions for the accelerations have been carefully checked in
    ! a set of idealized cases, and should be bug-free.
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      PFu(I,j,k) = ( ((za(i,j,K+1)*dp(i,j) + intp_dza(i,j,k)) - &
                      (za(i+1,j,K+1)*dp(i+1,j) + intp_dza(i+1,j,k))) + &
                     ((dp(i+1,j) - dp(i,j)) * intx_za(I,j,K+1) - &
                      (p(i+1,j,K) - p(i,j,K)) * intx_dza(I,j,k)) ) * &
                   (2.0*IdxCu(I,j) / ((dp(i,j) + dp(i+1,j)) + dp_neglect))
    enddo

    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      PFv(i,J,k) = (((za(i,j,K+1)*dp(i,j) + intp_dza(i,j,k)) - &
                     (za(i,j+1,K+1)*dp(i,j+1) + intp_dza(i,j+1,k))) + &
                    ((dp(i,j+1) - dp(i,j)) * inty_za(i,J,K+1) - &
                     (p(i,j+1,K) - p(i,j,K)) * inty_dza(i,J,k))) * &
                    (2.0*IdyCv(i,J) / ((dp(i,j) + dp(i,j+1)) + dp_neglect))
    enddo
  enddo

  if (CS%GFS_scale < 1.0) then
    ! Adjust the Montgomery potential to make this a reduced gravity model.
    if (use_EOS) then
      !$OMP parallel do default(shared) private(rho_in_situ)
      do j=Jsq,Jeq+1
        call calculate_density(T_use(:,j,1), S_use(:,j,1), p(:,j,1), rho_in_situ, &
                               tv_a%eqn_of_state, EOSdom)

        do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          dM(i,j) = (CS%GFS_scale - 1.0) * (p(i,j,1)*(1.0/rho_in_situ(i) - alpha_ref) + za(i,j,1))
        enddo
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dM(i,j) = (CS%GFS_scale - 1.0) * (p(i,j,1)*(1.0/Rlay(1) - alpha_ref) + za(i,j,1))
      enddo
    endif

    do concurrent (k=bxH0%idxS(3):bxH0%idxE(3))
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
        PFu(I,j,k) = PFu(I,j,k) - (dM(i+1,j) - dM(i,j)) * IdxCu(I,j)
      enddo
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
        PFv(i,J,k) = PFv(i,J,k) - (dM(i,j+1) - dM(i,j)) * IdyCv(i,J)
      enddo
    enddo
  endif

  if (pbce_a%associated()) then
    call set_pbce_nonBouss(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_use, vgrid, CS%GFS_scale, pbce_a, alpha_star_a)
  endif

  if (eta_a%associated()) then
    Pa_to_H = 1.0 / (vgrid%g_Earth * vgrid%H_to_RZ)
    if (use_p_atm) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = (p(i,j,nz+1) - p_atm(i,j))*Pa_to_H ! eta has the same units as h.
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = p(i,j,nz+1)*Pa_to_H ! eta has the same units as h.
      enddo
    endif
  endif

  ! Diagnostics for tidal forcing and SAL height anomaly
  if (CS%do_e_tide_diag) then
    ! To be consistent with old runs, tidal forcing diagnostic also includes total SAL.
    ! New diagnostics are given for each individual field.
    if (CS%tides_answer_date>20230630) then ; do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), &
                                                             i=bxHface%idxS(1):bxHface%idxE(1))
      e_sal_and_tide(i,j) = e_sal(i,j) + e_tidal_eq(i,j) + e_tidal_sal(i,j)
    enddo ; endif
  endif
  if (CS%do_e_sal_diag) e_sal_diag(:,:) = e_sal(:,:)

  ! Diagnostics for tidal forcing and SAL horizontal gradients
  if (CS%calculate_SAL .and. (AD_a%sal_u_a%associated() .or. AD_a%sal_v_a%associated())) then
    if (CS%tides) then ; do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      e_sal(i,j) = e_sal(i,j) + e_tidal_sal(i,j)
    enddo ; endif
    if (AD_a%sal_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                         I=bxU0%idxS(1):bxU0%idxE(1))
      sal_u(I,j,k) = (e_sal(i+1,j) - e_sal(i,j)) * vgrid%g_Earth * IdxCu(I,j)
    enddo ; endif
    if (AD_a%sal_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                         i=bxV0%idxS(1):bxV0%idxE(1))
      sal_v(i,J,k) = (e_sal(i,j+1) - e_sal(i,j)) * vgrid%g_Earth * IdyCv(i,J)
    enddo ; endif
  endif

  if (CS%tides .and. (AD_a%tides_u_a%associated() .or. AD_a%tides_v_a%associated())) then
    if (AD_a%tides_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                           I=bxU0%idxS(1):bxU0%idxE(1))
      tides_u(I,j,k) = (e_tidal_eq(i+1,j) - e_tidal_eq(i,j)) * vgrid%g_Earth * IdxCu(I,j)
    enddo ; endif
    if (AD_a%tides_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                           i=bxV0%idxS(1):bxV0%idxE(1))
      tides_v(i,J,k) = (e_tidal_eq(i,j+1) - e_tidal_eq(i,j)) * vgrid%g_Earth * IdyCv(i,J)
    enddo ; endif
  endif

  call dza_a%free() ; call intp_dza_a%free() ; call intx_dza_a%free() ; call inty_dza_a%free()
  call p_a%free() ; call SSH_a%free() ; call pbot_a%free() ; call e_sal_a%free()
  call tv_tmp_a%free()
end subroutine PressureForce_FV_nonBouss_fortran

!> Runs PressureForce_FV_nonBouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the PRESSUREFORCE_FV_NONBOUSS_MODE environment variable.
subroutine PressureForce_FV_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, &
                                     tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, L_T_to_m_s, &
                                     RL2_T2_to_Pa, Z_to_m, vgrid, CS, sal_opts, SAL_CSp, tide_opts, now, have_ALE, &
                                     AD_a, p_atm_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, e_sal_diag_a, &
                                     MassWt_u_a, MassWt_v_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, eta_a)
  type(Box_t),                                intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                                  !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                                  !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                                  !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                                  !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                                intent(in)  :: bxHintI !< Interior interfaces, [is:ie, js:je, ks+1:ke]
  type(Box_t),                                intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                    !! layers,
                                                                    !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                                intent(in)  :: bxHisop !< h-points beside the faces in the interior
                                                                     !! layers,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(Box_t),                                intent(in)  :: bxUintf !< u-points at every interface,
                                                                     !! [Isq:Ieq, js:je, ks:ke+1]
  type(Box_t),                                intent(in)  :: bxVintf !< v-points at every interface,
                                                                     !! [is:ie, Jsq:Jeq, ks:ke+1]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_ref
    !< A reference value for all geometric height fields, such as bathyT [Z ~> m].
  logical,                                  intent(in)  :: symmetric
    !< True if symmetric memory is used with this domain.
  integer,                                  intent(in)  :: turns !< Number of quarter-turn rotations from input to model
  real,                                     intent(in)  :: L_T_to_m_s
    !< Convert lateral velocities from L T-1 to m s-1                         [T m L-1 s-1 ~> 1]
  real,                                     intent(in)  :: RL2_T2_to_Pa
    !< Convert pressures from R L2 T-2 to Pa                                [Pa T2 R-1 L-2 ~> 1]
  real,                                     intent(in)  :: Z_to_m
    !< A constant that translates distances in the units of depth to meters              [m Z-1 ~> 1]
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> kg m-2]
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration [L T-2 ~> m s-2]
  type(RealArray_t),                          intent(inout) :: PFv_a !< Meridional acceleration [L T-2 ~> m s-2]
  type(PF_FV_opts_CS),                        intent(in)  :: CS  !< Finite volume PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  type(tidal_opts_CS),                        intent(in)  :: tide_opts !< Tidal options and fields
  real,                                       intent(in)  :: now !< The relative time compared with the tidal
                                                                 !! reference [T ~> s]
  logical,                                    intent(in)  :: have_ALE !< True if an ALE control structure is in use
  type(PF_FV_AD_type),                        intent(inout) :: AD_a !< Copies of the acceleration diagnostics
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean
                                                           !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_tidal_eq_a   !< The bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_tidal_sal_a  !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_and_tide_a !< The summation of self-attraction and loading and tidal forcing, used for recovering
                   !! old answers only [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_diag_a   !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
                   !! copied where it is posted as a diagnostic, before any later change to it.
  type(RealArray_t),                          intent(inout) :: &
    MassWt_u_a     !< The fractional mass weighting at a u-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    MassWt_v_a     !< The fractional mass weighting at a v-point [nondim].
  type(RealArray_t),                         intent(inout) :: &
    S_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    S_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    T_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                         intent(inout) :: &
    T_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure
                                                           !! anomaly in each layer due to eta anomalies
                                                           !! [L2 T-2 H-1 ~> m4 s-2 kg-1].
  type(RealArray_t),                          intent(inout) :: eta_a      !< The total column mass used to
                                                           !! calculate PFu and PFv [H ~> kg m-2].
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHintI_c, bxHbuf_c, bxHisop_c, bxUintf_c, &
                        bxVintf_c
  type(RealArray_C)  :: h_c, PFu_c, PFv_c, p_atm_c, e_tidal_eq_c, e_tidal_sal_c, e_sal_and_tide_c, e_sal_diag_c, &
                        MassWt_u_c, MassWt_v_c, T_t_c, T_b_c, S_t_c, S_b_c, pbce_c, eta_c
  logical(c_bool)    :: symmetric_c, have_ALE_c
  type(c_ptr)        :: Domain_c, SAL_CSp_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(PF_FV_opts_CS_C) :: CS_cdesc
  type(SAL_scalar_CS_C) :: sal_opts_cdesc
  type(tidal_opts_CS_C) :: tide_opts_cdesc
  type(PF_FV_AD_C)   :: AD_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "pressureforce_fv_nonbouss"
  mode = getenv_mode("PRESSUREFORCE_FV_NONBOUSS_MODE", default=TIMH_runFORTRAN)

  select case (mode)

    case (TIMH_capture)
      capture = (.not. already_recorded(trim(kernel))) .and. is_root_pe()
      if (capture) then
        dir = "capture"
        rc = mkdir_posix(trim(dir) // c_null_char, int(o'755', c_int))
        binFile  = trim(dir) // "/" // trim(kernel) // ".bin"
        metaFile = trim(dir) // "/" // trim(kernel) // ".meta"
        call rec%open_write(binFile, metaFile)
        call rec%add("_bxH0", bxH0)
        call rec%add("_bxQ0", bxQ0)
        call rec%add("_bxU0", bxU0)
        call rec%add("_bxV0", bxV0)
        call rec%add("_bxHface", bxHface)
        call rec%add("_bxHintI", bxHintI)
        call rec%add("_bxHbuf", bxHbuf)
        call rec%add("_bxHisop", bxHisop)
        call rec%add("_bxUintf", bxUintf)
        call rec%add("_bxVintf", bxVintf)
        call rec%add("_h", h_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call rec%add("_PFu_before", PFu_a)
        call rec%add("_PFv_before", PFv_a)
        call rec%add("_bathyT", Gcore%bathyT)
        call rec%add("_IdxCu", Gcore%IdxCu)
        call rec%add("_IdyCv", Gcore%IdyCv)
        call rec%add("_mask2dCu", Gcore%mask2dCu)
        call rec%add("_mask2dCv", Gcore%mask2dCv)
        call rec%add("_meanSL", Gcore%meanSL)
        call rec%add("_Domain_associated", associated(Domain))
        call rec%add("_Z_ref", Z_ref)
        call rec%add("_symmetric", symmetric)
        call rec%add("_turns", turns)
        call rec%add("_L_T_to_m_s", L_T_to_m_s)
        call rec%add("_RL2_T2_to_Pa", RL2_T2_to_Pa)
        call rec%add("_Z_to_m", Z_to_m)
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call record_PF_FV_opts_CS(rec, "_CS", CS)
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "")
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "_before")
        call rec%add("_SAL_CSp_associated", associated(SAL_CSp))
        call record_tidal_opts_CS(rec, "_tide_opts", tide_opts, "")
        call record_tidal_opts_CS(rec, "_tide_opts", tide_opts, "_before")
        call rec%add("_now", now)
        call rec%add("_have_ALE", have_ALE)
        call record_PF_FV_AD(rec, "_AD", AD_a, "")
        call record_PF_FV_AD(rec, "_AD", AD_a, "_before")
        call rec%add("_p_atm", p_atm_a)
        call rec%add("_e_tidal_eq_before", e_tidal_eq_a)
        call rec%add("_e_tidal_sal_before", e_tidal_sal_a)
        call rec%add("_e_sal_and_tide_before", e_sal_and_tide_a)
        call rec%add("_e_sal_diag_before", e_sal_diag_a)
        call rec%add("_MassWt_u_before", MassWt_u_a)
        call rec%add("_MassWt_v_before", MassWt_v_a)
        call rec%add("_T_t_before", T_t_a)
        call rec%add("_T_b_before", T_b_a)
        call rec%add("_S_t_before", S_t_a)
        call rec%add("_S_b_before", S_b_a)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_eta_before", eta_a)
      endif

      call PressureForce_FV_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxUintf, &
                                             bxVintf, h_a, tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, &
                                             L_T_to_m_s, RL2_T2_to_Pa, Z_to_m, vgrid, CS, sal_opts, SAL_CSp, &
                                             tide_opts, now, have_ALE, AD_a, p_atm_a, e_tidal_eq_a, e_tidal_sal_a, &
                                             e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, MassWt_v_a, T_t_a, T_b_a, &
                                             S_t_a, S_b_a, pbce_a, eta_a)

      if (capture) then
        call rec%add("_PFu_after", PFu_a)
        call rec%add("_PFv_after", PFv_a)
        call record_PF_FV_AD(rec, "_AD", AD_a, "_after")
        call rec%add("_e_tidal_eq_after", e_tidal_eq_a)
        call rec%add("_e_tidal_sal_after", e_tidal_sal_a)
        call rec%add("_e_sal_and_tide_after", e_sal_and_tide_a)
        call rec%add("_e_sal_diag_after", e_sal_diag_a)
        call rec%add("_MassWt_u_after", MassWt_u_a)
        call rec%add("_MassWt_v_after", MassWt_v_a)
        call rec%add("_T_t_after", T_t_a)
        call rec%add("_T_b_after", T_b_a)
        call rec%add("_S_t_after", S_t_a)
        call rec%add("_S_b_after", S_b_a)
        call rec%add("_pbce_after", pbce_a)
        call rec%add("_eta_after", eta_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxQ0_c = bxQ0%to_c()
      bxU0_c = bxU0%to_c()
      bxV0_c = bxV0%to_c()
      bxHface_c = bxHface%to_c()
      bxHintI_c = bxHintI%to_c()
      bxHbuf_c = bxHbuf%to_c()
      bxHisop_c = bxHisop%to_c()
      bxUintf_c = bxUintf%to_c()
      bxVintf_c = bxVintf%to_c()
      h_c = h_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      PFu_c = PFu_a%to_c()
      PFv_c = PFv_a%to_c()
      if (associated(Domain)) then
        Domain_c = c_loc(Domain)
      else
        Domain_c = c_null_ptr
      endif
      symmetric_c = symmetric
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      CS_cdesc = PF_FV_opts_CS_to_c(CS)
      sal_opts_cdesc = SAL_scalar_CS_to_c(sal_opts)
      if (associated(SAL_CSp)) then
        SAL_CSp_c = c_loc(SAL_CSp)
      else
        SAL_CSp_c = c_null_ptr
      endif
      tide_opts_cdesc = tidal_opts_CS_to_c(tide_opts)
      have_ALE_c = have_ALE
      AD_cdesc = PF_FV_AD_to_c(AD_a)
      p_atm_c = p_atm_a%to_c()
      e_tidal_eq_c = e_tidal_eq_a%to_c()
      e_tidal_sal_c = e_tidal_sal_a%to_c()
      e_sal_and_tide_c = e_sal_and_tide_a%to_c()
      e_sal_diag_c = e_sal_diag_a%to_c()
      MassWt_u_c = MassWt_u_a%to_c()
      MassWt_v_c = MassWt_v_a%to_c()
      T_t_c = T_t_a%to_c()
      T_b_c = T_b_a%to_c()
      S_t_c = S_t_a%to_c()
      S_b_c = S_b_a%to_c()
      pbce_c = pbce_a%to_c()
      eta_c = eta_a%to_c()
      call turbotmp_pressureforce_fv_nonbouss_bridge(bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHintI_c, bxHbuf_c, &
                                                     bxHisop_c, bxUintf_c, bxVintf_c, h_c, tv_cdesc, PFu_c, PFv_c, &
                                                     Gcore%C, Domain_c, Z_ref, symmetric_c, int(turns, c_int), &
                                                     L_T_to_m_s, RL2_T2_to_Pa, Z_to_m, vgrid_cdesc, CS_cdesc, &
                                                     sal_opts_cdesc, SAL_CSp_c, tide_opts_cdesc, now, have_ALE_c, &
                                                     AD_cdesc, p_atm_c, e_tidal_eq_c, e_tidal_sal_c, e_sal_and_tide_c, &
                                                     e_sal_diag_c, MassWt_u_c, MassWt_v_c, T_t_c, T_b_c, S_t_c, S_b_c, &
                                                     pbce_c, eta_c)
#endif

    case default
      call PressureForce_FV_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxUintf, &
                                             bxVintf, h_a, tv_a, PFu_a, PFv_a, Gcore, Domain, Z_ref, symmetric, turns, &
                                             L_T_to_m_s, RL2_T2_to_Pa, Z_to_m, vgrid, CS, sal_opts, SAL_CSp, &
                                             tide_opts, now, have_ALE, AD_a, p_atm_a, e_tidal_eq_a, e_tidal_sal_a, &
                                             e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, MassWt_v_a, T_t_a, T_b_a, &
                                             S_t_a, S_b_a, pbce_a, eta_a)

  end select

end subroutine PressureForce_FV_nonBouss

!> \brief Boussinesq analytically-integrated finite volume form of pressure gradient
!!
!! Determines the acceleration due to hydrostatic pressure forces, using
!! the finite volume form of the terms and analytic integrals in depth.
!!
!! To work, the following fields must be set outside of the usual (is:ie,js:je)
!! range before this subroutine is called:
!!   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
subroutine PressureForce_FV_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, &
                                  tv_a, PFu_a, PFv_a, Domain, Z_ref, symmetric, turns, RL2_T2_to_Pa, R_to_kg_m3, &
                                  Z_to_m, Gcore, vgrid, CS, sal_opts, SAL_CSp, have_ALE, AD_a, p_atm_a, e_sal_a, &
                                  e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, MassWt_v_a, &
                                  p_stanley_a, rho_pgf_a, rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, &
                                  eta_a)
  type(Box_t),                                intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                                  !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                                  !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                                  !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                                  !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                                intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                    !! layers,
                                                                    !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                                intent(in)  :: bxHisop !< h-points beside the faces in the interior
                                                                     !! layers,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(Box_t),                                intent(in)  :: bxUintf !< u-points at every interface,
                                                                     !! [Isq:Ieq, js:je, ks:ke+1]
  type(Box_t),                                intent(in)  :: bxVintf !< v-points at every interface,
                                                                     !! [is:ie, Jsq:Jeq, ks:ke+1]
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_ref
    !< A reference value for all geometric height fields, such as bathyT [Z ~> m].
  logical,                                  intent(in)  :: symmetric
    !< True if symmetric memory is used with this domain.
  integer,                                  intent(in)  :: turns !< Number of quarter-turn rotations from input to model
  real,                                     intent(in)  :: RL2_T2_to_Pa
    !< Convert pressures from R L2 T-2 to Pa                                [Pa T2 R-1 L-2 ~> 1]
  real,                                     intent(in)  :: R_to_kg_m3
    !< A constant that translates the units of density to kilograms per meter cubed [kg m-3 R-1 ~> 1]
  real,                                     intent(in)  :: Z_to_m
    !< A constant that translates distances in the units of depth to meters              [m Z-1 ~> 1]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> m]
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration [L T-2 ~> m s-2]
  type(RealArray_t),                          intent(inout) :: PFv_a !< Meridional acceleration [L T-2 ~> m s-2]
  type(PF_FV_opts_CS),                        intent(in)  :: CS  !< Finite volume PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  logical,                                    intent(in)  :: have_ALE !< True if an ALE control structure is in use
  type(PF_FV_AD_type),                        intent(inout) :: AD_a !< Copies of the acceleration diagnostics
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean
                                                         !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_a        !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)    :: &
    e_tidal_eq_a   !< The bottom geopotential anomaly due to tidal forces from astronomical sources
                   !! [Z ~> m].
  type(RealArray_t),                          intent(in)    :: &
    e_tidal_sal_a  !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_and_tide_a !< The summation of self-attraction and loading and tidal forcing [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_diag_a   !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
                   !! copied where it is posted as a diagnostic, before any later change to it.
  type(RealArray_t),                          intent(inout) :: &
    MassWt_u_a     !< The fractional mass weighting at a u-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    MassWt_v_a     !< The fractional mass weighting at a v-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    p_stanley_a    !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  type(RealArray_t),                          intent(inout) :: &
    rho_pgf_a                    !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.
  type(RealArray_t),                          intent(inout) :: &
    rho_stanley_pgf_a            !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.
  type(RealArray_t),                         intent(inout) :: &
    S_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    S_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    T_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                         intent(inout) :: &
    T_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure
                                                         !! anomaly in each layer due to eta anomalies
                                                         !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: eta_a      !< The sea-surface height used to
                                                         !! calculate PFu and PFv [H ~> m], with any
                                                         !! tidal contributions.
  ! Local variables
  type(Box_t) :: bxHfaceI ! Interfaces at the h-points on both sides of the u and v faces,
                          ! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke+1]
  real, dimension(:,:), contiguous, pointer :: bathyT ! Gcore%bathyT viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: meanSL ! Gcore%meanSL viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: IdxCu ! Gcore%IdxCu viewed as an array [L-1 ~> m-1]
  real, dimension(:,:), contiguous, pointer :: IdyCv ! Gcore%IdyCv viewed as an array [L-1 ~> m-1]
  real, dimension(:), contiguous, pointer :: Rlay ! vgrid%Rlay_a viewed as an array [R ~> kg m-3]
  real, dimension(:,:), contiguous, pointer :: mask2dCu ! Gcore%mask2dCu viewed as an array [nondim]
  real, dimension(:,:), contiguous, pointer :: mask2dCv ! Gcore%mask2dCv viewed as an array [nondim]
  type(hor_index_type) :: HI ! Index ranges rebuilt from the boxes and container bounds for the
                             ! checksums and EOS_domain
  type(RealArray_t) :: SSH_a, pbot_a ! The containers holding SSH and pbot
  real, dimension(:,:,:), contiguous, pointer :: &
    e ! Interface height in depth units [Z ~> m].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2))  :: &
    dM          ! The barotropic adjustment to the Montgomery potential to
                ! account for a reduced gravity model [L2 T-2 ~> m2 s-2].
  real, dimension(:,:), contiguous, pointer :: &
    Z_0p, &       ! The height at which the pressure used in the equation of state is 0 [Z ~> m]
    SSH, &      ! Sea surfae height anomaly for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is False [Z ~> m].
    pbot        ! Total bottom pressure for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is True [R L2 T-2 ~> Pa].
  real, dimension(h_a%lb(1):h_a%ub(1)) :: &
    Rho_cv_BL   ! The coordinate potential density in the deepest variable
                ! density near-surface layer [R ~> kg m-3].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    dz_geo      ! The change in geopotential thickness through a layer [L2 T-2 ~> m2 s-2].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    pa          ! The pressure anomaly (i.e. pressure + g*RHO_0*e) at the
                ! the interface atop a layer [R L2 T-2 ~> Pa].
  real, dimension(:,:,:), contiguous, pointer :: &
    dpa, &      ! The change in pressure anomaly between the top and bottom
                ! of a layer [R L2 T-2 ~> Pa].
    intz_dpa    ! The vertical integral in depth of the pressure anomaly less the
                ! pressure anomaly at the top of the layer [H R L2 T-2 ~> m Pa].
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    intx_pa     ! The zonal integral of the pressure anomaly along the interface
                ! atop a layer, divided by the grid spacing [R L2 T-2 ~> Pa].
  real, dimension(:,:,:), contiguous, pointer :: &
    intx_dpa    ! The change in intx_pa through a layer [R L2 T-2 ~> Pa].
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    inty_pa     ! The meridional integral of the pressure anomaly along the
                ! interface atop a layer, divided by the grid spacing [R L2 T-2 ~> Pa].
  real, dimension(:,:,:), contiguous, pointer :: &
    inty_dpa    ! The change in inty_pa through a layer [R L2 T-2 ~> Pa].
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    intx_pa_cor ! Correction for curvature in intx_pa [R L2 T-2 ~> Pa]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    inty_pa_cor ! Correction for curvature in inty_pa [R L2 T-2 ~> Pa]

  ! These variables are used with reset_intxpa_integral.  The values are taken from different
  ! interfaces as a function of position.
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    T_int_W, T_int_E, & ! Temperatures on the reference interface to the east and west of a u-point [C ~> degC]
    S_int_W, S_int_E, & ! Salinities on the reference interface to the east and west of a u-point [S ~> ppt]
    p_int_W, p_int_E, & ! Pressures on the reference interface to the east and west of a u-point [R L2 T-2 ~> Pa]
    intx_pa_nonlin, &   ! Deviations in the previous version of intx_pa for the reference interface
                        ! from the value that would be obtained from assuming that pressure varies
                        ! linearly with depth along that interface [R L2 T-2 ~> Pa].
    dgeo_x, &           ! The change in x in geopotenial height along the reference interface [L2 T-2 ~> m2 s-2]
    intx_pa_cor_ri      ! The correction to intx_pa based on the reference interface calculations [R L2 T-2 ~> Pa]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    T_int_S, T_int_N, & ! Temperatures on the reference interface to the north and south of a v-point [C ~> degC]
    S_int_S, S_int_N, & ! Salinities on the reference interface to the north and south of a v-point [S ~> ppt]
    p_int_S, p_int_N, & ! Pressures on the reference interface to the north and south of a v-point [R L2 T-2 ~> Pa]
    inty_pa_nonlin, &   ! Deviations in the previous version of intx_pa for the reference interface
                        ! from the value that would be obtained from assuming that pressure varies
                        ! linearly with depth along that interface [R L2 T-2 ~> Pa].
    dgeo_y, &           ! The change in y in geopotenial height along the reference interface [L2 T-2 ~> m2 s-2]
    inty_pa_cor_ri      ! The correction to inty_pa based on the reference interface calculations [R L2 T-2 ~> Pa]
  logical, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    seek_x_cor          ! If true, try to find a u-point interface that would provide a better estimate
                        ! of the curvature terms in the intx_pa.
  logical, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    seek_y_cor          ! If true, try to find a v-point interface that would provide a better estimate
                        ! of the curvature terms in the inty_pa.
  real, dimension(PFu_a%lb(1):PFu_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    delta_z_x           ! If using flattest interface for reset integral, store x interface differences [Z ~> m]
  real, dimension(h_a%lb(1):h_a%ub(1),PFv_a%lb(2):PFv_a%ub(2)) :: &
    delta_z_y           ! If using flattest interface for reset integral, store y interface differences [Z ~> m]

  real, dimension(:,:,:), pointer :: &
    T_tmp, &    ! Temporary array of temperatures where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [C ~> degC].
    S_tmp       ! Temporary array of salinities where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [S ~> ppt].
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    T_top, &    ! Temperature of top layer used with correction_intxpa [C ~> degC]
    S_top, &    ! Salinity of top layer used with correction_intxpa [S ~> ppt]
    rho_top     ! Density anomaly of top layer used in calculating intx_pa_cor and inty_pa_cor
  real :: zeros(h_a%lb(1):h_a%ub(1))     ! An array of zero values that can be used as an argument [various]
  real :: rho_in_situ(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) ! The in situ density [R ~> kg m-3].
  real :: p_ref(h_a%lb(1):h_a%ub(1))     !   The pressure used to calculate the coordinate
                             ! density, [R L2 T-2 ~> Pa] (usually 2e7 Pa = 2000 dbar).
  real :: p_surf_EOS(h_a%lb(1):h_a%ub(1))  ! The pressure at the ocean surface determined from the surface height,
                             ! consistent with what is used in the density integral routines [R L2 T-2 ~> Pa]
  real :: p0(h_a%lb(1):h_a%ub(1), h_a%lb(2):h_a%ub(2)) ! An array of zeros to use for pressure [R L2 T-2 ~> Pa].
  real :: dz_geo_sfc         ! The change in surface geopotential height between adjacent cells [L2 T-2 ~> m2 s-2]
  real :: GxRho0             ! The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
  real :: GxRho_ref          ! The gravitational acceleration times reference density [R L2 Z-1 T-2 ~> Pa m-1]
  real :: rho0_int_density   ! Rho0 used in int_density_dz_* subroutines [R ~> kg m-3]
  real :: rho0_set_pbce      ! Rho0 used in set_pbce_Bouss subroutine [R ~> kg m-3]
  real :: h_neglect          ! A thickness that is so small it is usually lost
                             ! in roundoff and can be neglected [H ~> m].
  real :: I_Rho0             ! The inverse of the Boussinesq reference density [R-1 ~> m3 kg-1].
  real :: G_Rho0             ! G_Earth / Rho_0 in [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1].
  real :: I_g_rho            ! The inverse of the density times the gravitational acceleration [Z T2 L-2 R-1 ~> m Pa-1]
  real :: rho_ref            ! The reference density [R ~> kg m-3].
  real :: dz_neglect         ! A minimal thickness [Z ~> m], like e.
  real :: dz_nonvanished     ! A small thickness considered to be vanished for mass weighting [Z ~> m]
  real :: H_to_RL2_T2        ! A factor to convert from thickness units (H) to pressure
                             ! units [R L2 T-2 H-1 ~> Pa m-1 or Pa m2 kg-1].
  real :: T5(5)         ! Temperatures and salinities at five quadrature points [C ~> degC]
  real :: S5(5)         ! Salinities at five quadrature points [S ~> ppt]
  real :: p5(5)         ! Full pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
  real :: pa5(5)        ! The pressure anomaly (i.e. pressure + g*RHO_0*e) at five quadrature points [R L2 T-2 ~> Pa].
  real :: r5(5)         ! Densities at five quadrature points [R ~> kg m-3]
  real :: wt_R          ! A weighting factor [nondim]
  real, parameter :: C1_6 = 1.0/6.0    ! A rational constant [nondim]
  real, parameter :: C1_90 = 1.0/90.0  ! A rational constant [nondim]
  real, dimension(:,:), pointer :: p_atm ! p_atm_a viewed as an array [R L2 T-2 ~> Pa]
  type(RealArray_t) :: e_a ! The container holding e
  type(RealArray_t) :: dpa_a, intz_dpa_a, intx_dpa_a, inty_dpa_a ! The containers holding dpa, intz_dpa,
                                                     ! intx_dpa and inty_dpa
  type(RealArray_t) :: e_top_a ! A copy of e(:,:,1) passed to the density integrals
  type(RealArray_t) :: Z_0p_a ! The container holding Z_0p
  type(RealArray_t) :: rho_star_a ! Never allocated: set_pbce_Bouss gets no rho_star from this form
  real, dimension(:,:), pointer :: eta ! eta_a viewed as an array [H ~> m]
  real, dimension(:,:,:), contiguous, pointer :: h ! h_a viewed as an array [H ~> m]
  real, dimension(:,:,:), contiguous, pointer :: PFu ! PFu_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: PFv ! PFv_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:), contiguous, pointer :: e_sal ! e_sal_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tidal_eq ! e_tidal_eq_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tidal_sal ! e_tidal_sal_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_sal_and_tide ! e_sal_and_tide_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_sal_diag ! e_sal_diag_a viewed as an array [Z ~> m]
  real, dimension(:,:,:), contiguous, pointer :: MassWt_u ! MassWt_u_a viewed as an array [nondim]
  real, dimension(:,:,:), contiguous, pointer :: MassWt_v ! MassWt_v_a viewed as an array [nondim]
  real, dimension(:,:,:), contiguous, pointer :: p_stanley ! p_stanley_a viewed as an array [R L2 T-2 ~> Pa]
  real, dimension(:,:,:), contiguous, pointer :: rho_pgf ! rho_pgf_a viewed as an array [R ~> kg m-3]
  real, dimension(:,:,:), contiguous, pointer :: rho_stanley_pgf ! rho_stanley_pgf_a viewed as an array [R ~> kg m-3]
  real, dimension(:,:,:), contiguous, pointer :: T_t ! T_t_a viewed as an array [C ~> degC]
  real, dimension(:,:,:), contiguous, pointer :: T_b ! T_b_a viewed as an array [C ~> degC]
  real, dimension(:,:,:), contiguous, pointer :: S_t ! S_t_a viewed as an array [S ~> ppt]
  real, dimension(:,:,:), contiguous, pointer :: S_b ! S_b_a viewed as an array [S ~> ppt]
  real, dimension(:,:,:), contiguous, pointer :: sal_u ! AD_a%sal_u_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: sal_v ! AD_a%sal_v_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: tides_u ! AD_a%tides_u_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: tides_v ! AD_a%tides_v_a viewed as an array [L T-2 ~> m s-2]
  logical :: use_p_atm       ! If true, use the atmospheric pressure.
  logical :: use_ALE         ! If true, use an ALE pressure reconstruction.
  logical :: use_EOS         ! If true, density is calculated from T & S using an equation of state.
  logical :: do_more_k       ! If true, there are still points where a flatter interface remains to be found.
  type(PressureForce_tv_type), target :: tv_tmp_a ! A structure of temporary T & S.
  type(PressureForce_tv_type), pointer :: tv_use ! tv_tmp_a, or tv_a when no layers are replaced.
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S, &        ! The salinity in tv_a [S ~> ppt].
    varT, &     ! The SGS variance of potential temperature in tv_a [C2 ~> degC2].
    T_use, &    ! T_tmp, or T when no layers are replaced [C ~> degC].
    S_use       ! S_tmp, or S when no layers are replaced [S ~> ppt].
  integer, dimension(2) :: EOSdom ! The i-computational domain for the equation of state
  integer, dimension(2) :: EOSdom_h ! The i-computational domain for the equation of state at tracer points
  integer, dimension(2) :: EOSdom_u ! The i-computational domain for the equation of state at u-velocity points
  integer, dimension(2) :: EOSdom_v ! The i-computational domain for the equation of state at v-velocity points
  integer :: EOSdom2d(2,2)  ! The 2D compute domain for the equation of state
  integer :: is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, nkmb
  integer :: i, j, k, m, kstart, kend
  type(Box_t) :: bxHblk ! The h-point box of one block of layers, [isc:iec, jsc:jec, kstart:kend]
  type(Box_t) :: bxQblk ! The B-grid-index box of one block of layers, [IscB:IecB, JscB:JecB, kstart:kend]
  type(Box_t) :: bxUblk ! The u-point box of one block of layers, [IscB:IecB, jsc:jec, kstart:kend]
  type(Box_t) :: bxVblk ! The v-point box of one block of layers, [isc:iec, JscB:JecB, kstart:kend]
  type(Box_t) :: bxHfaceBlk ! h-points on both sides of the u and v faces in one block of layers,
                            ! [Isq:Ieq+1, Jsq:Jeq+1, kstart:kend]
  integer :: nkblock

  is = bxH0%idxS(1) ; ie = bxH0%idxE(1) ; js = bxH0%idxS(2) ; je = bxH0%idxE(2) ; nz = bxH0%idxE(3)
  nkblock = CS%nkblock ; if (nkblock <= 0) nkblock = nz
  nkmb=vgrid%nk_rho_varies
  Isq = bxQ0%idxS(1) ; Ieq = bxQ0%idxE(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2)
  EOSdom(1) = Isq - (h_a%lb(1)-1) ;  EOSdom(2) = bxH0%idxE(1)+1 - (h_a%lb(1)-1)
  EOSdom_u(1) = Isq - (PFu_a%lb(1)-1) ; EOSdom_u(2) = Ieq - (PFu_a%lb(1)-1)
  EOSdom_v(1) = is - (h_a%lb(1)-1)   ; EOSdom_v(2) = ie - (h_a%lb(1)-1)

  EOSdom2d(1,:) = EOSdom(:)
  EOSdom2d(2,:) = [Jsq - (h_a%lb(1) - 1), (je + 1) - (h_a%lb(2) - 1)]

  ! TODO: This would be done outside of the function!

  call h_a%view(h)
  call Gcore%bathyT%view(bathyT)
  call Gcore%meanSL%view(meanSL)
  call Gcore%IdxCu%view(IdxCu)
  call Gcore%IdyCv%view(IdyCv)
  call vgrid%Rlay_a%view(Rlay)
  call Gcore%mask2dCu%view(mask2dCu)
  call Gcore%mask2dCv%view(mask2dCv)
  HI%isc = bxH0%idxS(1) ; HI%iec = bxH0%idxE(1) ; HI%jsc = bxH0%idxS(2) ; HI%jec = bxH0%idxE(2)
  HI%isd = h_a%lb(1) ; HI%ied = h_a%ub(1) ; HI%jsd = h_a%lb(2) ; HI%jed = h_a%ub(2)
  HI%IscB = bxQ0%idxS(1) ; HI%IecB = bxQ0%idxE(1) ; HI%JscB = bxQ0%idxS(2) ; HI%JecB = bxQ0%idxE(2)
  bxHfaceI = bxHface%growBy(lo=[0,0,0], hi=[0,0,1])
  HI%IsdB = PFu_a%lb(1) ; HI%IedB = PFu_a%ub(1) ; HI%JsdB = PFv_a%lb(2) ; HI%JedB = PFv_a%ub(2)
  HI%isg = 0 ; HI%ieg = 0 ; HI%jsg = 0 ; HI%jeg = 0 ; HI%IsgB = 0 ; HI%IegB = 0 ; HI%JsgB = 0 ; HI%JegB = 0
  HI%idg_offset = 0 ; HI%jdg_offset = 0 ; HI%niglobal = 0 ; HI%njglobal = 0
  HI%symmetric = symmetric ; HI%turns = turns
  call PFu_a%view(PFu)
  call PFv_a%view(PFv)
  call e_sal_a%view(e_sal)
  call e_tidal_eq_a%view(e_tidal_eq)
  call e_tidal_sal_a%view(e_tidal_sal)
  call e_sal_and_tide_a%view(e_sal_and_tide)
  call e_sal_diag_a%view(e_sal_diag)
  call MassWt_u_a%view(MassWt_u)
  call MassWt_v_a%view(MassWt_v)
  call p_stanley_a%view(p_stanley)
  call rho_pgf_a%view(rho_pgf)
  call rho_stanley_pgf_a%view(rho_stanley_pgf)
  call T_t_a%view(T_t)
  call T_b_a%view(T_b)
  call S_t_a%view(S_t)
  call S_b_a%view(S_b)
  call dpa_a%allocView(dpa, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call intz_dpa_a%allocView(intz_dpa, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call intx_dpa_a%allocView(intx_dpa, lb=[PFu_a%lb(1),h_a%lb(2),1], ub=[PFu_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call inty_dpa_a%allocView(inty_dpa, lb=[h_a%lb(1),PFv_a%lb(2),1], ub=[h_a%ub(1),PFv_a%ub(2),bxH0%idxE(3)])
  call e_a%allocView(e, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)+1])
  call Z_0p_a%allocView(Z_0p, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  call SSH_a%allocView(SSH, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  call pbot_a%allocView(pbot, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])
  nullify(p_atm, eta)
  if (p_atm_a%associated()) call p_atm_a%view(p_atm)
  if (eta_a%associated()) call eta_a%view(eta)
  nullify(sal_u, sal_v, tides_u, tides_v)
  if (AD_a%sal_u_a%associated()) call AD_a%sal_u_a%view(sal_u)
  if (AD_a%sal_v_a%associated()) call AD_a%sal_v_a%view(sal_v)
  if (AD_a%tides_u_a%associated()) call AD_a%tides_u_a%view(tides_u)
  if (AD_a%tides_v_a%associated()) call AD_a%tides_v_a%view(tides_v)
  use_p_atm = associated(p_atm)
  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S, T_use, S_use, T_tmp, S_tmp, varT)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  if (tv_a%varT_a%associated()) call tv_a%varT_a%view(varT)
  tv_use => tv_tmp_a
  use_ALE = .false.
  if (have_ALE) use_ALE = CS%reconstruct .and. use_EOS

  h_neglect = vgrid%H_subroundoff
  dz_neglect = vgrid%dZ_subroundoff
  dz_nonvanished = vgrid%H_to_Z*CS%h_nonvanished
  I_Rho0 = 1.0 / vgrid%Rho0
  G_Rho0 = vgrid%g_Earth / vgrid%Rho0
  GxRho0 = vgrid%g_Earth * vgrid%Rho0
  rho_ref = CS%rho_ref

  if (CS%rho_ref_bug) then
    rho0_int_density = rho_ref
    rho0_set_pbce = rho_ref
    GxRho_ref = GxRho0
    I_g_rho = 1.0 / (rho_ref * vgrid%g_Earth)
  else
    rho0_int_density = vgrid%Rho0
    rho0_set_pbce = vgrid%Rho0
    GxRho_ref = vgrid%g_Earth * rho_ref
    I_g_rho = 1.0 / (vgrid%Rho0 * vgrid%g_Earth)
  endif

  if (CS%do_MassWt_diag) then
    MassWt_u(:,:,:) = 0.0 ; MassWt_v(:,:,:) = 0.0
  endif


  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
    e(i,j,nz+1) = -bathyT(i,j)
  enddo

  ! The following two if-blocks are used to recover old answers for self-attraction and loading
  ! (SAL) and tides only. The old algorithm moves interface heights before density calculations,
  ! and therefore is incorrect without SSH_IN_EOS_PRESSURE_FOR_PGF=True (added in August 2024).
  ! See the code right after Pa calculation loop for the new algorithm.

  ! Calculate and add SAL geopotential anomaly to interface height (old answers)
  if (CS%calculate_SAL .and. CS%tides_answer_date<=20250131) then

    if (CS%tides_answer_date>20230630) then ! answers_date between [20230701, 20250131]
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        e(i,j,nz+1) = e(i,j,nz+1) - e_sal(i,j)
      enddo
    endif

  endif

  ! Calculate and add tidal geopotential anomaly to interface height (old answers)
  if (CS%tides .and. CS%tides_answer_date<=20250131) then

    if (CS%tides_answer_date>20230630) then ! answers_date between [20230701, 20250131]
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        e(i,j,nz+1) = e(i,j,nz+1) - (e_tidal_eq(i,j) + e_tidal_sal(i,j))
      enddo
    else  ! answers_date before 20230701
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        e(i,j,nz+1) = e(i,j,nz+1) - e_sal_and_tide(i,j)
      enddo
    endif

  endif

  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2))
    do k=nz,1,-1
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        e(i,j,K) = e(i,j,K+1) + h(i,j,k)*vgrid%H_to_Z
      enddo
    enddo
  enddo

  if (use_EOS) then
    if (nkmb>0) then
      ! With a bulk mixed layer, replace the T & S of any layers that are lighter than the buffer
      ! layer with the properties of the buffer layer.  These layers will be massless anyway, and
      ! it avoids any formal calculations with hydrostatically unstable profiles.
      call tv_tmp_a%T_a%allocView(T_tmp, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),nz])
      call tv_tmp_a%S_a%allocView(S_tmp, lb=[h_a%lb(1),h_a%lb(2),1], ub=[h_a%ub(1),h_a%ub(2),nz])
      T_use => T_tmp ; S_use => S_tmp
      tv_tmp_a%eqn_of_state => tv_a%eqn_of_state

      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        p_ref(i) = tv_a%P_Ref ; enddo
      !$OMP parallel do default(shared) private(Rho_cv_BL)
      do j=Jsq,Jeq+1
        do concurrent (k=bxHbuf%idxS(3):bxHbuf%idxE(3), i=bxHbuf%idxS(1):bxHbuf%idxE(1))
          T_use(i,j,k) = T(i,j,k) ; S_use(i,j,k) = S(i,j,k)
        enddo
        call calculate_density(T(:,j,nkmb), S(:,j,nkmb), p_ref, Rho_cv_BL(:), &
                               tv_a%eqn_of_state, EOSdom)

        do concurrent (k=bxHisop%idxS(3):bxHisop%idxE(3), i=bxHisop%idxS(1):bxHisop%idxE(1))
          if (Rlay(k) < Rho_cv_BL(i)) then
            T_use(i,j,k) = T(i,j,nkmb) ; S_use(i,j,k) = S(i,j,nkmb)
          else
            T_use(i,j,k) = T(i,j,k) ; S_use(i,j,k) = S(i,j,k)
          endif
        enddo
      enddo
    else
      T_use => T ; S_use => S
      tv_use => tv_a
    endif
  endif

  ! T_t, T_b, S_t and S_b were set by PressureForce_FV_pre when use_ALE and CS%Recon_Scheme is 1, 2 or 3.
  if (CS%reset_intxpa_integral .and. .not.(use_ALE .and. ((CS%Recon_Scheme == 1) .or. &
      (CS%Recon_Scheme == 2) .or. (CS%Recon_Scheme == 3)))) then
    do concurrent (k=bxHface%idxS(3):bxHface%idxE(3), j=bxHface%idxS(2):bxHface%idxE(2), &
                   i=bxHface%idxS(1):bxHface%idxE(1))
      T_b(i,j,k) = T(i,j,k) ; S_b(i,j,k) = S(i,j,k)
    enddo
  endif


  ! Set the surface boundary conditions on pressure anomaly and its horizontal
  ! integrals, assuming that the surface pressure anomaly varies linearly
  ! in x and y.
  if (use_p_atm) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      pa(i,j,1) = GxRho_ref * (e(i,j,1) - Z_ref) + p_atm(i,j)
    enddo
  else
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      pa(i,j,1) = GxRho_ref * (e(i,j,1) - Z_ref)
    enddo
  endif

  if (use_EOS) then
    if (CS%use_SSH_in_Z0p .and. use_p_atm) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        Z_0p(i,j) = e(i,j,1) + p_atm(i,j) * I_g_rho
      enddo
    elseif (CS%use_SSH_in_Z0p) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        Z_0p(i,j) = e(i,j,1)
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        Z_0p(i,j) = meanSL(i,j)
      enddo
    endif
  endif

  ! Calculate 4 integrals through the layer that are required in the
  ! subsequent calculation.

  if (use_EOS) then

    ! The following routine computes the integrals that are needed to
    ! calculate the pressure gradient force. Linear profiles for T and S are
    ! assumed when regridding is activated. Otherwise, the previous version
    ! is used, whereby densities within each layer are constant no matter
    ! where the layers are located.
    call e_top_a%alloc(lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)], source=e(:,:,1))
    call bxHblk%safe_alloc(ndims=3) ; call bxQblk%safe_alloc(ndims=3) ; call bxHfaceBlk%safe_alloc(ndims=3)
    call bxUblk%safe_alloc(ndims=3) ; call bxVblk%safe_alloc(ndims=3)
    do kstart=1,nz,nkblock
      kend = min(kstart+nkblock-1, nz)
      call bxHblk%set(idxS=[bxH0%idxS(1),bxH0%idxS(2),kstart], idxE=[bxH0%idxE(1),bxH0%idxE(2),kend])
      call bxQblk%set(idxS=[bxQ0%idxS(1),bxQ0%idxS(2),kstart], idxE=[bxQ0%idxE(1),bxQ0%idxE(2),kend])
      call bxUblk%set(idxS=[bxU0%idxS(1),bxU0%idxS(2),kstart], idxE=[bxU0%idxE(1),bxU0%idxE(2),kend])
      call bxVblk%set(idxS=[bxV0%idxS(1),bxV0%idxS(2),kstart], idxE=[bxV0%idxE(1),bxV0%idxE(2),kend])
      call bxHfaceBlk%set(idxS=[bxHface%idxS(1),bxHface%idxS(2),kstart], &
                          idxE=[bxHface%idxE(1),bxHface%idxE(2),kend])
      if ( use_ALE .and. CS%Recon_Scheme > 0 ) then
        if ( CS%Recon_Scheme == 1 .or. CS%Recon_Scheme == 3 ) then
          call int_density_dz_generic_plm(bxHblk, bxQblk, bxUblk, bxVblk, bxHfaceBlk, tv_a, T_t_a, T_b_a, S_t_a, &
                                          S_b_a, e_a, rho_ref, rho0_int_density, vgrid%g_Earth, dz_neglect, &
                                          Gcore%bathyT, tv_a%eqn_of_state, CS%use_stanley_pgf, dpa_a, intz_dpa_a, &
                                          intx_dpa_a, inty_dpa_a, MassWghtInterp=CS%MassWghtInterp, &
                                          use_inaccurate_form=CS%use_inaccurate_pgf_rho_anom, Z_0p_a=Z_0p_a, &
                                          MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, h_nv=dz_nonvanished)
        elseif ( CS%Recon_Scheme == 2 ) then
          call int_density_dz_generic_ppm(bxHblk, bxQblk, bxHfaceBlk, tv_a, T_t_a, T_b_a, S_t_a, S_b_a, e_a, rho_ref, &
                                          rho0_int_density, vgrid%g_Earth, dz_neglect, Gcore%bathyT, &
                                          tv_a%eqn_of_state, CS%use_stanley_pgf, dpa_a, intz_dpa_a, intx_dpa_a, &
                                          inty_dpa_a, MassWghtInterp=CS%MassWghtInterp, Z_0p_a=Z_0p_a, &
                                          MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, h_nv=dz_nonvanished)
        endif
        ! defensive update - not sure if it works
      else
        call int_density_dz_TR(bxHblk, bxQblk, bxUblk, bxVblk, bxHfaceBlk, tv_use%T_a, tv_use%S_a, e_a, rho_ref, &
                               rho0_int_density, vgrid%g_Earth, tv_a%eqn_of_state, dpa_a, intz_dpa_a, intx_dpa_a, &
                               inty_dpa_a, Gcore%bathyT, e_top_a, dz_neglect, CS%MassWghtInterp, Z_0p_a=Z_0p_a, &
                               MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, h_nv=dz_nonvanished)
      endif
      if (vgrid%Z_to_H /= 1.0) then
        do concurrent (k=bxHfaceBlk%idxS(3):bxHfaceBlk%idxE(3), j=bxHfaceBlk%idxS(2):bxHfaceBlk%idxE(2), &
                       i=bxHfaceBlk%idxS(1):bxHfaceBlk%idxE(1))
          intz_dpa(i,j,k) = intz_dpa(i,j,k)*vgrid%Z_to_H
        enddo
      endif
      if (CS%do_MassWt_diag) then
        call diagnose_mass_weight_Z(bxHblk, bxUblk, bxVblk, e_a, Gcore%bathyT, e_top_a, dz_neglect, CS%MassWghtInterp, &
                                    MassWt_u_a, MassWt_v_a, MassWghtInterpVanOnly=CS%MassWghtInterpVanOnly, &
                                    h_nv=CS%h_nonvanished)
      endif
    enddo
    call bxHblk%free() ; call bxQblk%free() ; call bxHfaceBlk%free() ; call bxUblk%free() ; call bxVblk%free()
    call e_top_a%free()
  else
    do k=1,nz
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dz_geo(i,j) = vgrid%g_Earth * vgrid%H_to_Z*h(i,j,k)
        dpa(i,j,k) = (Rlay(k) - rho_ref) * dz_geo(i,j)
        intz_dpa(i,j,k) = 0.5*(Rlay(k) - rho_ref) * dz_geo(i,j)*h(i,j,k)
      enddo
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
        intx_dpa(I,j,k) = 0.5*(Rlay(k) - rho_ref) * (dz_geo(i,j) + dz_geo(i+1,j))
      enddo
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
        inty_dpa(i,J,k) = 0.5*(Rlay(k) - rho_ref) * (dz_geo(i,j) + dz_geo(i,j+1))
      enddo
    enddo
  endif

  ! Set the pressure anomalies at the interfaces.
  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2))
    do k=1,nz
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        pa(i,j,K+1) = pa(i,j,K) + dpa(i,j,k)
      enddo
    enddo
  enddo

  ! Calculate and add SAL geopotential anomaly to interface height (new answers)
  if (CS%calculate_SAL .and. CS%tides_answer_date>20250131) then
    if (CS%sal_use_bpa) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        pbot(i,j) = pa(i,j,nz+1) - GxRho_ref * (e(i,j,nz+1) - Z_ref)
      enddo
      call calc_SAL(bxH0, bxHface, pbot_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        SSH(i,j) = e(i,j,1) - Z_ref
        ! Remove above sea level topography at floodable cells
        SSH(i,j) = SSH(i,j) - max(-bathyT(i,j)-meanSL(i,j), 0.0)
      enddo
      call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
    endif
    if (.not.CS%bq_sal_tides) then ; do concurrent (K=bxHfaceI%idxS(3):bxHfaceI%idxE(3), &
                                                    j=bxHfaceI%idxS(2):bxHfaceI%idxE(2), &
                                                    i=bxHfaceI%idxS(1):bxHfaceI%idxE(1))
        e(i,j,K) = e(i,j,K) - e_sal(i,j)
        pa(i,j,K) = pa(i,j,K) - GxRho_ref * e_sal(i,j)
    enddo ; endif
  endif

  ! Calculate and add tidal geopotential anomaly to interface height (new answers)
  if (CS%tides .and. CS%tides_answer_date>20250131) then
    if (.not.CS%bq_sal_tides) then ; do concurrent (K=bxHfaceI%idxS(3):bxHfaceI%idxE(3), &
                                                    j=bxHfaceI%idxS(2):bxHfaceI%idxE(2), &
                                                    i=bxHfaceI%idxS(1):bxHfaceI%idxE(1))
        e(i,j,K) = e(i,j,K) - (e_tidal_eq(i,j) + e_tidal_sal(i,j))
        pa(i,j,K) = pa(i,j,K) - GxRho_ref * (e_tidal_eq(i,j) + e_tidal_sal(i,j))
    enddo ; endif
  endif

  if (CS%correction_intxpa .or. CS%reset_intxpa_integral) then
    ! Determine surface temperature and salinity for use in the pressure gradient corrections
    if (use_ALE .and. (CS%Recon_Scheme > 0)) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        T_top(i,j) = T_t(i,j,1) ; S_top(i,j) = S_t(i,j,1)
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        T_top(i,j) = T(i,j,1) ; S_top(i,j) = S(i,j,1)
      enddo
    endif
  endif

  if (CS%correction_intxpa) then
    ! TODO needs to be moved to GPU

    ! Determine surface density for use in the pressure gradient corrections
    !$OMP parallel do default(shared) private(p_surf_EOS)
    do j=Jsq,Jeq+1
      ! P_surf_EOS here is consistent with the pressure that is used in the int_density_dz routines.
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        p_surf_EOS(i) = -GxRho0*(e(i,j,1) - Z_0p(i,j)) ; enddo
      call calculate_density(T_top(:,j), S_top(:,j), p_surf_EOS, rho_top(:,j), &
                             tv_a%eqn_of_state, EOSdom, rho_ref=rho_ref)
    enddo

    if (CS%debug) then
      call hchksum(rho_top, "intx_pa rho_top", HI, haloshift=1, unscale=R_to_kg_m3)
      call hchksum(e(:,:,1), "intx_pa e(1)", HI, haloshift=1, unscale=Z_to_m)
      call hchksum(pa(:,:,1), "intx_pa pa(1)", HI, haloshift=1, unscale=RL2_T2_to_Pa)
    endif

    ! This version attempts to correct for hydrostatic variations in surface pressure under ice.
    !$OMP parallel do default(shared) private(dz_geo_sfc)
    do j=js,je ; do I=Isq,Ieq
      intx_pa_cor(I,j) = 0.0
      dz_geo_sfc = vgrid%g_Earth * (e(i+1,j,1)-e(i,j,1))
      if ((dz_geo_sfc * rho_ref - (pa(i+1,j,1)-pa(i,j,1)))*dz_geo_sfc > 0.0) then
        ! The pressure/depth relationship has a positive implied density given by
        !   rho_implied = rho_ref - (pa(i+1,j,1)-pa(i,j,1)) / dz_geo_sfc
        if (-dz_geo_sfc * (pa(i+1,j,1)-pa(i,j,1)) > &
            0.25*((rho_top(i+1,j)+rho_top(i,j))-2.0*rho_ref) * dz_geo_sfc**2) then
          ! The pressure difference is at least half the size of the difference expected by hydrostatic
          ! balance.  This test gets rid of pressure differences that are small, e.g. open ocean.
          ! Use 5 point quadrature to calculate intxpa
          T5(1) = T_top(i,j) ; T5(5) = T_top(i+1,j)
          S5(1) = S_top(i,j) ; S5(5) = S_top(i+1,j)
          pa5(1) = pa(i,j,1) ; pa5(5) = pa(i+1,j,1)
          ! Pressure input to density EOS is consistent with the pressure used in the int_density_dz routines.
          p5(1) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p5(5) = -GxRho0*(e(i+1,j,1) - Z_0p(i,j))
          do m=2,4
            wt_R =  0.25*real(m-1)
            T5(m) = T5(1) + (T5(5)-T5(1))*wt_R
            S5(m) = S5(1) + (S5(5)-S5(1))*wt_R
            p5(m) = p5(1) + (p5(5)-p5(1))*wt_R
          enddo !m
          call calculate_density(T5, S5, p5, r5, tv_a%eqn_of_state, rho_ref=rho_ref)

          ! Use a trapezoidal rule integral of the hydrostatic equation to determine the pressure
          ! anomalies at 5 equally spaced points along the interface, and then use Boole's rule
          ! quadrature to find the integrated correction to the integral of pressure along the interface.
          ! The derivation for this expression is shown below in the y-direction version.
          intx_pa_cor(I,j) = C1_90 * (4.75*(r5(5)-r5(1)) + 5.5*(r5(4)-r5(2))) * dz_geo_sfc
          ! Note that (4.75 + 5.5/2) / 90 = 1/12, so this is consistent with the linear result below.
        endif
      endif
      intx_pa(I,j,1) = 0.5*(pa(i,j,1) + pa(i+1,j,1)) + intx_pa_cor(I,j)
    enddo ; enddo
    !$OMP parallel do default(shared) private(dz_geo_sfc)
    do J=Jsq,Jeq ; do i=is,ie
      inty_pa_cor(i,J) = 0.0
      dz_geo_sfc = vgrid%g_Earth * (e(i,j+1,1)-e(i,j,1))
      if ((dz_geo_sfc * rho_ref - (pa(i,j+1,1)-pa(i,j,1)))*dz_geo_sfc > 0.0) then
        ! The pressure/depth relationship has a positive implied density
        if (-dz_geo_sfc * (pa(i,j+1,1)-pa(i,j,1)) > &
            0.25*((rho_top(i,j+1)+rho_top(i,j))-2.0*rho_ref) * dz_geo_sfc**2) then
          ! The pressure difference is at least half the size of the difference expected by hydrostatic
          ! balance.  This test gets rid of pressure differences that are small, e.g. open ocean.
          ! Use 5 point quadrature to calculate intypa
          T5(1) = T_top(i,j) ; T5(5) = T_top(i,j+1)
          S5(1) = S_top(i,j) ; S5(5) = S_top(i,j+1)
          pa5(1) = pa(i,j,1) ; pa5(5) = pa(i,j+1,1)
          ! Pressure input to density EOS is consistent with the pressure used in the int_density_dz routines.
          p5(1) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p5(5) = -GxRho0*(e(i,j+1,1) - Z_0p(i,j))

          do m=2,4
            wt_R =  0.25*real(m-1)
            T5(m) = T5(1) + (T5(5)-T5(1))*wt_R
            S5(m) = S5(1) + (S5(5)-S5(1))*wt_R
            p5(m) = p5(1) + (p5(5)-p5(1))*wt_R
          enddo !m
          call calculate_density(T5, S5, p5, r5, tv_a%eqn_of_state, rho_ref=rho_ref)

          ! Use a trapezoidal rule integral of the hydrostatic equation to determine the pressure
          ! anomalies at 5 equally spaced points along the interface, and then use Boole's rule
          ! quadrature to find the integrated correction to the integral of pressure along the interface.
          inty_pa_cor(i,J) = C1_90 * (4.75*(r5(5)-r5(1)) + 5.5*(r5(4)-r5(2))) * dz_geo_sfc

          ! The derivation of this correction follows:

          ! Make pressure curvature a difference from the linear fit of pressure between the two points
          ! (which is equivalent to taking 4 trapezoidal rule integrals of the hydrostatic equation on
          ! sub-segments), with a constant slope that is chosen so that the pressure anomalies at the
          ! two ends of the segment agree with their known values.
          ! d_geo_8 = 0.125*dz_geo_sfc
          ! dpa_subseg = 0.25*(pa5(5)-pa5(1)) + &
          !              0.25*d_geo_8 * ((r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3)))
          ! do m=2,4
          !   pa5(m) = pa5(m-1) + dpa_subseg - d_geo_8*(r5(m)+r5(m-1)))
          ! enddo

          ! Explicitly finding expressions for the incremental pressures from the recursion relation above:
          ! pa5(2) = 0.25*(3.*pa5(1) + pa5(5)) + 0.25*d_geo_8 * ( (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) + r5(3)) )
          ! ! pa5(3) = 0.5*(pa5(1) + pa5(5)) + 0.25*d_geo_8 * &
          ! !   ( (r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3)) + &
          ! !     (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) + r5(3)) - 4.*(r5(3)+r5(2)) )
          ! pa5(3) = 0.5*(pa5(1) + pa5(5)) + d_geo_8 * (0.5*(r5(5)-r5(1)) + (r5(4)-r5(2)) )
          ! ! pa5(4) = 0.25*(pa5(1) + 3.0*pa5(5)) + 0.25*d_geo_8 * &
          ! !   (2.0*(r5(5)-r5(1)) + 4.0*(r5(4)-r5(2)) + (r5(5)+r5(1)) + &
          ! !    2.0*(r5(4)+r5(2)) + 2.0*r5(3) - 4.*(r5(4)+r5(3)))
          ! pa5(4) = 0.25*(pa5(1) + 3.0*pa5(5)) + 0.25*d_geo_8 * ( (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) - r5(3)) )
          ! ! pa5(5) = pa5(5) + 0.25*d_geo_8 * &
          ! !     ( (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) - r5(3)) + &
          ! !      ((r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3))) - 4.*(r5(5)+r5(4)) )
          ! pa5(5) = pa5(5)  ! As it should.

          ! From these:
          ! pa5(2) + pa5(4) = (pa5(1) + pa5(5)) + 0.25*d_geo_8 * &
          !     ( (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) + r5(3)) + (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) - r5(3))
          ! pa5(2) + pa5(4) = (pa5(1) + pa5(5)) + d_geo_8 * ( (r5(5)-r5(1)) + (r5(4)-r5(2)) )

          ! Get the correction from the difference between the 5-point quadrature integral of pa5 and
          ! its trapezoidal rule integral as:
          ! inty_pa_cor(i,J) = C1_90*(7.0*(pa5(1)+pa5(5)) + 32.0*(pa5(2)+pa5(4)) + 12.0*pa5(3)) - 0.5*(pa5(1)+pa5(5)))
          ! inty_pa_cor(i,J) = C1_90*((32.0*(pa5(2)+pa5(4)) + 12.0*pa5(3)) - 38.0*(pa5(1)+pa5(5)))
          ! inty_pa_cor(i,J) = C1_90*d_geo_8 * ((32.0*( (r5(5)-r5(1)) + (r5(4)-r5(2)) ) + &
          !                                      (6.*(r5(5)-r5(1)) + 12.0*(r5(4)-r5(2)) ))
          ! inty_pa_cor(i,J) = C1_90*d_geo_8 * ( 38.0*(r5(5)-r5(1)) + 44.0*(r5(4)-r5(2)) )
        endif
      endif
      inty_pa(i,J,1) = 0.5*(pa(i,j,1) + pa(i,j+1,1)) + inty_pa_cor(i,J)
    enddo ; enddo

    if (CS%debug) then
      call uvchksum("int[xy]_pa_cor", intx_pa_cor, inty_pa_cor, HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=RL2_T2_to_Pa)
      call uvchksum("int[xy]_pa(1)", intx_pa(:,:,1), inty_pa(:,:,1), HI, haloshift=0, &
                    symmetric=symmetric, scalar_pair=.true., unscale=RL2_T2_to_Pa)
    endif

    ! TODO until moved to GPU
  else
    ! Set the surface boundary conditions on the horizontally integrated pressure anomaly,
    ! assuming that the surface pressure anomaly varies linearly in x and y.
    ! If there is an ice-shelf or icebergs, this linear variation would need to be applied
    ! to an interior interface.
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      intx_pa(I,j,1) = 0.5*(pa(i,j,1) + pa(i+1,j,1))
    enddo
    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      inty_pa(i,J,1) = 0.5*(pa(i,j,1) + pa(i,j+1,1))
    enddo
  endif

  do concurrent (j=bxH0%idxS(2):bxH0%idxE(2))
    do k=1,nz
      do concurrent (I=bxQ0%idxS(1):bxQ0%idxE(1))
        intx_pa(I,j,K+1) = intx_pa(I,j,K) + intx_dpa(I,j,k)
      enddo
    enddo
  enddo
  do concurrent (J=bxQ0%idxS(2):bxQ0%idxE(2))
    do k=1,nz
      do concurrent (i=bxH0%idxS(1):bxH0%idxE(1))
        inty_pa(i,J,K+1) = inty_pa(i,J,K) + inty_dpa(i,J,k)
      enddo
    enddo
  enddo

  if (CS%reset_intxpa_integral) then
    ! Having stored the pressure gradient info, we can work out where the first nonvanished layers is
    ! reset intxpa there, then adjust intxpa throughout the water column.

    ! TODO temporarily move back to CPU

    ! Zero out the 2-d arrays that will be set from various reference interfaces.
    T_int_W(:,:) = 0.0 ; S_int_W(:,:) = 0.0 ; p_int_W(:,:) = 0.0
    T_int_E(:,:) = 0.0 ; S_int_E(:,:) = 0.0 ; p_int_E(:,:) = 0.0
    intx_pa_nonlin(:,:) = 0.0 ; dgeo_x(:,:) = 0.0 ; intx_pa_cor_ri(:,:) = 0.0
    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      seek_x_cor(I,j) = (mask2dCu(I,j) > 0.)
      delta_z_x(I,j)  = 0.0
    enddo

    do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      if (seek_x_cor(I,j)) then
      if ((e(i+1,j,2) <= e(i,j,1)) .and. (e(i,j,2) <= e(i+1,j,1))) then
        ! This is a typical case in the open ocean, so use the topmost interface.
        T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
        S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
        p_int_W(I,j) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
        p_int_E(I,j) = -GxRho0*(e(i+1,j,1) - Z_0p(i,j))
        intx_pa_nonlin(I,j) = intx_pa(I,j,1) - 0.5*(pa(i,j,1) + pa(i+1,j,1))
        dgeo_x(I,j) = vgrid%g_Earth * (e(i+1,j,1)-e(i,j,1))
        seek_x_cor(I,j) = .false.
      endif
    endif ; enddo

    do k=1,nz
      do_more_k = .false.
      do j=js,je ; do I=Isq,Ieq ; if (seek_x_cor(I,j)) then
        ! Find the topmost layer for which both sides are nonvanished and mass-weighting is not
        ! activated in the subgrid interpolation.
        if (((h(i,j,k) > CS%h_nonvanished) .and. (h(i+1,j,k) > CS%h_nonvanished)) .and. &
            (max(0., e(i+1,j,K+1)-e(i,j,1), e(i,j,K+1)-e(i+1,j,1)) <= 0.0)) then
          ! Store properties at the bottom of this cell to get a "good estimate" for intxpa at
          ! the interface below this cell (it might have quadratic pressure dependence if sloped)
          T_int_W(I,j) = T_b(i,j,k) ; T_int_E(I,j) = T_b(i+1,j,k)
          S_int_W(I,j) = S_b(i,j,k) ; S_int_E(I,j) = S_b(i+1,j,k)
          ! These pressures are only used for the equation of state, and are only a function of
          ! height, consistent with the expressions in the int_density_dz routines.
          p_int_W(I,j) = -GxRho0*(e(i,j,K+1) - Z_0p(i,j))
          p_int_E(I,j) = -GxRho0*(e(i+1,j,K+1) - Z_0p(i,j))

          intx_pa_nonlin(I,j) = intx_pa(I,j,K+1) - 0.5*(pa(i,j,K+1) + pa(i+1,j,K+1))
          dgeo_x(I,j) = vgrid%g_Earth * (e(i+1,j,K+1)-e(i,j,K+1))
          seek_x_cor(I,j) = .false.
        else
          do_more_k = .true.
        endif
      endif ; enddo ; enddo
      if (.not.do_more_k) exit  ! All reference interfaces have been found, so stop working downward.
    enddo

    if (do_more_k) then
      if (CS%reset_intxpa_flattest) then
      ! There are still points where a correction is needed, so use flattest interface
        do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1)) DO_LOCALITY(local(k))
          if (seek_x_cor(I,j)) then
          ! choose top layer first
          T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
          S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
          p_int_W(I,j) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p_int_E(I,j) = -GxRho0*(e(i+1,j,1) - Z_0p(i,j))
          intx_pa_nonlin(I,j) = intx_pa(I,j,1) - 0.5*(pa(i,j,1) + pa(i+1,j,1))
          dgeo_x(I,j) = vgrid%g_Earth * (e(i+1,j,1)-e(i,j,1))
          delta_z_x(I,j) = abs(e(i+1,j,1)-e(i,j,1))
          do k=1,nz
            if (abs(e(i+1,j,k+1)-e(i,j,k+1)) < delta_z_x(I,j)) then
              ! bottom of layer is less sloped than top. Use this layer
              delta_z_x(I,j) = abs(e(i+1,j,k+1)-e(i,j,k+1))
              T_int_W(I,j) = T_b(i,j,k) ; T_int_E(I,j) = T_b(i+1,j,k)
              S_int_W(I,j) = S_b(i,j,k) ; S_int_E(I,j) = S_b(i+1,j,k)
              p_int_W(I,j) = -GxRho0*(e(i,j,K+1) - Z_0p(i,j))
              p_int_E(I,j) = -GxRho0*(e(i+1,j,K+1) - Z_0p(i,j))
              intx_pa_nonlin(I,j) = intx_pa(I,j,K+1) - 0.5*(pa(i,j,K+1) + pa(i+1,j,K+1))
              dgeo_x(I,j) = vgrid%g_Earth * (e(i+1,j,K+1)-e(i,j,K+1))
            endif
          enddo
          seek_x_cor(I,j) = .false.
        endif ; enddo
      else
        ! There are still points where a correction is needed, so use the top interface for lack of a better idea?
        do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
          if (seek_x_cor(I,j)) then
          T_int_W(I,j) = T_top(i,j) ; T_int_E(I,j) = T_top(i+1,j)
          S_int_W(I,j) = S_top(i,j) ; S_int_E(I,j) = S_top(i+1,j)
          p_int_W(I,j) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p_int_E(I,j) = -GxRho0*(e(i+1,j,1) - Z_0p(i,j))
          intx_pa_nonlin(I,j) = intx_pa(I,j,1) - 0.5*(pa(i,j,1) + pa(i+1,j,1))
          dgeo_x(I,j) = vgrid%g_Earth * (e(i+1,j,1)-e(i,j,1))
          seek_x_cor(I,j) = .false.
        endif ; enddo
      endif
    endif

    do j=js,je
      do I=Isq,Ieq
        ! This expression assumes that temperature and salinity vary linearly with hieght
        ! between the corners of the reference interfaces found above to get a correction to
        ! intx_pa that takes nonlinearities in the equation of state into account.
        ! It is derived from a 5 point quadrature estimate of the integral with a large-scale
        ! linear correction so that the pressures and heights match at the end-points.  It turns
        ! out that this linear correction cancels out the mid-point density anomaly.
        ! This can be used without masking because dgeo_x and intx_pa_nonlin are 0 over land.
        T5(1) = T_Int_W(I,j) ; S5(1) = S_Int_W(I,j) ; p5(1) = p_Int_W(I,j)
        T5(5) = T_Int_E(I,j) ; S5(5) = S_Int_E(I,j) ; p5(5) = p_Int_E(I,j)
        T5(2) = 0.25*(3.0*T5(1) + T5(5)) ; T5(4) = 0.25*(3.0*T5(5) + T5(1)) ; T5(3) = 0.5*(T5(5) + T5(1))
        S5(2) = 0.25*(3.0*S5(1) + S5(5)) ; S5(4) = 0.25*(3.0*S5(5) + S5(1)) ; S5(3) = 0.5*(S5(5) + S5(1))
        p5(2) = 0.25*(3.0*p5(1) + p5(5)) ; p5(4) = 0.25*(3.0*p5(5) + p5(1)) ; p5(3) = 0.5*(p5(5) + p5(1))
        call calculate_density(T5, S5, p5, r5, tv_a%eqn_of_state, rho_ref=rho_ref)

        ! Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        intx_pa_cor_ri(I,j) = C1_90 * (4.75*(r5(5)-r5(1)) + 5.5*(r5(4)-r5(2))) * dgeo_x(I,j) - &
                              intx_pa_nonlin(I,j)
      enddo
    enddo

    ! Repeat the calculations above for v-velocity points.
    T_int_S(:,:) = 0.0 ; S_int_S(:,:) = 0.0 ; p_int_S(:,:) = 0.0
    T_int_N(:,:) = 0.0 ; S_int_N(:,:) = 0.0 ; p_int_N(:,:) = 0.0
    inty_pa_nonlin(:,:) = 0.0 ; dgeo_y(:,:) = 0.0 ; inty_pa_cor_ri(:,:) = 0.0
    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      seek_y_cor(i,J) = (mask2dCv(i,J) > 0.)
      delta_z_y(i,J)  = 0.0
    enddo

    do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      if (seek_y_cor(i,J)) then
      if ((e(i,j+1,2) <= e(i,j,1)) .and. (e(i,j,2) <= e(i,j+1,1))) then
        ! This is a typical case in the open ocean, so use the topmost interface.
        T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
        S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
        p_int_S(i,J) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
        p_int_N(i,J) = -GxRho0*(e(i,j+1,1) - Z_0p(i,j))
        inty_pa_nonlin(i,J) = inty_pa(i,J,1) - 0.5*(pa(i,j,1) + pa(i,j+1,1))
        dgeo_y(i,J) = vgrid%g_Earth * (e(i,j+1,1)-e(i,j,1))
        seek_y_cor(i,J) = .false.
      endif
    endif ; enddo

    do k=1,nz
      do_more_k = .false.
      do J=Jsq,Jeq ; do i=is,ie ; if (seek_y_cor(i,J)) then
        ! Find the topmost layer for which both sides are nonvanished and mass-weighting is not
        ! activated in the subgrid interpolation.
        if (((h(i,j,k) > CS%h_nonvanished) .and. (h(i,j+1,k) > CS%h_nonvanished)) .and. &
            (max(0., e(i,j+1,K+1)-e(i,j,1), e(i,j,K+1)-e(i,j+1,1)) <= 0.0)) then
          ! Store properties at the bottom of this cell to get a "good estimate" for intypa at
          ! the interface below this cell (it might have quadratic pressure dependence if sloped)
          T_int_S(i,J) = T_b(i,j,k) ; T_int_N(i,J) = T_b(i,j+1,k)
          S_int_S(i,J) = S_b(i,j,k) ; S_int_N(i,J) = S_b(i,j+1,k)
          ! These pressures are only used for the equation of state, and are only a function of
          ! height, consistent with the expressions in the int_density_dz routines.
          p_int_S(i,J) = -GxRho0*(e(i,j,K+1) - Z_0p(i,j))
          p_int_N(i,J) = -GxRho0*(e(i,j+1,K+1) - Z_0p(i,j))
          inty_pa_nonlin(i,J) = inty_pa(i,J,K+1) - 0.5*(pa(i,j,K+1) + pa(i,j+1,K+1))
          dgeo_y(i,J) = vgrid%g_Earth * (e(i,j+1,K+1)-e(i,j,K+1))
          seek_y_cor(i,J) = .false.
        else
          do_more_k = .true.
        endif
      endif ; enddo ; enddo
      if (.not.do_more_k) exit  ! All reference interfaces have been found, so stop working downward.
    enddo

    if (do_more_k) then
      if (CS%reset_intxpa_flattest) then
        ! There are still points where a correction is needed, so use flattest interface.
        do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1)) DO_LOCALITY(local(k))
          if (seek_y_cor(i,J)) then
          ! choose top interface first
          T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
          S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
          p_int_S(i,J) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p_int_N(i,J) = -GxRho0*(e(i,j+1,1) - Z_0p(i,j))
          inty_pa_nonlin(i,J) = inty_pa(i,J,1) - 0.5*(pa(i,j,1) + pa(i,j+1,1))
          dgeo_y(i,J) = vgrid%g_Earth * (e(i,j+1,1)-e(i,j,1))
          delta_z_y(i,J) = abs(e(i,j+1,1)-e(i,j,1))
          do k=1,nz
            if (abs(e(i,j+1,k+1)-e(i,j,k+1)) < delta_z_y(i,J)) then
              ! bottom of layer is less sloped than top. Use this layer
              delta_z_y(i,J) = abs(e(i,j+1,k+1)-e(i,j,k+1))
              T_int_S(i,J) = T_b(i,j,k) ; T_int_N(i,J) = T_b(i,j+1,k)
              S_int_S(i,J) = S_b(i,j,k) ; S_int_N(i,J) = S_b(i,j+1,k)
              p_int_S(i,J) = -GxRho0*(e(i,j,k+1) - Z_0p(i,j))
              p_int_N(i,J) = -GxRho0*(e(i,j+1,k+1) - Z_0p(i,j))
              inty_pa_nonlin(i,J) = inty_pa(i,J,k+1) - 0.5*(pa(i,j,k+1) + pa(i,j+1,k+1))
              dgeo_y(i,J) = vgrid%g_Earth * (e(i,j+1,k+1)-e(i,j,k+1))
            endif
          enddo
          seek_y_cor(i,J) = .false.
        endif ; enddo
      else
        ! There are still points where a correction is needed, so use the top interface for lack of a better idea?
        do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
          if (seek_y_cor(i,J)) then
          T_int_S(i,J) = T_top(i,j) ; T_int_N(i,J) = T_top(i,j+1)
          S_int_S(i,J) = S_top(i,j) ; S_int_N(i,J) = S_top(i,j+1)
          p_int_S(i,J) = -GxRho0*(e(i,j,1) - Z_0p(i,j))
          p_int_N(i,J) = -GxRho0*(e(i,j+1,1) - Z_0p(i,j))
          inty_pa_nonlin(i,J) = inty_pa(i,J,1) - 0.5*(pa(i,j,1) + pa(i,j+1,1))
          dgeo_y(i,J) = vgrid%g_Earth * (e(i,j+1,1)-e(i,j,1))
          seek_y_cor(i,J) = .false.
        endif ; enddo
      endif
    endif

    do J=Jsq,Jeq
      do i=is,ie
        ! This expression assumes that temperature and salinity vary linearly with hieght
        ! between the corners of the reference interfaces found above to get a correction to
        ! intx_pa that takes nonlinearities in the equation of state into account.
        ! It is derived from a 5 point quadrature estimate of the integral with a large-scale
        ! linear correction so that the pressures and heights match at the end-points.  It turns
        ! out that this linear correction cancels out the mid-point density anomaly.
        ! This can be used without masking because dgeo_y and inty_pa_nonlin are 0 over land.
        T5(1) = T_Int_S(i,J) ; S5(1) = S_Int_S(i,J) ; p5(1) = p_Int_S(i,J)
        T5(5) = T_Int_N(i,J) ; S5(5) = S_Int_N(i,J) ; p5(5) = p_Int_N(i,J)
        T5(2) = 0.25*(3.0*T5(1) + T5(5)) ; T5(4) = 0.25*(3.0*T5(5) + T5(1)) ; T5(3) = 0.5*(T5(5) + T5(1))
        S5(2) = 0.25*(3.0*S5(1) + S5(5)) ; S5(4) = 0.25*(3.0*S5(5) + S5(1)) ; S5(3) = 0.5*(S5(5) + S5(1))
        p5(2) = 0.25*(3.0*p5(1) + p5(5)) ; p5(4) = 0.25*(3.0*p5(5) + p5(1)) ; p5(3) = 0.5*(p5(5) + p5(1))
        call calculate_density(T5, S5, p5, r5, tv_a%eqn_of_state, rho_ref=rho_ref)

        ! Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        inty_pa_cor_ri(i,J) = C1_90 * (4.75*(r5(5)-r5(1)) + 5.5*(r5(4)-r5(2))) * dgeo_y(i,J) - &
                              inty_pa_nonlin(i,J)
      enddo
    enddo

    ! Correct intx_pa and inty_pa at each interface using vertically constant corrections.
    do concurrent (K=bxUintf%idxS(3):bxUintf%idxE(3), j=bxUintf%idxS(2):bxUintf%idxE(2), &
                   I=bxUintf%idxS(1):bxUintf%idxE(1))
      intx_pa(I,j,K) = intx_pa(I,j,K) + intx_pa_cor_ri(I,j)
    enddo

    do concurrent (K=bxVintf%idxS(3):bxVintf%idxE(3), J=bxVintf%idxS(2):bxVintf%idxE(2), &
                   i=bxVintf%idxS(1):bxVintf%idxE(1))
      inty_pa(i,J,K) = inty_pa(i,J,K) + inty_pa_cor_ri(i,J)
    enddo

    ! TODO temporarily move back to CPU
  endif ! intx_pa and inty_pa have now been reset to reflect the properties of an unimpeded interface.

  ! NOTE: None of these `enter data` statements should be here.  They are only
  !   temporarily being used to set up the data regions below.
  ! Eventually, they should be set up *outside* of the function.


  ! NOTE: e_sal condition could be sharpened, but this is close enough.


  do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
    PFu(I,j,k) = (((pa(i,j,K)*h(i,j,k) + intz_dpa(i,j,k)) - &
                   (pa(i+1,j,K)*h(i+1,j,k) + intz_dpa(i+1,j,k))) + &
                  ((h(i+1,j,k) - h(i,j,k)) * intx_pa(I,j,K) - &
                   (e(i+1,j,K+1) - e(i,j,K+1)) * intx_dpa(I,j,k) * vgrid%Z_to_H)) * &
                 ((2.0*I_Rho0*IdxCu(I,j)) / &
                  ((h(i,j,k) + h(i+1,j,k)) + h_neglect))
  enddo

  ! Compute pressure gradient in y direction
  do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
    PFv(i,J,k) = (((pa(i,j,K)*h(i,j,k) + intz_dpa(i,j,k)) - &
                   (pa(i,j+1,K)*h(i,j+1,k) + intz_dpa(i,j+1,k))) + &
                  ((h(i,j+1,k) - h(i,j,k)) * inty_pa(i,J,K) - &
                   (e(i,j+1,K+1) - e(i,j,K+1)) * inty_dpa(i,J,k) * vgrid%Z_to_H)) * &
                 ((2.0*I_Rho0*IdyCv(i,J)) / &
                  ((h(i,j,k) + h(i,j+1,k)) + h_neglect))
  enddo


  if (CS%tides_answer_date>20230630 .and. CS%bq_sal_tides) then
    ! Calculate SAL geopotential anomaly and add its gradient to pressure
    ! gradient force
    if (CS%calculate_SAL) then
      do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
          PFu(I,j,k) = PFu(I,j,k) + (e_sal(i+1,j) - e_sal(i,j)) * vgrid%g_Earth * IdxCu(I,j)
      enddo
      do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
          PFv(i,J,k) = PFv(i,J,k) + (e_sal(i,j+1) - e_sal(i,j)) * vgrid%g_Earth * IdyCv(i,J)
      enddo
    endif

    ! Calculate tidal geopotential anomaly and add its gradient to pressure
    ! gradient force
    if (CS%tides) then
      do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
          PFu(I,j,k) = PFu(I,j,k) + ((e_tidal_eq(i+1,j) + e_tidal_sal(i+1,j)) &
              - (e_tidal_eq(i,j) + e_tidal_sal(i,j))) * vgrid%g_Earth * IdxCu(I,j)
      enddo
      do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
          PFv(i,J,k) = PFv(i,J,k) + ((e_tidal_eq(i,j+1) + e_tidal_sal(i,j+1)) &
              - (e_tidal_eq(i,j) + e_tidal_sal(i,j))) * vgrid%g_Earth * IdyCv(i,J)
      enddo
    endif
  endif

  if (CS%GFS_scale < 1.0) then
    ! Adjust the Montgomery potential to make this a reduced gravity model.

    if (use_EOS) then

      if (use_p_atm) then
        call calculate_density(T_use(:,:,1), S_use(:,:,1), p_atm, rho_in_situ, &
                               tv_a%eqn_of_state, EOSdom2d)
      else

        do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
          p0(i,j) = 0.
        enddo

        call calculate_density(T_use(:,:,1), S_use(:,:,1), p0, rho_in_situ, &
                               tv_a%eqn_of_state, EOSdom2d)
      endif

      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dM(i,j) = (CS%GFS_scale - 1.0) * (G_Rho0 * rho_in_situ(i,j)) * (e(i,j,1) - Z_ref)
      enddo

    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dM(i,j) = (CS%GFS_scale - 1.0) * (G_Rho0 * Rlay(1)) * (e(i,j,1) - Z_ref)
      enddo
    endif

    do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
      PFu(I,j,k) = PFu(I,j,k) - (dM(i+1,j) - dM(i,j)) * IdxCu(I,j)
    enddo
    do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
      PFv(i,J,k) = PFv(i,J,k) - (dM(i,j+1) - dM(i,j)) * IdyCv(i,J)
    enddo

  endif

  if (pbce_a%associated()) then
    call set_pbce_Bouss(bxH0, bxQ0, bxHface, e_a, tv_use, Gcore, vgrid, rho0_set_pbce, CS%GFS_scale, pbce_a, &
                        rho_star_a, nkblock=nkblock)
  endif




  if (eta_a%associated()) then
    ! eta is the sea surface height relative to a time-invariant geoid, for comparison with
    ! what is used for eta in btstep.  See how e was calculated about 200 lines above.
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      eta(i,j) = e(i,j,1)*vgrid%Z_to_H
    enddo

    if (CS%tides .and. (.not.CS%bq_sal_tides)) then
      if (CS%tides_answer_date>20230630) then
        do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
          eta(i,j) = eta(i,j) + (e_tidal_eq(i,j)+e_tidal_sal(i,j))*vgrid%Z_to_H
        enddo
      else
        do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
          eta(i,j) = eta(i,j) + e_sal_and_tide(i,j)*vgrid%Z_to_H
        enddo
      endif
    endif

    if (CS%calculate_SAL .and. (CS%tides_answer_date>20230630) .and. (.not.CS%bq_sal_tides)) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = eta(i,j) + e_sal(i,j)*vgrid%Z_to_H
      enddo
    endif
  endif


  if (CS%use_stanley_pgf) then
    ! Calculated diagnostics related to the Stanley parameterization
    zeros(:) = 0.0
    EOSdom_h(:) = EOS_domain(HI)
    if (CS%do_p_stanley_diag .or. CS%do_rho_pgf_diag .or. CS%do_rho_stanley_pgf_diag) then
      ! Find the pressure at the mid-point of each layer.
      H_to_RL2_T2 = vgrid%g_Earth*vgrid%H_to_RZ
      if (use_p_atm) then
        do concurrent (j=bxH0%idxS(2):bxH0%idxE(2), i=bxH0%idxS(1):bxH0%idxE(1))
          p_stanley(i,j,1) = 0.5*h(i,j,1) * H_to_RL2_T2 + p_atm(i,j)
        enddo
      else
        do concurrent (j=bxH0%idxS(2):bxH0%idxE(2), i=bxH0%idxS(1):bxH0%idxE(1))
          p_stanley(i,j,1) = 0.5*h(i,j,1) * H_to_RL2_T2
        enddo
      endif
      do k=2,nz ; do concurrent (j=bxH0%idxS(2):bxH0%idxE(2), i=bxH0%idxS(1):bxH0%idxE(1))
        p_stanley(i,j,k) = p_stanley(i,j,k-1) + 0.5*(h(i,j,k-1) + h(i,j,k)) * H_to_RL2_T2
      enddo ; enddo
    endif
    if (CS%do_rho_pgf_diag) then
      do k=1,nz ; do j=js,je
        call calculate_density(T(:,j,k), S(:,j,k), p_stanley(:,j,k), zeros, &
                               zeros, zeros, rho_pgf(:,j,k), tv_a%eqn_of_state, EOSdom_h)
      enddo ; enddo
    endif
    if (CS%do_rho_stanley_pgf_diag) then
      do k=1,nz ; do j=js,je
        call calculate_density(T(:,j,k), S(:,j,k), p_stanley(:,j,k), varT(:,j,k), &
                               zeros, zeros, rho_stanley_pgf(:,j,k), tv_a%eqn_of_state, EOSdom_h)
      enddo ; enddo
    endif
  endif

  ! Diagnostics for tidal forcing and SAL height anomaly
  if (CS%do_e_tide_diag) then
    ! To be consistent with old runs, tidal forcing diagnostic also includes total SAL.
    ! New diagnostics are given for each individual field.
    if (CS%tides_answer_date>20230630) then ; do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), &
                                                             i=bxHface%idxS(1):bxHface%idxE(1))
      e_sal_and_tide(i,j) = e_sal(i,j) + e_tidal_eq(i,j) + e_tidal_sal(i,j)
    enddo ; endif
  endif
  if (CS%do_e_sal_diag) e_sal_diag(:,:) = e_sal(:,:)

  ! Diagnostics for tidal forcing and SAL horizontal gradients
  if (CS%calculate_SAL .and. ((AD_a%sal_u_a%associated() .or. AD_a%sal_v_a%associated()))) then
    if (CS%tides) then ; do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      e_sal(i,j) = e_sal(i,j) + e_tidal_sal(i,j)
    enddo ; endif
    if (CS%bq_sal_tides) then
      ! sal_u = ( e(i+1) - e(i) ) * g / dx
      if (AD_a%sal_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                           I=bxU0%idxS(1):bxU0%idxE(1))
        sal_u(I,j,k) = (e_sal(i+1,j) - e_sal(i,j)) * vgrid%g_Earth * IdxCu(I,j)
      enddo ; endif
      if (AD_a%sal_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                           i=bxV0%idxS(1):bxV0%idxE(1))
        sal_v(i,J,k) = (e_sal(i,j+1) - e_sal(i,j)) * vgrid%g_Earth * IdyCv(i,J)
      enddo ; endif
    else
      ! sal_u = ( e(i+1) - e(i) ) * g / dx * (rho(k) / rho0)
      if (AD_a%sal_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                           I=bxU0%idxS(1):bxU0%idxE(1))
        sal_u(I,j,k) = (e_sal(i+1,j) - e_sal(i,j)) * IdxCu(I,j) * I_Rho0 * &
          (2.0 * intx_dpa(I,j,k) * vgrid%Z_to_H / ((h(i,j,k) + h(i+1,j,k)) + h_neglect) + GxRho_ref)
      enddo ; endif
      if (AD_a%sal_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                           i=bxV0%idxS(1):bxV0%idxE(1))
        sal_v(i,J,k) = (e_sal(i,j+1) - e_sal(i,j)) * IdyCv(i,J) * I_Rho0 * &
          (2.0 * inty_dpa(i,J,k) * vgrid%Z_to_H / ((h(i,j,k) + h(i,j+1,k)) + h_neglect) + GxRho_ref)
      enddo ; endif
    endif
  endif

  if (CS%tides .and. ((AD_a%tides_u_a%associated() .or. AD_a%tides_v_a%associated()))) then
    if (CS%bq_sal_tides) then
      ! tides_u = ( e(i+1) - e(i) ) * g / dx
      if (AD_a%tides_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                             I=bxU0%idxS(1):bxU0%idxE(1))
        tides_u(I,j,k) = (e_tidal_eq(i+1,j) - e_tidal_eq(i,j)) * vgrid%g_Earth * IdxCu(I,j)
      enddo ; endif
      if (AD_a%tides_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                             i=bxV0%idxS(1):bxV0%idxE(1))
        tides_v(i,J,k) = (e_tidal_eq(i,j+1) - e_tidal_eq(i,j)) * vgrid%g_Earth * IdyCv(i,J)
      enddo ; endif
    else
      ! tides_u = ( e(i+1) - e(i) ) * g / dx * (rho(k) / rho0)
      if (AD_a%tides_u_a%associated()) then ; do concurrent (k=bxU0%idxS(3):bxU0%idxE(3), j=bxU0%idxS(2):bxU0%idxE(2), &
                                                             I=bxU0%idxS(1):bxU0%idxE(1))
        tides_u(I,j,k) = (e_tidal_eq(i+1,j) - e_tidal_eq(i,j)) * IdxCu(I,j) * I_Rho0 * &
          (2.0 * intx_dpa(I,j,k) * vgrid%Z_to_H / ((h(i,j,k) + h(i+1,j,k)) + h_neglect) + GxRho_ref)
      enddo ; endif
      if (AD_a%tides_v_a%associated()) then ; do concurrent (k=bxV0%idxS(3):bxV0%idxE(3), J=bxV0%idxS(2):bxV0%idxE(2), &
                                                             i=bxV0%idxS(1):bxV0%idxE(1))
        tides_v(i,J,k) = (e_tidal_eq(i,j+1) - e_tidal_eq(i,j)) * IdyCv(i,J) * I_Rho0 * &
          (2.0 * inty_dpa(i,J,k) * vgrid%Z_to_H / ((h(i,j,k) + h(i,j+1,k)) + h_neglect) + GxRho_ref)
      enddo ; endif
    endif
  endif

  call dpa_a%free() ; call intz_dpa_a%free() ; call intx_dpa_a%free() ; call inty_dpa_a%free()
  call e_a%free() ; call Z_0p_a%free() ; call SSH_a%free() ; call pbot_a%free()
  call tv_tmp_a%free()
  call bxHfaceI%free()
end subroutine PressureForce_FV_Bouss_fortran

!> Runs PressureForce_FV_Bouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the PRESSUREFORCE_FV_BOUSS_MODE environment variable.
subroutine PressureForce_FV_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, tv_a, &
                                  PFu_a, PFv_a, Domain, Z_ref, symmetric, turns, RL2_T2_to_Pa, R_to_kg_m3, Z_to_m, &
                                  Gcore, vgrid, CS, sal_opts, SAL_CSp, have_ALE, AD_a, p_atm_a, e_sal_a, e_tidal_eq_a, &
                                  e_tidal_sal_a, e_sal_and_tide_a, e_sal_diag_a, MassWt_u_a, MassWt_v_a, p_stanley_a, &
                                  rho_pgf_a, rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, eta_a)
  type(Box_t),                                intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                                  !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                                  !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                                  !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                                intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                                  !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                                intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                                intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                    !! layers,
                                                                    !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                                intent(in)  :: bxHisop !< h-points beside the faces in the interior
                                                                     !! layers,
                                                                     !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(Box_t),                                intent(in)  :: bxUintf !< u-points at every interface,
                                                                     !! [Isq:Ieq, js:je, ks:ke+1]
  type(Box_t),                                intent(in)  :: bxVintf !< v-points at every interface,
                                                                     !! [is:ie, Jsq:Jeq, ks:ke+1]
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_ref
    !< A reference value for all geometric height fields, such as bathyT [Z ~> m].
  logical,                                  intent(in)  :: symmetric
    !< True if symmetric memory is used with this domain.
  integer,                                  intent(in)  :: turns !< Number of quarter-turn rotations from input to model
  real,                                     intent(in)  :: RL2_T2_to_Pa
    !< Convert pressures from R L2 T-2 to Pa                                [Pa T2 R-1 L-2 ~> 1]
  real,                                     intent(in)  :: R_to_kg_m3
    !< A constant that translates the units of density to kilograms per meter cubed [kg m-3 R-1 ~> 1]
  real,                                     intent(in)  :: Z_to_m
    !< A constant that translates distances in the units of depth to meters              [m Z-1 ~> 1]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> m]
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration [L T-2 ~> m s-2]
  type(RealArray_t),                          intent(inout) :: PFv_a !< Meridional acceleration [L T-2 ~> m s-2]
  type(PF_FV_opts_CS),                        intent(in)  :: CS  !< Finite volume PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  logical,                                    intent(in)  :: have_ALE !< True if an ALE control structure is in use
  type(PF_FV_AD_type),                        intent(inout) :: AD_a !< Copies of the acceleration diagnostics
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean
                                                         !! or atmosphere-ocean interface [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_a        !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)    :: &
    e_tidal_eq_a   !< The bottom geopotential anomaly due to tidal forces from astronomical sources
                   !! [Z ~> m].
  type(RealArray_t),                          intent(in)    :: &
    e_tidal_sal_a  !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_and_tide_a !< The summation of self-attraction and loading and tidal forcing [Z ~> m].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_diag_a   !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
                   !! copied where it is posted as a diagnostic, before any later change to it.
  type(RealArray_t),                          intent(inout) :: &
    MassWt_u_a     !< The fractional mass weighting at a u-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    MassWt_v_a     !< The fractional mass weighting at a v-point [nondim].
  type(RealArray_t),                          intent(inout) :: &
    p_stanley_a    !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  type(RealArray_t),                          intent(inout) :: &
    rho_pgf_a                    !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.
  type(RealArray_t),                          intent(inout) :: &
    rho_stanley_pgf_a            !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.
  type(RealArray_t),                         intent(inout) :: &
    S_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    S_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  type(RealArray_t),                         intent(inout) :: &
    T_t_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                         intent(inout) :: &
    T_b_a          !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure
                                                         !! anomaly in each layer due to eta anomalies
                                                         !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: eta_a      !< The sea-surface height used to
                                                         !! calculate PFu and PFv [H ~> m], with any
                                                         !! tidal contributions.
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHbuf_c, bxHisop_c, bxUintf_c, bxVintf_c
  type(RealArray_C)  :: h_c, PFu_c, PFv_c, p_atm_c, e_sal_c, e_tidal_eq_c, e_tidal_sal_c, e_sal_and_tide_c, &
                        e_sal_diag_c, MassWt_u_c, MassWt_v_c, p_stanley_c, rho_pgf_c, rho_stanley_pgf_c, T_t_c, T_b_c, &
                        S_t_c, S_b_c, pbce_c, eta_c
  logical(c_bool)    :: symmetric_c, have_ALE_c
  type(c_ptr)        :: Domain_c, SAL_CSp_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(PF_FV_opts_CS_C) :: CS_cdesc
  type(SAL_scalar_CS_C) :: sal_opts_cdesc
  type(PF_FV_AD_C)   :: AD_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "pressureforce_fv_bouss"
  mode = getenv_mode("PRESSUREFORCE_FV_BOUSS_MODE", default=TIMH_runFORTRAN)

  select case (mode)

    case (TIMH_capture)
      capture = (.not. already_recorded(trim(kernel))) .and. is_root_pe()
      if (capture) then
        dir = "capture"
        rc = mkdir_posix(trim(dir) // c_null_char, int(o'755', c_int))
        binFile  = trim(dir) // "/" // trim(kernel) // ".bin"
        metaFile = trim(dir) // "/" // trim(kernel) // ".meta"
        call rec%open_write(binFile, metaFile)
        call rec%add("_bxH0", bxH0)
        call rec%add("_bxQ0", bxQ0)
        call rec%add("_bxU0", bxU0)
        call rec%add("_bxV0", bxV0)
        call rec%add("_bxHface", bxHface)
        call rec%add("_bxHbuf", bxHbuf)
        call rec%add("_bxHisop", bxHisop)
        call rec%add("_bxUintf", bxUintf)
        call rec%add("_bxVintf", bxVintf)
        call rec%add("_h", h_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call rec%add("_PFu_before", PFu_a)
        call rec%add("_PFv_before", PFv_a)
        call rec%add("_Domain_associated", associated(Domain))
        call rec%add("_Z_ref", Z_ref)
        call rec%add("_symmetric", symmetric)
        call rec%add("_turns", turns)
        call rec%add("_RL2_T2_to_Pa", RL2_T2_to_Pa)
        call rec%add("_R_to_kg_m3", R_to_kg_m3)
        call rec%add("_Z_to_m", Z_to_m)
        call rec%add("_bathyT", Gcore%bathyT)
        call rec%add("_IdxCu", Gcore%IdxCu)
        call rec%add("_IdyCv", Gcore%IdyCv)
        call rec%add("_mask2dCu", Gcore%mask2dCu)
        call rec%add("_mask2dCv", Gcore%mask2dCv)
        call rec%add("_meanSL", Gcore%meanSL)
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call record_PF_FV_opts_CS(rec, "_CS", CS)
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "")
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "_before")
        call rec%add("_SAL_CSp_associated", associated(SAL_CSp))
        call rec%add("_have_ALE", have_ALE)
        call record_PF_FV_AD(rec, "_AD", AD_a, "")
        call record_PF_FV_AD(rec, "_AD", AD_a, "_before")
        call rec%add("_p_atm", p_atm_a)
        call rec%add("_e_sal_before", e_sal_a)
        call rec%add("_e_tidal_eq", e_tidal_eq_a)
        call rec%add("_e_tidal_sal", e_tidal_sal_a)
        call rec%add("_e_sal_and_tide_before", e_sal_and_tide_a)
        call rec%add("_e_sal_diag_before", e_sal_diag_a)
        call rec%add("_MassWt_u_before", MassWt_u_a)
        call rec%add("_MassWt_v_before", MassWt_v_a)
        call rec%add("_p_stanley_before", p_stanley_a)
        call rec%add("_rho_pgf_before", rho_pgf_a)
        call rec%add("_rho_stanley_pgf_before", rho_stanley_pgf_a)
        call rec%add("_T_t_before", T_t_a)
        call rec%add("_T_b_before", T_b_a)
        call rec%add("_S_t_before", S_t_a)
        call rec%add("_S_b_before", S_b_a)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_eta_before", eta_a)
      endif

      call PressureForce_FV_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, &
                                          tv_a, PFu_a, PFv_a, Domain, Z_ref, symmetric, turns, RL2_T2_to_Pa, &
                                          R_to_kg_m3, Z_to_m, Gcore, vgrid, CS, sal_opts, SAL_CSp, have_ALE, AD_a, &
                                          p_atm_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, &
                                          e_sal_diag_a, MassWt_u_a, MassWt_v_a, p_stanley_a, rho_pgf_a, &
                                          rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, eta_a)

      if (capture) then
        call rec%add("_PFu_after", PFu_a)
        call rec%add("_PFv_after", PFv_a)
        call record_PF_FV_AD(rec, "_AD", AD_a, "_after")
        call rec%add("_e_sal_after", e_sal_a)
        call rec%add("_e_sal_and_tide_after", e_sal_and_tide_a)
        call rec%add("_e_sal_diag_after", e_sal_diag_a)
        call rec%add("_MassWt_u_after", MassWt_u_a)
        call rec%add("_MassWt_v_after", MassWt_v_a)
        call rec%add("_p_stanley_after", p_stanley_a)
        call rec%add("_rho_pgf_after", rho_pgf_a)
        call rec%add("_rho_stanley_pgf_after", rho_stanley_pgf_a)
        call rec%add("_T_t_after", T_t_a)
        call rec%add("_T_b_after", T_b_a)
        call rec%add("_S_t_after", S_t_a)
        call rec%add("_S_b_after", S_b_a)
        call rec%add("_pbce_after", pbce_a)
        call rec%add("_eta_after", eta_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxQ0_c = bxQ0%to_c()
      bxU0_c = bxU0%to_c()
      bxV0_c = bxV0%to_c()
      bxHface_c = bxHface%to_c()
      bxHbuf_c = bxHbuf%to_c()
      bxHisop_c = bxHisop%to_c()
      bxUintf_c = bxUintf%to_c()
      bxVintf_c = bxVintf%to_c()
      h_c = h_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      PFu_c = PFu_a%to_c()
      PFv_c = PFv_a%to_c()
      if (associated(Domain)) then
        Domain_c = c_loc(Domain)
      else
        Domain_c = c_null_ptr
      endif
      symmetric_c = symmetric
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      CS_cdesc = PF_FV_opts_CS_to_c(CS)
      sal_opts_cdesc = SAL_scalar_CS_to_c(sal_opts)
      if (associated(SAL_CSp)) then
        SAL_CSp_c = c_loc(SAL_CSp)
      else
        SAL_CSp_c = c_null_ptr
      endif
      have_ALE_c = have_ALE
      AD_cdesc = PF_FV_AD_to_c(AD_a)
      p_atm_c = p_atm_a%to_c()
      e_sal_c = e_sal_a%to_c()
      e_tidal_eq_c = e_tidal_eq_a%to_c()
      e_tidal_sal_c = e_tidal_sal_a%to_c()
      e_sal_and_tide_c = e_sal_and_tide_a%to_c()
      e_sal_diag_c = e_sal_diag_a%to_c()
      MassWt_u_c = MassWt_u_a%to_c()
      MassWt_v_c = MassWt_v_a%to_c()
      p_stanley_c = p_stanley_a%to_c()
      rho_pgf_c = rho_pgf_a%to_c()
      rho_stanley_pgf_c = rho_stanley_pgf_a%to_c()
      T_t_c = T_t_a%to_c()
      T_b_c = T_b_a%to_c()
      S_t_c = S_t_a%to_c()
      S_b_c = S_b_a%to_c()
      pbce_c = pbce_a%to_c()
      eta_c = eta_a%to_c()
      call turbotmp_pressureforce_fv_bouss_bridge(bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHbuf_c, bxHisop_c, &
                                                  bxUintf_c, bxVintf_c, h_c, tv_cdesc, PFu_c, PFv_c, Domain_c, Z_ref, &
                                                  symmetric_c, int(turns, c_int), RL2_T2_to_Pa, R_to_kg_m3, Z_to_m, &
                                                  Gcore%C, vgrid_cdesc, CS_cdesc, sal_opts_cdesc, SAL_CSp_c, &
                                                  have_ALE_c, AD_cdesc, p_atm_c, e_sal_c, e_tidal_eq_c, e_tidal_sal_c, &
                                                  e_sal_and_tide_c, e_sal_diag_c, MassWt_u_c, MassWt_v_c, p_stanley_c, &
                                                  rho_pgf_c, rho_stanley_pgf_c, T_t_c, T_b_c, S_t_c, S_b_c, pbce_c, &
                                                  eta_c)
#endif

    case default
      call PressureForce_FV_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h_a, &
                                          tv_a, PFu_a, PFv_a, Domain, Z_ref, symmetric, turns, RL2_T2_to_Pa, &
                                          R_to_kg_m3, Z_to_m, Gcore, vgrid, CS, sal_opts, SAL_CSp, have_ALE, AD_a, &
                                          p_atm_a, e_sal_a, e_tidal_eq_a, e_tidal_sal_a, e_sal_and_tide_a, &
                                          e_sal_diag_a, MassWt_u_a, MassWt_v_a, p_stanley_a, rho_pgf_a, &
                                          rho_stanley_pgf_a, T_t_a, T_b_a, S_t_a, S_b_a, pbce_a, eta_a)

  end select

end subroutine PressureForce_FV_Bouss

!> The Fortran-only work the finite volume forms need done before them.  With GV%Boussinesq,
!! PressureForce_FV_Bouss needs: checks that the module is initialized, finds the self-attraction
!! and loading (old answers only) and tidal geopotential anomalies that do not depend on what
!! PressureForce_FV_Bouss computes.  Otherwise, PressureForce_FV_nonBouss needs: checks that the
!! module is initialized and that the configuration is supported, and the tidal geopotential
!! anomalies.  Both need the top and bottom edge values of the ALE reconstructions of temperature
!! and salinity.
subroutine PressureForce_FV_pre(bxH0, bxQ0, bxHface, h, tv, G, GV, US, CS, ALE_CSp, e_sal, e_tidal_eq, e_tidal_sal, &
                                e_sal_and_tide, T_t, T_b, S_t, S_b)
  type(Box_t),                               intent(in)    :: bxH0 !< The h-point box of the whole column,
                                                                   !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                               intent(in)    :: bxQ0 !< The B-grid-index box of the whole column,
                                                                   !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                               intent(in)    :: bxHface !< h-points on both sides of the u and v faces,
                                                                      !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(ocean_grid_type),                     intent(in)    :: G   !< Ocean grid structure
  type(verticalGrid_type),                   intent(in)    :: GV  !< Vertical grid structure
  type(unit_scale_type),                     intent(in)    :: US  !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(in)    :: h   !< Layer thickness [H ~> m or kg m-2]
  type(thermo_var_ptrs),                     intent(in)    :: tv  !< Thermodynamic variables
  type(PressureForce_FV_CS),                 intent(in)    :: CS  !< Finite volume PGF control structure
  type(ALE_CS),                              pointer       :: ALE_CSp !< ALE control structure
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_sal          !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_tidal_eq     !< The bottom geopotential anomaly due to tidal forces from astronomical sources
                   !! [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_tidal_sal    !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_sal_and_tide !< The summation of self-attraction and loading and tidal forcing [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(inout) :: &
    S_t            !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(inout) :: &
    S_b            !< Top and bottom edge values for linear reconstructions
                   !! of salinity within each layer [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(inout) :: &
    T_t            !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(inout) :: &
    T_b            !< Top and bottom edge values for linear reconstructions
                   !! of temperature within each layer [C ~> degC].
  ! Local variables
  type(RealArray_t) :: SSH_a ! The container holding SSH
  type(RealArray_t) :: e_sal_a ! A copy of e_sal passed to calc_SAL and calc_tidal_forcing_legacy
  type(RealArray_t) :: e_sal_and_tide_a, e_tidal_eq_a, e_tidal_sal_a ! Copies of the arrays passed to
                                                                    ! calc_tidal_forcing_legacy
  real, dimension(:,:), contiguous, pointer :: &
    SSH         ! Sea surfae height anomaly for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is False [Z ~> m].
  logical :: use_ALE         ! If true, use an ALE pressure reconstruction.
  logical :: use_EOS         ! If true, density is calculated from T & S using an equation of state.
  integer :: Isq, Ieq, Jsq, Jeq, nz
  integer :: i, j, k

  nz = GV%ke
  Isq = G%IscB ; Ieq = G%IecB ; Jsq = G%JscB ; Jeq = G%JecB
  call SSH_a%allocView(SSH, lb=LBOUND(e_sal), ub=UBOUND(e_sal))

  use_EOS = associated(tv%eqn_of_state)
  use_ALE = .false.
  if (associated(ALE_CSp)) use_ALE = CS%PF_FV_opts_CS%reconstruct .and. use_EOS

  if (GV%Boussinesq) then
    if (.not.CS%initialized) call MOM_error(FATAL, &
         "MOM_PressureForce_FV_Bouss: Module must be initialized before it is used.")

    ! Calculate and add SAL geopotential anomaly to interface height (old answers)
    if (CS%PF_FV_opts_CS%calculate_SAL .and. CS%PF_FV_opts_CS%tides_answer_date<=20250131) then
      !$OMP parallel do default(shared)
      do j=Jsq,Jeq+1
        do i=Isq,Ieq+1
          SSH(i,j) = min(-G%bathyT(i,j) - G%meanSL(i,j), 0.0)
        enddo
        do k=1,nz ; do i=Isq,Ieq+1
          SSH(i,j) = SSH(i,j) + h(i,j,k)*GV%H_to_Z
        enddo ; enddo
      enddo
      call e_sal_a%alloc(lb=LBOUND(e_sal), ub=UBOUND(e_sal), source=e_sal)
      call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, CS%SAL_CSp%SAL_scalar_CS, CS%SAL_CSp, G%Domain, &
                    tmp_scale=US%Z_to_m)
      call e_sal_a%copy2F(e_sal)
      call e_sal_a%free()
    endif

    ! Calculate and add tidal geopotential anomaly to interface height (old answers)
    if (CS%PF_FV_opts_CS%tides .and. CS%PF_FV_opts_CS%tides_answer_date<=20250131) then
      if (CS%PF_FV_opts_CS%tides_answer_date>20230630) then ! answers_date between [20230701, 20250131]
        call calc_tidal_forcing(CS%Time, e_tidal_eq, e_tidal_sal, G, US, CS%tides_CSp)
      else  ! answers_date before 20230701
        if (.not.CS%PF_FV_opts_CS%calculate_SAL) e_sal(:,:) = 0.0
        call e_sal_a%alloc(lb=LBOUND(e_sal), ub=UBOUND(e_sal), source=e_sal)
        call e_sal_and_tide_a%alloc(lb=LBOUND(e_sal_and_tide), ub=UBOUND(e_sal_and_tide), source=e_sal_and_tide)
        call e_tidal_eq_a%alloc(lb=LBOUND(e_tidal_eq), ub=UBOUND(e_tidal_eq), source=e_tidal_eq)
        call e_tidal_sal_a%alloc(lb=LBOUND(e_tidal_sal), ub=UBOUND(e_tidal_sal), source=e_tidal_sal)
        call calc_tidal_forcing_legacy(bxHface, e_sal_a, e_sal_and_tide_a, e_tidal_eq_a, e_tidal_sal_a, &
                                       tidal_forcing_time(CS%Time, US, CS%tides_CSp), &
                                       CS%tides_CSp%tidal_opts_CS)
        call e_sal_and_tide_a%copy2F(e_sal_and_tide)
        call e_tidal_eq_a%copy2F(e_tidal_eq)
        call e_tidal_sal_a%copy2F(e_tidal_sal)
        call e_sal_a%free() ; call e_sal_and_tide_a%free()
        call e_tidal_eq_a%free() ; call e_tidal_sal_a%free()
      endif
    endif

    ! Calculate and add tidal geopotential anomaly to interface height (new answers)
    if (CS%PF_FV_opts_CS%tides .and. CS%PF_FV_opts_CS%tides_answer_date>20250131) then
      call calc_tidal_forcing(CS%Time, e_tidal_eq, e_tidal_sal, G, US, CS%tides_CSp)
    endif
  else
    if (.not.CS%initialized) call MOM_error(FATAL, &
         "MOM_PressureForce_FV_nonBouss: Module must be initialized before it is used.")

    if (CS%PF_FV_opts_CS%use_stanley_pgf) call MOM_error(FATAL, &
         "MOM_PressureForce_FV_nonBouss: The Stanley parameterization is not yet "//&
         "implemented in non-Boussinesq mode.")

    if (use_EOS .and. use_ALE) then
      if ( CS%PF_FV_opts_CS%Recon_Scheme == 2 ) then
        call MOM_error(FATAL, "PressureForce_FV_nonBouss: "//&
                       "int_spec_vol_dp_generic_ppm does not exist yet.")
      endif
    endif

    ! Calculate and add tidal geopotential height anomaly to interface height.
    if (CS%PF_FV_opts_CS%tides) then
      if ((CS%PF_FV_opts_CS%tides_answer_date>20230630) .or. (.not.GV%semi_Boussinesq)) then
        call calc_tidal_forcing(CS%Time, e_tidal_eq, e_tidal_sal, G, US, CS%tides_CSp)
      endif
    endif
  endif

  ! If regridding is activated, do a linear reconstruction of salinity
  ! and temperature across each layer. The subscripts 't' and 'b' refer
  ! to top and bottom values within each layer (these are the only degrees
  ! of freedom needed to know the linear profile).
  if ( use_ALE .and. (CS%PF_FV_opts_CS%Recon_Scheme == 1) ) then
    call TS_PLM_edge_values(ALE_CSp, S_t, S_b, T_t, T_b, G, GV, tv, h, CS%boundary_extrap)
  elseif ( use_ALE .and. (CS%PF_FV_opts_CS%Recon_Scheme == 2) ) then
    call TS_PPM_edge_values(ALE_CSp, S_t, S_b, T_t, T_b, G, GV, tv, h, CS%boundary_extrap)
  elseif ( use_ALE .and. (CS%PF_FV_opts_CS%Recon_Scheme == 3) ) then
      call TS_PLM_WLS_edge_values(ALE_CSp, S_t, S_b, T_t, T_b, G, GV, tv, h)
  endif

  call SSH_a%free()

end subroutine PressureForce_FV_pre

!> The diagnostics the finite volume forms post, done after them.  Every field posted here was
!! computed by PressureForce_FV_Bouss or PressureForce_FV_nonBouss, or by PressureForce_FV_pre.
!! The Stanley diagnostics are registered only with USE_STANLEY_PGF, which PressureForce_FV_pre
!! rejects in non-Boussinesq mode, so only the Boussinesq form posts them.
subroutine PressureForce_FV_post(G, GV, CS, ADp, e_sal, e_tidal_eq, e_tidal_sal, e_sal_and_tide, &
                                 MassWt_u, MassWt_v, p_stanley, rho_pgf, rho_stanley_pgf)
  type(ocean_grid_type),                      intent(in) :: G   !< Ocean grid structure
  type(verticalGrid_type),                    intent(in) :: GV  !< Vertical grid structure
  type(PressureForce_FV_CS),                  intent(in) :: CS  !< Finite volume PGF control structure
  type(accel_diag_ptrs),                      pointer    :: ADp !< Acceleration diagnostic pointers
  real, dimension(SZI_(G),SZJ_(G)),           intent(in) :: &
    e_sal          !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
                   !! as copied by the finite volume form where it used to be posted.
  real, dimension(SZI_(G),SZJ_(G)),           intent(in) :: &
    e_tidal_eq     !< The bottom geopotential anomaly due to tidal forces from astronomical sources
                   !! [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),           intent(in) :: &
    e_tidal_sal    !< The bottom geopotential anomaly due to harmonic self-attraction and loading
                   !! specific to tides [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),           intent(in) :: &
    e_sal_and_tide !< The summation of self-attraction and loading and tidal forcing [Z ~> m].
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), intent(in) :: &
    MassWt_u       !< The fractional mass weighting at a u-point [nondim].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), intent(in) :: &
    MassWt_v       !< The fractional mass weighting at a v-point [nondim].
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)),   intent(in) :: &
    p_stanley      !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)),   intent(in) :: &
    rho_pgf                  !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)),   intent(in) :: &
    rho_stanley_pgf          !< Density [R ~> kg m-3] from EOS with and without SGS T variance
                             !! in Stanley parameterization.

  if (CS%PF_FV_opts_CS%use_stanley_pgf) then
    if (CS%id_p_stanley>0) call post_data(CS%id_p_stanley, p_stanley, CS%diag)
    if (CS%id_rho_pgf>0) then
      call post_data(CS%id_rho_pgf, rho_pgf, CS%diag)
    endif
    if (CS%id_rho_stanley_pgf>0) then
      call post_data(CS%id_rho_stanley_pgf, rho_stanley_pgf, CS%diag)
    endif
  endif

  if (CS%id_MassWt_u>0) call post_data(CS%id_MassWt_u, MassWt_u, CS%diag)
  if (CS%id_MassWt_v>0) call post_data(CS%id_MassWt_v, MassWt_v, CS%diag)

  if (CS%id_rho_pgf>0) call post_data(CS%id_rho_pgf, rho_pgf, CS%diag)
  if (CS%id_rho_stanley_pgf>0) call post_data(CS%id_rho_stanley_pgf, rho_stanley_pgf, CS%diag)
  if (CS%id_p_stanley>0) call post_data(CS%id_p_stanley, p_stanley, CS%diag)

  ! Diagnostics for tidal forcing and SAL height anomaly
  if (CS%id_e_tide>0) then
    call post_data(CS%id_e_tide, e_sal_and_tide, CS%diag)
  endif
  if (CS%id_e_sal>0) call post_data(CS%id_e_sal, e_sal, CS%diag)
  if (CS%id_e_tidal_eq>0) call post_data(CS%id_e_tidal_eq, e_tidal_eq, CS%diag)
  if (CS%id_e_tidal_sal>0) call post_data(CS%id_e_tidal_sal, e_tidal_sal, CS%diag)

  ! Diagnostics for tidal forcing and SAL horizontal gradients
  if (CS%PF_FV_opts_CS%calculate_SAL .and. ((associated(ADp%sal_u) .or. associated(ADp%sal_v)))) then
    if (CS%id_sal_u>0) call post_data(CS%id_sal_u, ADp%sal_u, CS%diag)
    if (CS%id_sal_v>0) call post_data(CS%id_sal_v, ADp%sal_v, CS%diag)
  endif

  if (CS%PF_FV_opts_CS%tides .and. ((associated(ADp%tides_u) .or. associated(ADp%tides_v)))) then
    if (CS%id_tides_u>0) call post_data(CS%id_tides_u, ADp%tides_u, CS%diag)
    if (CS%id_tides_v>0) call post_data(CS%id_tides_v, ADp%tides_v, CS%diag)
  endif

end subroutine PressureForce_FV_post

!> Initializes the finite volume pressure gradient control structure
subroutine PressureForce_FV_init(Time, G, GV, US, param_file, diag, CS, ADp, SAL_CSp, tides_CSp)
  type(time_type), target,    intent(in)    :: Time !< Current model time
  type(ocean_grid_type),      intent(in)    :: G  !< Ocean grid structure
  type(verticalGrid_type),    intent(in)    :: GV !< Vertical grid structure
  type(unit_scale_type),      intent(in)    :: US !< A dimensional unit scaling type
  type(param_file_type),      intent(in)    :: param_file !< Parameter file handles
  type(diag_ctrl), target,    intent(inout) :: diag !< Diagnostics control structure
  type(PressureForce_FV_CS),  intent(inout) :: CS !< Finite volume PGF control structure
  type(accel_diag_ptrs),      pointer       :: ADp !< Acceleration diagnostic pointers
  type(SAL_CS),           intent(in), target, optional :: SAL_CSp !< SAL control structure
  type(tidal_forcing_CS), intent(in), target, optional :: tides_CSp !< Tides control structure

  ! Local variables
  real :: Stanley_coeff    ! Coefficient relating the temperature gradient and sub-gridscale
                           ! temperature variance [nondim]
  integer :: default_answer_date ! Global answer date
  logical :: use_temperature   ! If true, temperature and salinity are used as state variables.
  logical :: use_EOS           ! If true, density calculated from T & S using an equation of state.
  logical :: useMassWghtInterp ! If true, use near-bottom mass weighting for T and S
  logical :: MassWghtInterpTop ! If true, use near-surface mass weighting for T and S under ice shelves
  logical :: MassWghtInterp_NonBous_bug ! If true, use a buggy mass weighting when non-Boussinesq
  logical :: enable_bugs  ! If true, the defaults for recently added bug-fix flags are set to
                          ! recreate the bugs, or if false bugs are only used if actively selected.
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl  ! This module's name.
  logical :: use_ALE       ! If true, use the Vertical Lagrangian Remap algorithm
  integer :: isd, ied, jsd, jed, IsdB, IedB, JsdB, JedB, nz

  isd  = G%isd  ; ied  = G%ied  ; jsd  = G%jsd  ; jed  = G%jed ; nz = GV%ke
  IsdB = G%IsdB ; IedB = G%IedB ; JsdB = G%JsdB ; JedB = G%JedB

  CS%initialized = .true.
  CS%diag => diag ; CS%Time => Time
  if (present(tides_CSp)) &
    CS%tides_CSp => tides_CSp
  if (present(SAL_CSp)) &
    CS%SAL_CSp => SAL_CSp

  mdl = "MOM_PressureForce_FV"
  call log_version(param_file, mdl, version, "")
  call get_param(param_file, mdl, "DEBUG", CS%PF_FV_opts_CS%debug, &
                 "If true, write out verbose debugging data.", &
                 default=.false., debuggingParam=.true., do_not_log=.true.)
  call get_param(param_file, mdl, "RHO_PGF_REF", CS%PF_FV_opts_CS%rho_ref, &
                 "The reference density that is subtracted off when calculating pressure "//&
                 "gradient forces.  Its inverse is subtracted off of specific volumes when "//&
                 "in non-Boussinesq mode.  The default is RHO_0.", &
                 units="kg m-3", default=GV%Rho0*US%R_to_kg_m3, scale=US%kg_m3_to_R)
  call get_param(param_file, mdl, "ENABLE_BUGS_BY_DEFAULT", enable_bugs, &
                 default=.true., do_not_log=.true.)  ! This is logged from MOM.F90.
  call get_param(param_file, mdl, "RHO_PGF_REF_BUG", CS%PF_FV_opts_CS%rho_ref_bug, &
                 "If true, recover a bug that RHO_0 (the mean seawater density in Boussinesq mode) "//&
                 "and RHO_PGF_REF (the subtracted reference density in finite volume pressure "//&
                 "gradient forces) are incorrectly interchanged in several instances in Boussinesq mode.", &
                 default=enable_bugs)
  call get_param(param_file, mdl, "TIDES", CS%PF_FV_opts_CS%tides, &
                 "If true, apply tidal momentum forcing.", default=.false.)
  if (CS%PF_FV_opts_CS%tides) then
    call get_param(param_file, mdl, "DEFAULT_ANSWER_DATE", default_answer_date, &
                   "This sets the default value for the various _ANSWER_DATE parameters.", &
                   default=99991231)
    call get_param(param_file, mdl, "TIDES_ANSWER_DATE", CS%PF_FV_opts_CS%tides_answer_date, "The vintage of "//&
                   "self-attraction and loading (SAL) and tidal forcing calculations.  Setting "//&
                   "dates before 20230701 recovers old answers (Boussinesq and non-Boussinesq "//&
                   "modes) when SAL is part of the tidal forcing calculation.  The answer "//&
                   "difference is only at bit level and due to a reordered summation.  Setting "//&
                   "dates before 20250201 recovers answers (Boussinesq mode) that interface "//&
                   "heights are modified before pressure force integrals are calculated.", &
                   default=default_answer_date, do_not_log=(.not.CS%PF_FV_opts_CS%tides))
  endif
  call get_param(param_file, mdl, "CALCULATE_SAL", CS%PF_FV_opts_CS%calculate_SAL, &
                 "If true, calculate self-attraction and loading.", default=CS%PF_FV_opts_CS%tides)
  if (CS%PF_FV_opts_CS%calculate_SAL) &
    call get_param(param_file, '', "SAL_USE_BPA", CS%PF_FV_opts_CS%sal_use_bpa, default=.false., &
                   do_not_log=.true.)
  if ((CS%PF_FV_opts_CS%tides .or. CS%PF_FV_opts_CS%calculate_SAL) .and. GV%Boussinesq) &
    call get_param(param_file, mdl, "BOUSSINESQ_SAL_TIDES", CS%PF_FV_opts_CS%bq_sal_tides, "If true, "//&
                   "in Boussinesq mode, use an alternative method to include self-attraction "//&
                   "and loading (SAL) and tidal forcings in pressure gradient, in which their "//&
                   "gradients are calculated separately, instead of adding geopotential "//&
                   "anomalies as corrections to the interface height.  This alternative method "//&
                   "elimates a baroclinic component of the SAL and tidal forcings.", &
                   default=.false.)
  call get_param(param_file, "MOM", "ENABLE_THERMODYNAMICS", use_temperature, &
                 "If true, Temperature and salinity are used as state variables.", &
                 default=.true., do_not_log=.true.)
  call get_param(param_file, "MOM", "USE_EOS", use_EOS, &
                 "If true,  density is calculated from temperature and "//&
                 "salinity with an equation of state.  If USE_EOS is "//&
                 "true, ENABLE_THERMODYNAMICS must be true as well.", &
                 default=use_temperature, do_not_log=.true.)

  call get_param(param_file, mdl, "SSH_IN_EOS_PRESSURE_FOR_PGF", CS%PF_FV_opts_CS%use_SSH_in_Z0p, &
                 "If true, include contributions from the sea surface height in the height-based "//&
                 "pressure used in the equation of state calculations for the Boussinesq pressure "//&
                 "gradient forces, including adjustments for atmospheric or sea-ice pressure.", &
                 default=.false., do_not_log=.not.GV%Boussinesq)
  if (CS%PF_FV_opts_CS%tides .and. CS%PF_FV_opts_CS%tides_answer_date<=20250131 .and. CS%PF_FV_opts_CS%use_SSH_in_Z0p) &
    call MOM_error(FATAL, trim(mdl) // ", PressureForce_FV_init: SSH_IN_EOS_PRESSURE_FOR_PGF "//&
                   "needs to be FALSE to recover tide answers before 20250131.")

  call get_param(param_file, "MOM", "USE_REGRIDDING", use_ALE, &
                 "If True, use the ALE algorithm (regridding/remapping). "//&
                 "If False, use the layered isopycnal algorithm.", default=.false. )
  call get_param(param_file, mdl, "MASS_WEIGHT_IN_PRESSURE_GRADIENT", useMassWghtInterp, &
                 "If true, use mass weighting when interpolating T/S for integrals "//&
                 "near the bathymetry in FV pressure gradient calculations.", &
                 default=.false.)
  call get_param(param_file, mdl, "MASS_WEIGHT_IN_PRESSURE_GRADIENT_TOP", MassWghtInterpTop, &
                 "If true and MASS_WEIGHT_IN_PRESSURE_GRADIENT is true, use mass weighting when "//&
                 "interpolating T/S for integrals near the top of the water column in FV "//&
                 "pressure gradient calculations. ", &
                 default=useMassWghtInterp)
  call get_param(param_file, mdl, "MASS_WEIGHT_IN_PGF_NONBOUS_BUG", MassWghtInterp_NonBous_bug, &
                 "If true, use a masking bug in non-Boussinesq calculations with mass weighting "//&
                 "when interpolating T/S for integrals near the bathymetry in FV pressure "//&
                 "gradient calculations.", &
                 default=.false., do_not_log=(GV%Boussinesq .or. (.not.useMassWghtInterp)))
  call get_param(param_file, mdl, "MASS_WEIGHT_IN_PGF_VANISHED_ONLY", CS%PF_FV_opts_CS%MassWghtInterpVanOnly, &
                 "If true, use mass weighting when interpolating T/S for integrals "//&
                 "only if one side is vanished according to RESET_INTXPA_H_NONVANISHED. ", &
                 default=.false.)

  CS%PF_FV_opts_CS%MassWghtInterp = 0
  if (useMassWghtInterp) &
    CS%PF_FV_opts_CS%MassWghtInterp = ibset(CS%PF_FV_opts_CS%MassWghtInterp, 0) ! Same as CS%MassWghtInterp + 1
  if (MassWghtInterpTop) &
    CS%PF_FV_opts_CS%MassWghtInterp = ibset(CS%PF_FV_opts_CS%MassWghtInterp, 1) ! Same as CS%MassWghtInterp + 2
  if ((.not.GV%Boussinesq) .and. MassWghtInterp_NonBous_bug) &
    CS%PF_FV_opts_CS%MassWghtInterp = ibset(CS%PF_FV_opts_CS%MassWghtInterp, 3) ! Same as CS%MassWghtInterp + 8

  call get_param(param_file, mdl, "CORRECTION_INTXPA", CS%PF_FV_opts_CS%correction_intxpa, &
                 "If true, use a correction for surface pressure curvature in intx_pa.", &
                 default=.false., do_not_log=.not.use_EOS)
  call get_param(param_file, mdl, "RESET_INTXPA_INTEGRAL", CS%PF_FV_opts_CS%reset_intxpa_integral, &
                 "If true, reset INTXPA to match pressures at first nonvanished cell. "//&
                 "Includes pressure correction.", default=.false., do_not_log=.not.use_EOS)
  call get_param(param_file, mdl, "RESET_INTXPA_INTEGRAL_FLATTEST", CS%PF_FV_opts_CS%reset_intxpa_flattest, &
                 "If true, use flattest interface as reference interface where there is no "//&
                 "better choice for RESET_INTXPA_INTEGRAL. Otherwise, use surface interface.", &
                 default=.false., do_not_log=.not.use_EOS)
  if (.not.use_EOS) then  ! These options do nothing without an equation of state.
    CS%PF_FV_opts_CS%correction_intxpa = .false.
    CS%PF_FV_opts_CS%reset_intxpa_integral = .false.
    CS%PF_FV_opts_CS%reset_intxpa_flattest = .false.
  endif
  call get_param(param_file, mdl, "RESET_INTXPA_H_NONVANISHED", CS%PF_FV_opts_CS%h_nonvanished, &
                 "A minimal layer thickness that indicates that a layer is thick enough to usefully "//&
                 "reestimate the pressure integral across the interface below.", &
                 default=1.0e-6, units="m", scale=GV%m_to_H, do_not_log=.not.CS%PF_FV_opts_CS%reset_intxpa_integral)
  call get_param(param_file, mdl, "USE_INACCURATE_PGF_RHO_ANOM", CS%PF_FV_opts_CS%use_inaccurate_pgf_rho_anom, &
                 "If true, use a form of the PGF that uses the reference density "//&
                 "in an inaccurate way. This is not recommended.", default=.false.)
  call get_param(param_file, mdl, "RECONSTRUCT_FOR_PRESSURE", CS%PF_FV_opts_CS%reconstruct, &
                 "If True, use vertical reconstruction of T & S within "//&
                 "the integrals of the FV pressure gradient calculation. "//&
                 "If False, use the constant-by-layer algorithm. "//&
                 "The default is set by USE_REGRIDDING.", &
                 default=use_ALE )
  call get_param(param_file, mdl, "PRESSURE_RECONSTRUCTION_SCHEME", CS%PF_FV_opts_CS%Recon_Scheme, &
                 "Order of vertical reconstruction of T/S to use in the "//&
                 "integrals within the FV pressure gradient calculation.\n"//&
                 " 0: PCM or no reconstruction.\n"//&
                 " 1: PLM reconstruction.\n"//&
                 " 2: PPM reconstruction.\n"//&
                 " 3: PLM with least squares slope.", default=1)
  call get_param(param_file, mdl, "BOUNDARY_EXTRAPOLATION_PRESSURE", CS%boundary_extrap, &
                 "If true, the reconstruction of T & S for pressure in "//&
                 "boundary cells is extrapolated, rather than using PCM "//&
                 "in these cells. If true, the same order polynomial is "//&
                 "used as is used for the interior cells.", default=.true.)
  call get_param(param_file, mdl, "USE_STANLEY_PGF", CS%PF_FV_opts_CS%use_stanley_pgf, &
                 "If true, turn on Stanley SGS T variance parameterization "// &
                 "in PGF code.", default=.false.)
  call get_param(param_file, mdl, "PGF_PLM_NKBLOCK", CS%PF_FV_opts_CS%nkblock, &
                 "Vertical block size for the PLM pressure gradient density integral. "//&
                 "0 processes all layers in a single block.", &
                 default=default_nkblock)
  call get_param(param_file, mdl, "PGF_PLM_NIBLOCK", CS%PF_FV_opts_CS%niblock_plm, &
                 "i-tile size for the PLM pressure gradient density integral. "//&
                 "0 uses the full i compute domain.", &
                 default=default_niblock_plm)
  call get_param(param_file, mdl, "PGF_PLM_NJBLOCK", CS%PF_FV_opts_CS%njblock_plm, &
                 "j-tile size for the PLM pressure gradient density integral. "//&
                 "0 uses the full j compute domain.", &
                 default=default_njblock_plm)
  if (CS%PF_FV_opts_CS%use_stanley_pgf) then
    call get_param(param_file, mdl, "STANLEY_COEFF", Stanley_coeff, &
                 "Coefficient correlating the temperature gradient and SGS T variance.", &
                 units="nondim", default=-1.0, do_not_log=.true.)
    if (Stanley_coeff < 0.0) call MOM_error(FATAL, &
                 "STANLEY_COEFF must be set >= 0 if USE_STANLEY_PGF is true.")

    CS%id_rho_pgf = register_diag_field('ocean_model', 'rho_pgf', diag%axesTL, &
        Time, 'rho in PGF', 'kg m-3', conversion=US%R_to_kg_m3)
    CS%id_rho_stanley_pgf = register_diag_field('ocean_model', 'rho_stanley_pgf', diag%axesTL, &
        Time, 'rho in PGF with Stanley correction', 'kg m-3', conversion=US%R_to_kg_m3)
    CS%id_p_stanley = register_diag_field('ocean_model', 'p_stanley', diag%axesTL, &
        Time, 'p in PGF with Stanley correction', 'Pa', conversion=US%RL2_T2_to_Pa)
  endif
  if (CS%PF_FV_opts_CS%calculate_SAL) then
    CS%id_e_sal = register_diag_field('ocean_model', 'e_sal', diag%axesT1, Time, &
        'Self-attraction and loading height anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_sal_u = register_diag_field('ocean_model', 'SAL_u', diag%axesCuL, Time, &
        'Zonal Acceleration due to self-attraction and loading', 'm s-2', conversion=US%L_T2_to_m_s2)
    CS%id_sal_v = register_diag_field('ocean_model', 'SAL_v', diag%axesCvL, Time, &
        'Meridional Acceleration due to self-attraction and loading', 'm s-2', conversion=US%L_T2_to_m_s2)
    if (CS%id_sal_u > 0) &
      call safe_alloc_ptr(ADp%sal_u, IsdB, IedB, jsd, jed, nz)
    if (CS%id_sal_v > 0) &
      call safe_alloc_ptr(ADp%sal_v, isd, ied, JsdB, JedB, nz)
  endif
  if (CS%PF_FV_opts_CS%tides) then
    CS%id_e_tide = register_diag_field('ocean_model', 'e_tidal', diag%axesT1, Time, &
        'Tidal Forcing Astronomical and SAL Height Anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_e_tidal_eq  = register_diag_field('ocean_model', 'e_tide_eq', diag%axesT1, Time, &
        'Equilibrium tides height anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_e_tidal_sal = register_diag_field('ocean_model', 'e_tide_sal', diag%axesT1, Time, &
        'Read-in tidal self-attraction and loading height anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_tides_u = register_diag_field('ocean_model', 'tides_u', diag%axesCuL, Time, &
        'Zonal Acceleration due to tidal forcing', 'm s-2', conversion=US%L_T2_to_m_s2)
    CS%id_tides_v = register_diag_field('ocean_model', 'tides_v', diag%axesCvL, Time, &
        'Meridional Acceleration due to tidal forcing', 'm s-2', conversion=US%L_T2_to_m_s2)
    if (CS%id_tides_u > 0) &
      call safe_alloc_ptr(ADp%tides_u, IsdB, IedB, jsd, jed, nz)
    if (CS%id_tides_v > 0) &
      call safe_alloc_ptr(ADp%tides_v, isd, ied, JsdB, JedB, nz)
  endif

  CS%id_MassWt_u = register_diag_field('ocean_model', 'MassWt_u', diag%axesCuL, Time, &
        'The fractional mass weighting at u-point PGF calculations', 'nondim')
  CS%id_MassWt_v = register_diag_field('ocean_model', 'MassWt_v', diag%axesCvL, Time, &
        'The fractional mass weighting at v-point PGF calculations', 'nondim')

  CS%PF_FV_opts_CS%GFS_scale = 1.0
  if (GV%g_prime(1) /= GV%g_Earth) CS%PF_FV_opts_CS%GFS_scale = GV%g_prime(1) / GV%g_Earth

  CS%PF_FV_opts_CS%do_MassWt_diag = (CS%id_MassWt_u > 0) .or. (CS%id_MassWt_v > 0)
  CS%PF_FV_opts_CS%do_e_tide_diag = (CS%id_e_tide > 0)
  CS%PF_FV_opts_CS%do_e_sal_diag = (CS%id_e_sal > 0)
  CS%PF_FV_opts_CS%do_p_stanley_diag = (CS%id_p_stanley > 0)
  CS%PF_FV_opts_CS%do_rho_pgf_diag = (CS%id_rho_pgf > 0)
  CS%PF_FV_opts_CS%do_rho_stanley_pgf_diag = (CS%id_rho_stanley_pgf > 0)

  !$omp target update to (CS)

  call log_param(param_file, mdl, "GFS / G_EARTH", CS%PF_FV_opts_CS%GFS_scale, units="nondim")

  call PF_vgrid_consts_build(CS%PF_vgrid_consts_CS, GV)

end subroutine PressureForce_FV_init

!> \namespace mom_pressureforce_fv
!!
!! Provides the Boussinesq and non-Boussinesq forms of horizontal accelerations
!! due to pressure gradients using a vertically integrated finite volume form,
!! as described by Adcroft et al., 2008. Integration in the vertical is made
!! either by quadrature or analytically.
!!
!! This form eliminates the thermobaric instabilities that had been a problem with
!! previous forms of the pressure gradient force calculation, as described by
!! Hallberg, 2005.
!!
!! Adcroft, A., R. Hallberg, and M. Harrison, 2008: A finite volume discretization
!! of the pressure gradient force using analytic integration. Ocean Modelling, 22,
!! 106-113. http://doi.org/10.1016/j.ocemod.2008.02.001
!!
!! Hallberg, 2005: A thermobaric instability of Lagrangian vertical coordinate
!! ocean models. Ocean Modelling, 8, 279-300.
!! http://dx.doi.org/10.1016/j.ocemod.2004.01.001

end module MOM_PressureForce_FV
