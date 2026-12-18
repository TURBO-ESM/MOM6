! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

#include <do_concurrent_compat.h>

!> Provides the Montgomery potential form of pressure gradient
module MOM_PressureForce_Mont

use iso_c_binding, only : c_bool, c_double, c_int, c_null_char, c_ptr, c_loc, c_null_ptr
use array_mod, only : RealArray_t, RealArray_C
use box_mod, only : Box_t, Box_C
use MOM_density_integrals, only : int_specific_vol_dp_TR
use MOM_density_integrals, only : PressureForce_tv_type, PressureForce_tv_C, record_PressureForce_tv
use MOM_diag_mediator, only : post_data, register_diag_field
use MOM_diag_mediator, only : safe_alloc_ptr, diag_ctrl, time_type
use MOM_error_handler, only : MOM_error, MOM_mesg, FATAL, WARNING, is_root_pe
use MOM_file_parser, only : get_param, log_param, log_version, param_file_type
use MOM_grid, only : ocean_grid_type
use MOM_grid_containers, only : grid_core_type
use MOM_domains, only : MOM_domain_type
use MOM_self_attr_load, only : calc_SAL, SAL_CS, SAL_scalar_CS, SAL_scalar_CS_C, record_SAL_scalar_CS
use MOM_tidal_forcing, only : calc_tidal_forcing, tidal_forcing_CS
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type
use MOM_EOS, only : calculate_density, calculate_density_derivs
use MOM_EOS, only : query_compressible
use turbotmp_helperF, only : io_recorder, getenv_mode, already_recorded, mark_recorded, TIMH_runAMREX, TIMH_capture
use turbotmp_helperF, only : TIMH_runFORTRAN
use posix, only : mkdir_posix
#ifdef _TIM
use MOM_density_integrals, only : PressureForce_tv_to_c
use MOM_self_attr_load, only : SAL_scalar_CS_to_c
#endif

implicit none ; private

#include <MOM_memory.h>

public PressureForce_Mont_Bouss, PressureForce_Mont_nonBouss, Set_pbce_Bouss
public Set_pbce_nonBouss, PressureForce_Mont_init
public PressureForce_Mont_pre, PressureForce_Mont_post
public PF_Mont_opts_CS_C, PF_Mont_opts_CS_to_c, record_PF_Mont_opts_CS
public PF_vgrid_consts_CS_C, PF_vgrid_consts_build, record_PF_vgrid_consts_CS
#ifdef _TIM
public PF_vgrid_consts_CS_to_c
#endif

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

!> Options used by PressureForce_Mont_Bouss and PressureForce_Mont_nonBouss.
type, public :: PF_Mont_opts_CS
  logical :: calculate_SAL  !< If true, calculate self-attraction and loading.
  logical :: tides          !< If true, apply tidal momentum forcing.
  real    :: Rho0           !< The density used in the Boussinesq
                            !! approximation [R ~> kg m-3].
  real    :: GFS_scale      !< Ratio between gravity applied to top interface and the
                            !! gravitational acceleration of the planet [nondim].
                            !! Usually this ratio is 1.
end type PF_Mont_opts_CS

!> bind(C) mirror of PF_Mont_opts_CS, field-for-field, same order.
type, bind(C) :: PF_Mont_opts_CS_C
  logical(c_bool) :: calculate_SAL !< If true, calculate self-attraction and loading.
  logical(c_bool) :: tides         !< If true, apply tidal momentum forcing.
  real(c_double)  :: Rho0          !< The density used in the Boussinesq
                                   !! approximation [R ~> kg m-3].
  real(c_double)  :: GFS_scale     !< Ratio between gravity applied to top interface and the
                                   !! gravitational acceleration of the planet [nondim].
                                   !! Usually this ratio is 1.
end type PF_Mont_opts_CS_C

!> The vertical grid constants read by the pressure force kernels and Set_pbce_Bouss/_nonBouss.
type, public :: PF_vgrid_consts_CS
  real :: g_Earth   !< The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
  real :: Rho0      !< The density used in the Boussinesq approximation or nominal
                    !! density used to convert depths into mass units [R ~> kg m-3].
  real :: H_to_Z        !< A constant that translates thickness units to the units of
                        !! depth [Z H-1 ~> 1 or m3 kg-1].
  real :: Z_to_H        !< A constant that translates depth units to thickness units
                        !! depth [H Z-1 ~> 1 or kg m-3].
  real :: H_to_RZ       !< A constant that translates thickness units to the units of
                        !! mass per unit area [R Z H-1 ~> kg m-3 or 1].
  real :: H_subroundoff !< A thickness that is so small that it can be added to a thickness of
                        !! Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
                        !! If Angstrom is 0 or exceedingly small, this is negligible compared to 1e-17 m.
  real :: dZ_subroundoff !< A thickness in height units that is so small that it can be added to a
                        !! vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
                        !! level [Z ~> m].  This is the height equivalent of H_subroundoff.
  integer :: nk_rho_varies = 0 !< The number of layers at the top where the
                        !! density does not track any target density.
  logical :: semi_Boussinesq !< If true, do non-Boussinesq pressure force calculations and
                        !! use mass-based "thicknesses, but use Rho0 to convert layer thicknesses
                        !! into certain height changes.  This only applies if BOUSSINESQ is false.
  type(RealArray_t) :: Rlay_a    !< The target coordinate value (potential density) in each layer [R ~> kg m-3].
  type(RealArray_t) :: g_prime_a !< The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
end type PF_vgrid_consts_CS

!> bind(C) mirror of PF_vgrid_consts_CS, field-for-field, same order.
type, bind(C) :: PF_vgrid_consts_CS_C
  real(c_double) :: g_Earth   !< The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
  real(c_double) :: Rho0      !< The density used in the Boussinesq approximation or nominal
                    !! density used to convert depths into mass units [R ~> kg m-3].
  real(c_double) :: H_to_Z        !< A constant that translates thickness units to the units of
                        !! depth [Z H-1 ~> 1 or m3 kg-1].
  real(c_double) :: Z_to_H        !< A constant that translates depth units to thickness units
                        !! depth [H Z-1 ~> 1 or kg m-3].
  real(c_double) :: H_to_RZ       !< A constant that translates thickness units to the units of
                        !! mass per unit area [R Z H-1 ~> kg m-3 or 1].
  real(c_double) :: H_subroundoff !< A thickness that is so small that it can be added to a thickness of
                        !! Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
                        !! If Angstrom is 0 or exceedingly small, this is negligible compared to 1e-17 m.
  real(c_double) :: dZ_subroundoff !< A thickness in height units that is so small that it can be added to a
                        !! vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
                        !! level [Z ~> m].  This is the height equivalent of H_subroundoff.
  integer(c_int) :: nk_rho_varies !< The number of layers at the top where the
                        !! density does not track any target density.
  logical(c_bool) :: semi_Boussinesq !< If true, do non-Boussinesq pressure force calculations and
                        !! use mass-based "thicknesses, but use Rho0 to convert layer thicknesses
                        !! into certain height changes.  This only applies if BOUSSINESQ is false.
  type(RealArray_C) :: Rlay_a    !< The target coordinate value (potential density) in each layer [R ~> kg m-3].
  type(RealArray_C) :: g_prime_a !< The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
end type PF_vgrid_consts_CS_C

!> Control structure for the Montgomery potential form of pressure gradient
type, public :: PressureForce_Mont_CS ; private
  logical :: initialized = .false. !< True if this control structure has been initialized.
  type(PF_Mont_opts_CS), public :: PF_Mont_opts_CS !< Options used by PressureForce_Mont_Bouss and
                            !! PressureForce_Mont_nonBouss
  type(PF_vgrid_consts_CS), public :: PF_vgrid_consts_CS !< The vertical grid constants read by the
                            !! Montgomery forms and Set_pbce_Bouss/_nonBouss
  type(time_type), pointer :: Time => NULL() !< A pointer to the ocean model's clock.
  type(diag_ctrl), pointer :: diag => NULL() !< A structure that is used to regulate
                            !! the timing of diagnostic output.
  type(RealArray_t), public :: PFu_bc !< Zonal accelerations due to pressure gradients
                            !! deriving from density gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t), public :: PFv_bc !< Meridional accelerations due to pressure gradients
                            !! deriving from density gradients within layers [L T-2 ~> m s-2].
  !>@{ Diagnostic IDs
  integer :: id_PFu_bc = -1, id_PFv_bc = -1, id_e_sal = -1
  integer :: id_e_tide = -1,  id_e_tide_eq = -1, id_e_tide_sal = -1
  !>@}
  type(SAL_CS), pointer, public :: SAL_CSp => NULL() !< SAL control structure
  type(tidal_forcing_CS), pointer :: tides_CSp => NULL() !< The tidal forcing control structure
end type PressureForce_Mont_CS

  !----------------------------------------
  ! C interface (bridge to C++)
  !----------------------------------------
  interface
    !> Bridge for the Set_pbce_Bouss subroutine
    subroutine turbotmp_set_pbce_bouss_bridge(bxH0, bxQ0, bxHface, e, tv, Gcore, vgrid, Rho0, GFS_scale, pbce, &
                                              rho_star, nkblock) bind(C)
      use iso_c_binding, only : c_double, c_int
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_grid_containers, only : grid_core_C
      use MOM_density_integrals, only : PressureForce_tv_C
      import :: PF_vgrid_consts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0      !< The h-point box of the whole column,
                                                          !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0      !< The B-grid-index box of the whole column,
                                                          !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface   !< h-points on both sides of the u and v faces,
                                                          !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(RealArray_C), intent(in)          :: e         !< Interface height [Z ~> m].
      type(PressureForce_tv_C), intent(in)   :: tv        !< Thermodynamic variables
      type(grid_core_C), intent(in)          :: Gcore     !< Persistent copies of the core ocean grid fields
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid     !< The vertical grid constants
      real(c_double), intent(in), value      :: Rho0      !< The "Boussinesq" ocean density [R ~> kg m-3].
      real(c_double), intent(in), value      :: GFS_scale !< Ratio between gravity applied to top
                                                          !! interface and the gravitational acceleration of
                                                          !! the planet [nondim]. Usually this ratio is 1.
      type(RealArray_C), intent(inout)       :: pbce      !< The baroclinic pressure anomaly in each layer due
                                                          !! to free surface height anomalies
                                                          !! [L2 T-2 H-1 ~> m s-2].
      type(RealArray_C), intent(in)          :: rho_star  !< The layer densities (maybe compressibility
                                                          !! compensated), times g/rho_0 [L2 Z-1 T-2 ~> m s-2].
      integer(c_int), intent(in), value      :: nkblock   !< The number of vertical levels in each block for the
                                                          !! variable density
                                                 !! near-surface layer.  This is needed to determine whether rho_star is
                                                          !! compressibility compensated or not.
    end subroutine turbotmp_set_pbce_bouss_bridge

    !> Bridge for the Set_pbce_nonBouss subroutine
    subroutine turbotmp_set_pbce_nonbouss_bridge(bxH0, bxQ0, bxHface, bxHintI, p, tv, vgrid, GFS_scale, pbce, &
                                                 alpha_star) bind(C)
      use iso_c_binding, only : c_double
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_density_integrals, only : PressureForce_tv_C
      import :: PF_vgrid_consts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0       !< The h-point box of the whole column,
                                                           !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0       !< The B-grid-index box of the whole column,
                                                           !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface    !< h-points on both sides of the u and v faces,
                                                           !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(Box_C), intent(in)                :: bxHintI    !< Interior interfaces, [is:ie, js:je, ks+1:ke]
      type(RealArray_C), intent(in)          :: p          !< Interface pressures [R L2 T-2 ~> Pa].
      type(PressureForce_tv_C), intent(in)   :: tv         !< Thermodynamic variables
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid      !< The vertical grid constants
      real(c_double), intent(in), value      :: GFS_scale  !< Ratio between gravity applied to top
                                                           !! interface and the gravitational acceleration of
                                                           !! the planet [nondim]. Usually this ratio is 1.
      type(RealArray_C), intent(inout)       :: pbce       !< The baroclinic pressure anomaly in each
                                                           !! layer due to free surface height anomalies
                                                           !! [L2 H-1 T-2 ~> m4 kg-1 s-2].
      type(RealArray_C), intent(in)          :: alpha_star !< The layer specific volumes
                                                           !! (maybe compressibility compensated) [R-1 ~> m3 kg-1].
    end subroutine turbotmp_set_pbce_nonbouss_bridge

    !> Bridge for the PressureForce_Mont_Bouss subroutine
    subroutine turbotmp_pressureforce_mont_bouss_bridge(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h, tv, PFu, &
                                                        PFv, Gcore, vgrid, CS, PFu_bc_diag, PFv_bc_diag, p_atm, e_sal, &
                                                        e_tide_eq, e_tide_sal, pbce, eta) bind(C)
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_grid_containers, only : grid_core_C
      use MOM_density_integrals, only : PressureForce_tv_C
      import :: PF_Mont_opts_CS_C
      import :: PF_vgrid_consts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0        !< The h-point box of the whole column,
                                                            !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0        !< The B-grid-index box of the whole column,
                                                            !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxU0        !< The u-point box of the whole column,
                                                            !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxV0        !< The v-point box of the whole column,
                                                            !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface     !< h-points on both sides of the u and v faces,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(Box_C), intent(in)                :: bxHbuf      !< h-points beside the faces in the mixed and buffer
                                                            !! layers,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
      type(Box_C), intent(in)                :: bxHisop     !< h-points beside the faces in the interior layers,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
      type(RealArray_C), intent(in)          :: h           !< Layer thickness [H ~> m].
      type(PressureForce_tv_C), intent(in)   :: tv          !< Thermodynamic variables.
      type(RealArray_C), intent(inout)       :: PFu         !< Zonal acceleration due to pressure gradients
                                                            !! (equal to -dM/dx) [L T-2 ~> m s-2].
      type(RealArray_C), intent(inout)       :: PFv         !< Meridional acceleration due to pressure gradients
                                                            !! (equal to -dM/dy) [L T-2 ~> m s-2].
      type(grid_core_C), intent(in)          :: Gcore       !< Persistent copies of the core ocean grid fields
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid       !< The vertical grid constants
      type(PF_Mont_opts_CS_C), intent(in)    :: CS          !< Montgomery potential PGF options
      type(RealArray_C), intent(inout)       :: PFu_bc_diag !< Zonal accelerations due to
                                                            !! pressure gradients deriving from density
                                                            !! gradients within layers [L T-2 ~> m s-2].
      type(RealArray_C), intent(inout)       :: PFv_bc_diag !< Meridional accelerations due
                                                            !! to pressure gradients deriving from density
                                                            !! gradients within layers [L T-2 ~> m s-2].
      type(RealArray_C), intent(in)          :: p_atm       !< The pressure at the ice-ocean or
                                                            !! atmosphere-ocean [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(in)          :: e_sal       !< The bottom geopotential anomaly due to self-attraction
                                                            !! and loading [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tide_eq   !< Bottom geopotential anomaly due to tidal forces from
                                                            !! astronomical sources
                                                            !! [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tide_sal  !< Bottom geopotential anomaly due to harmonic
                                                            !! self-attraction and loading
                                                            !! specific to tides, in depth units [Z ~> m].
      type(RealArray_C), intent(inout)       :: pbce        !< The baroclinic pressure anomaly in
                                                            !! each layer due to free surface height anomalies
                                                            !! [L2 T-2 H-1 ~> m s-2].
      type(RealArray_C), intent(inout)       :: eta         !< Free surface height [H ~> m].
    end subroutine turbotmp_pressureforce_mont_bouss_bridge

    !> Bridge for the PressureForce_Mont_nonBouss subroutine
    subroutine turbotmp_pressureforce_mont_nonbouss_bridge(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, &
                                                           bxHhalo, h, tv, PFu, PFv, Gcore, vgrid, Domain, Z_to_m, CS, &
                                                           sal_opts, SAL_CSp, PFu_bc_diag, PFv_bc_diag, p_atm, e_sal, &
                                                           e_tide_eq, e_tide_sal, pbce, eta) bind(C)
      use iso_c_binding, only : c_double, c_ptr
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      use MOM_grid_containers, only : grid_core_C
      use MOM_density_integrals, only : PressureForce_tv_C
      use MOM_self_attr_load, only : SAL_scalar_CS_C
      import :: PF_Mont_opts_CS_C
      import :: PF_vgrid_consts_CS_C
      implicit none
      type(Box_C), intent(in)                :: bxH0        !< The h-point box of the whole column,
                                                            !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxQ0        !< The B-grid-index box of the whole column,
                                                            !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxU0        !< The u-point box of the whole column,
                                                            !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)                :: bxV0        !< The v-point box of the whole column,
                                                            !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)                :: bxHface     !< h-points on both sides of the u and v faces,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(Box_C), intent(in)                :: bxHintI     !< Interior interfaces, [is:ie, js:je, ks+1:ke]
      type(Box_C), intent(in)                :: bxHbuf      !< h-points beside the faces in the mixed and buffer
                                                            !! layers,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
      type(Box_C), intent(in)                :: bxHisop     !< h-points beside the faces in the interior
                                                            !! layers,
                                                            !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
      type(Box_C), intent(in)                :: bxHhalo     !< h-points with a halo of one point,
                                                            !! [is-1:ie+1, js-1:je+1, ks:ke]
      type(RealArray_C), intent(in)          :: h           !< Layer thickness, [H ~> kg m-2].
      type(PressureForce_tv_C), intent(in)   :: tv          !< Thermodynamic variables.
      type(RealArray_C), intent(inout)       :: PFu         !< Zonal acceleration due to pressure gradients
                                                            !! (equal to -dM/dx) [L T-2 ~> m s-2].
      type(RealArray_C), intent(inout)       :: PFv         !< Meridional acceleration due to pressure gradients
                                                            !! (equal to -dM/dy) [L T-2 ~> m s-2].
      type(grid_core_C), intent(in)          :: Gcore       !< Persistent copies of the core ocean grid fields
      type(PF_vgrid_consts_CS_C), intent(in) :: vgrid       !< The vertical grid constants
      type(c_ptr), intent(in), value         :: Domain      !< The ocean model domain,
                                                            !! passed whole to calc_SAL
      real(c_double), intent(in), value      :: Z_to_m      !< Converts depths to m in calc_SAL's
                                                            !! reproducing sums [m Z-1 ~> 1]
      type(PF_Mont_opts_CS_C), intent(in)    :: CS          !< Montgomery potential PGF options
      type(SAL_scalar_CS_C), intent(in)      :: sal_opts    !< SAL options and reference bottom pressure
      type(c_ptr), intent(in), value         :: SAL_CSp     !< SAL control structure
      type(RealArray_C), intent(inout)       :: PFu_bc_diag !< Zonal accelerations due to
                                                            !! pressure gradients deriving from density
                                                            !! gradients within layers [L T-2 ~> m s-2].
      type(RealArray_C), intent(inout)       :: PFv_bc_diag !< Meridional accelerations due
                                                            !! to pressure gradients deriving from density
                                                            !! gradients within layers [L T-2 ~> m s-2].
      type(RealArray_C), intent(in)          :: p_atm       !< The pressure at the ice-ocean or
                                                            !! atmosphere-ocean [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(inout)       :: e_sal       !< Bottom geopotential anomaly due to self-attraction and
                                                            !! loading [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tide_eq   !< Bottom geopotential anomaly due to tidal forces from
                                                            !! astronomical sources [Z ~> m].
      type(RealArray_C), intent(in)          :: e_tide_sal  !< Bottom geopotential anomaly due to harmonic
                                                            !! self-attraction and loading
                                                            !! specific to tides [Z ~> m].
      type(RealArray_C), intent(inout)       :: pbce        !< The baroclinic pressure anomaly in
                                                            !! each layer due to free surface height anomalies,
                                                            !! [L2 T-2 H-1 ~> m s-2 or m4 kg-1 s-2].
      type(RealArray_C), intent(inout)       :: eta         !< The total column mass used to calculate
                                                            !! PFu and PFv [H ~> kg m-2].
    end subroutine turbotmp_pressureforce_mont_nonbouss_bridge
  end interface

contains

!> Converts a PF_Mont_opts_CS to its bind(C) mirror.
function PF_Mont_opts_CS_to_c(opts) result(cdesc)
  type(PF_Mont_opts_CS), intent(in) :: opts !< Options to convert
  type(PF_Mont_opts_CS_C) :: cdesc !< bind(C) mirror of opts
  cdesc%calculate_SAL = opts%calculate_SAL
  cdesc%tides = opts%tides
  cdesc%Rho0 = opts%Rho0
  cdesc%GFS_scale = opts%GFS_scale
end function PF_Mont_opts_CS_to_c

!> Records the members of a PF_Mont_opts_CS in a capture file, with names starting with prefix.
subroutine record_PF_Mont_opts_CS(rec, prefix, opts)
  type(io_recorder),    intent(inout) :: rec    !< The capture file being written
  character(len=*),     intent(in)    :: prefix !< The start of each record name
  type(PF_Mont_opts_CS), intent(in)    :: opts   !< The options to record

  call rec%add(prefix//"_calculate_SAL", opts%calculate_SAL)
  call rec%add(prefix//"_tides", opts%tides)
  call rec%add(prefix//"_Rho0", opts%Rho0)
  call rec%add(prefix//"_GFS_scale", opts%GFS_scale)
end subroutine record_PF_Mont_opts_CS

!> Fills a PF_vgrid_consts_CS from the vertical grid, including persistent copies of Rlay and g_prime.
subroutine PF_vgrid_consts_build(vgrid, GV)
  type(PF_vgrid_consts_CS), intent(inout) :: vgrid !< The vertical grid constants to fill
  type(verticalGrid_type),  intent(in)    :: GV    !< Ocean vertical grid structure

  vgrid%g_Earth = GV%g_Earth
  vgrid%Rho0 = GV%Rho0
  vgrid%H_to_Z = GV%H_to_Z
  vgrid%Z_to_H = GV%Z_to_H
  vgrid%H_to_RZ = GV%H_to_RZ
  vgrid%H_subroundoff = GV%H_subroundoff
  vgrid%dZ_subroundoff = GV%dZ_subroundoff
  vgrid%nk_rho_varies = GV%nk_rho_varies
  vgrid%semi_Boussinesq = GV%semi_Boussinesq
  call vgrid%Rlay_a%alloc(lb=LBOUND(GV%Rlay), ub=UBOUND(GV%Rlay), source=GV%Rlay)
  call vgrid%g_prime_a%alloc(lb=LBOUND(GV%g_prime), ub=UBOUND(GV%g_prime), source=GV%g_prime)
end subroutine PF_vgrid_consts_build

!> Converts a PF_vgrid_consts_CS to its bind(C) mirror.
#ifdef _TIM
function PF_vgrid_consts_CS_to_c(vgrid) result(cdesc)
  type(PF_vgrid_consts_CS), target, intent(in) :: vgrid !< The vertical grid constants to convert
  type(PF_vgrid_consts_CS_C) :: cdesc !< bind(C) mirror of vgrid
  cdesc%g_Earth = vgrid%g_Earth
  cdesc%Rho0 = vgrid%Rho0
  cdesc%H_to_Z = vgrid%H_to_Z
  cdesc%Z_to_H = vgrid%Z_to_H
  cdesc%H_to_RZ = vgrid%H_to_RZ
  cdesc%H_subroundoff = vgrid%H_subroundoff
  cdesc%dZ_subroundoff = vgrid%dZ_subroundoff
  cdesc%nk_rho_varies = vgrid%nk_rho_varies
  cdesc%semi_Boussinesq = vgrid%semi_Boussinesq
  cdesc%Rlay_a = vgrid%Rlay_a%to_c()
  cdesc%g_prime_a = vgrid%g_prime_a%to_c()
end function PF_vgrid_consts_CS_to_c
#endif

!> Records the scalar members of a PF_vgrid_consts_CS and whether its arrays are allocated (with an
!! empty suffix), or the values of the allocated arrays (with a non-empty suffix), in a capture file.
subroutine record_PF_vgrid_consts_CS(rec, prefix, vgrid, suffix)
  type(io_recorder),        intent(inout) :: rec    !< The capture file being written
  character(len=*),         intent(in)    :: prefix !< The start of each record name
  type(PF_vgrid_consts_CS), intent(in)    :: vgrid  !< The vertical grid constants to record
  character(len=*),         intent(in)    :: suffix !< The end of each value record name, or empty to
                                                    !! record the scalars and which arrays are allocated

  if (len(suffix) == 0) then
    call rec%add(prefix//"_g_Earth", vgrid%g_Earth)
    call rec%add(prefix//"_Rho0", vgrid%Rho0)
    call rec%add(prefix//"_H_to_Z", vgrid%H_to_Z)
    call rec%add(prefix//"_Z_to_H", vgrid%Z_to_H)
    call rec%add(prefix//"_H_to_RZ", vgrid%H_to_RZ)
    call rec%add(prefix//"_H_subroundoff", vgrid%H_subroundoff)
    call rec%add(prefix//"_dZ_subroundoff", vgrid%dZ_subroundoff)
    call rec%add(prefix//"_nk_rho_varies", vgrid%nk_rho_varies)
    call rec%add(prefix//"_semi_Boussinesq", vgrid%semi_Boussinesq)
    call rec%add(prefix//"_Rlay_a_allocated", vgrid%Rlay_a%associated())
    call rec%add(prefix//"_g_prime_a_allocated", vgrid%g_prime_a%associated())
  else
    if (vgrid%Rlay_a%associated()) call rec%add(prefix//"_Rlay_a"//suffix, vgrid%Rlay_a)
    if (vgrid%g_prime_a%associated()) call rec%add(prefix//"_g_prime_a"//suffix, vgrid%g_prime_a)
  endif
end subroutine record_PF_vgrid_consts_CS

!> \brief Non-Boussinesq Montgomery-potential form of pressure gradient
!!
!! Determines the acceleration due to pressure forces in a
!! non-Boussinesq fluid using the compressibility compensated (if appropriate)
!! Montgomery-potential form described in Hallberg (Ocean Mod., 2005).
!!
!! To work, the following fields must be set outside of the usual (is:ie,js:je)
!! range before this subroutine is called:
!!   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
subroutine PressureForce_Mont_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, &
                                       h_a, tv_a, PFu_a, PFv_a, Gcore, vgrid, Domain, Z_to_m, CS, sal_opts, SAL_CSp, &
                                       PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, e_tide_sal_a, &
                                       pbce_a, eta_a)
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
  type(Box_t),                                intent(in)  :: bxHhalo !< h-points with a halo of one point,
                                                                     !! [is-1:ie+1, js-1:je+1, ks:ke]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_to_m !< Converts depths to m in calc_SAL's
                                                                  !! reproducing sums [m Z-1 ~> 1]
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness, [H ~> kg m-2].
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables.
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration due to pressure gradients
                                                                 !! (equal to -dM/dx) [L T-2 ~> m s-2].
  type(RealArray_t),                         intent(inout) :: PFv_a !< Meridional acceleration due to pressure gradients
                                                                 !! (equal to -dM/dy) [L T-2 ~> m s-2].
  type(PF_Mont_opts_CS),                      intent(in)  :: CS  !< Montgomery potential PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  type(RealArray_t),                          intent(inout) :: PFu_bc_diag_a !< Zonal accelerations due to
                                                                 !! pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: PFv_bc_diag_a !< Meridional accelerations due
                                                                 !! to pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean or
                                                                 !! atmosphere-ocean [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_a     !< Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_eq_a !< Bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_sal_a  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: pbce_a !< The baroclinic pressure anomaly in
                                                                 !! each layer due to free surface height anomalies,
                                                                 !! [L2 T-2 H-1 ~> m s-2 or m4 kg-1 s-2].
  type(RealArray_t),                          intent(inout) :: eta_a !< The total column mass used to calculate
                                                                 !! PFu and PFv [H ~> kg m-2].
  ! Local variables
  real, dimension(:,:), contiguous, pointer :: bathyT ! Gcore%bathyT viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: meanSL ! Gcore%meanSL viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: IdxCu ! Gcore%IdxCu viewed as an array [L-1 ~> m-1]
  real, dimension(:,:), contiguous, pointer :: IdyCv ! Gcore%IdyCv viewed as an array [L-1 ~> m-1]
  real, dimension(:), contiguous, pointer :: Rlay ! vgrid%Rlay_a viewed as an array [R ~> kg m-3]
  type(RealArray_t) :: SSH_a ! The container holding SSH
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)) :: &
    M             ! The Montgomery potential, M = (p/rho + gz)  [L2 T-2 ~> m2 s-2].
  real, dimension(:,:,:), contiguous, pointer :: &
    alpha_star, & ! Compression adjusted specific volume [R-1 ~> m3 kg-1].
    dz_geo        !   The change in geopotential across a layer [L2 T-2 ~> m2 s-2].
  real, dimension(:,:,:), contiguous, pointer :: &
    p ! Interface pressure [R L2 T-2 ~> Pa].
                ! p may be adjusted (with a nonlinear equation of state) so that
                ! its derivative compensates for the adiabatic compressibility
                ! in seawater, but p will still be close to the pressure.
  real, dimension(:,:,:), pointer :: &
    T_tmp, &    ! Temporary array of temperatures where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [C ~> degC].
    S_tmp       ! Temporary array of salinities where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [S ~> ppt].

  real, dimension(h_a%lb(1):h_a%ub(1)) :: Rho_cv_BL  ! The coordinate potential density in the
                  ! deepest variable density near-surface layer [R ~> kg m-3].

  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) :: &
    dM, &         !   A barotropic correction to the Montgomery potentials to enable the use
                  ! of a reduced gravity form of the equations [L2 T-2 ~> m2 s-2].
    dp_star, &    ! Layer thickness after compensation for compressibility [R L2 T-2 ~> Pa].
    geopot_bot    !   Bottom geopotential relative to a temporally fixed reference value,
                  ! including any tidal contributions [L2 T-2 ~> m2 s-2].
  real, dimension(:,:), contiguous, pointer :: &
    SSH           ! The sea surface height anomaly, in depth units [Z ~> m].
  real :: p_ref(h_a%lb(1):h_a%ub(1))     !   The pressure used to calculate the coordinate
                             ! density [R L2 T-2 ~> Pa] (usually 2e7 Pa = 2000 dbar).
  real :: rho_in_situ(h_a%lb(1):h_a%ub(1)) !In-situ density of a layer [R ~> kg m-3].
  real :: PFu_bc, PFv_bc     ! The pressure gradient force due to along-layer
                             ! compensated density gradients [L T-2 ~> m s-2]
  real :: dp_neglect         ! A thickness that is so small it is usually lost
                             ! in roundoff and can be neglected [R L2 T-2 ~> Pa].
  real, dimension(:,:), pointer :: p_atm ! p_atm_a viewed as an array [R L2 T-2 ~> Pa]
  type(RealArray_t) :: p_a, alpha_star_a ! The containers holding p and alpha_star
  type(RealArray_t) :: dz_geo_a ! The container holding dz_geo
  type(RealArray_t) :: intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a ! Left unallocated: the
                       ! int_specific_vol_dp_TR arrays that are not used here
  real, dimension(:,:), pointer :: eta ! eta_a viewed as an array [H ~> kg m-2]
  real, dimension(:,:,:), pointer :: PFu_bc_diag ! PFu_bc_diag_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), pointer :: PFv_bc_diag ! PFv_bc_diag_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: h ! h_a viewed as an array [H ~> kg m-2]
  real, dimension(:,:,:), contiguous, pointer :: PFu ! PFu_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: PFv ! PFv_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:), contiguous, pointer :: e_sal ! e_sal_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tide_eq ! e_tide_eq_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tide_sal ! e_tide_sal_a viewed as an array [Z ~> m]
  logical :: use_p_atm       ! If true, use the atmospheric pressure.
  logical :: use_EOS         ! If true, density is calculated from T & S using an equation of state.
  logical :: is_split        ! A flag indicating whether the pressure gradient terms are to be
                             ! split into barotropic and baroclinic pieces.
  type(PressureForce_tv_type), target :: tv_tmp_a ! A structure of temporary T & S.
  type(PressureForce_tv_type), pointer :: tv_use ! tv_tmp_a, or tv_a when no layers are replaced.
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S, &        ! The salinity in tv_a [S ~> ppt].
    T_use, &    ! T_tmp, or T when no layers are replaced [C ~> degC].
    S_use       ! S_tmp, or S when no layers are replaced [S ~> ppt].

  real :: I_gEarth           ! The inverse of g_Earth [T2 Z L-2 ~> s2 m-1]
!  real :: dalpha
  real :: Pa_to_H     ! A factor to convert from R L2 T-2 to the thickness units (H)
                      ! [H T2 R-1 L-2 ~> m2 s2 kg-1 or s2 m-1].
  real :: alpha_Lay(bxH0%idxS(3):bxH0%idxE(3)) ! The specific volume of each layer [R-1 ~> m3 kg-1].
  real :: dalpha_int(bxH0%idxS(3):bxH0%idxE(3)+1) ! The change in specific volume across each
                             ! interface [R-1 ~> m3 kg-1].
  integer, dimension(2) :: EOSdom ! The computational domain for the equation of state
  integer :: is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, nkmb
  integer :: i, j, k
  is = bxH0%idxS(1) ; ie = bxH0%idxE(1) ; js = bxH0%idxS(2) ; je = bxH0%idxE(2) ; nz = bxH0%idxE(3)
  nkmb=vgrid%nk_rho_varies
  Isq = bxQ0%idxS(1) ; Ieq = bxQ0%idxE(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2)
  EOSdom(1) = Isq - (h_a%lb(1)-1) ;  EOSdom(2) = bxH0%idxE(1)+1 - (h_a%lb(1)-1)

  call h_a%view(h)
  call Gcore%bathyT%view(bathyT)
  call Gcore%meanSL%view(meanSL)
  call Gcore%IdxCu%view(IdxCu)
  call Gcore%IdyCv%view(IdyCv)
  call vgrid%Rlay_a%view(Rlay)
  call PFu_a%view(PFu)
  call PFv_a%view(PFv)
  call e_sal_a%view(e_sal)
  call e_tide_eq_a%view(e_tide_eq)
  call e_tide_sal_a%view(e_tide_sal)
  nullify(p_atm, eta, PFu_bc_diag, PFv_bc_diag)
  if (p_atm_a%associated()) call p_atm_a%view(p_atm)
  if (eta_a%associated()) call eta_a%view(eta)
  if (PFu_bc_diag_a%associated()) call PFu_bc_diag_a%view(PFu_bc_diag)
  if (PFv_bc_diag_a%associated()) call PFv_bc_diag_a%view(PFv_bc_diag)
  use_p_atm = associated(p_atm)
  is_split = pbce_a%associated()
  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S, T_use, S_use, T_tmp, S_tmp)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  tv_use => tv_tmp_a
  call p_a%allocView(p, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)+1])
  call alpha_star_a%allocView(alpha_star, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call dz_geo_a%allocView(dz_geo, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])
  call SSH_a%allocView(SSH, lb=[h_a%lb(1),h_a%lb(2)], ub=[h_a%ub(1),h_a%ub(2)])

  I_gEarth = 1.0 / vgrid%g_Earth
  dp_neglect = vgrid%g_Earth * vgrid%H_to_RZ * vgrid%H_subroundoff
  do concurrent (k=bxH0%idxS(3):bxH0%idxE(3))
    alpha_Lay(k) = 1.0 / (Rlay(k)) ; enddo
  do concurrent (k=bxHintI%idxS(3):bxHintI%idxE(3))
    dalpha_int(K) = alpha_Lay(k-1) - alpha_Lay(k) ; enddo

  if (use_p_atm) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      p(i,j,1) = p_atm(i,j) ; enddo
  else
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      p(i,j,1) = 0.0 ; enddo
  endif
  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
    do k=1,nz ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
    p(i,j,K+1) = p(i,j,K) + vgrid%g_Earth * vgrid%H_to_RZ * h(i,j,k)
  enddo ; enddo ; enddo

  if (eta_a%associated()) then
    Pa_to_H = 1.0 / (vgrid%g_Earth * vgrid%H_to_RZ)
    if (use_p_atm) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = (p(i,j,nz+1) - p_atm(i,j)) * Pa_to_H ! eta has the same units as h.
      enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = p(i,j,nz+1) * Pa_to_H ! eta has the same units as h.
      enddo
    endif
  endif

  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
    geopot_bot(i,j) = -vgrid%g_Earth * bathyT(i,j)
  enddo

  ! Calculate and add the self-attraction and loading geopotential anomaly.
  if (CS%calculate_SAL) then
    !   Determine the sea surface height anomalies, to enable the calculation
    ! of self-attraction and loading.
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      SSH(i,j) = min(-bathyT(i,j) - meanSL(i,j), 0.0)
    enddo
    if (use_EOS) then
      call int_specific_vol_dp_TR(bxH0, bxQ0, bxU0, bxV0, bxHhalo, tv_a%T_a, tv_a%S_a, p_a, 0.0, tv_a%eqn_of_state, &
                                  dz_geo_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a=bathyP_a, P_surf_a=P_surf_a, &
                                  dP_tiny=0.0, MassWghtInterp=0, MassWghtInterpVanOnly=.false., p_nv=0.0)
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
        do k=1,nz ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        SSH(i,j) = SSH(i,j) + I_gEarth * dz_geo(i,j,k)
      enddo ; enddo ; enddo
    else
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
        do k=1,nz ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        SSH(i,j) = SSH(i,j) + vgrid%H_to_RZ * h(i,j,k) * alpha_Lay(k)
      enddo ; enddo ; enddo
    endif

    call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      geopot_bot(i,j) = geopot_bot(i,j) - vgrid%g_Earth*e_sal(i,j)
    enddo
  endif

  ! Calculate and add the tidal geopotential anomaly.
  if (CS%tides) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      geopot_bot(i,j) = geopot_bot(i,j) - vgrid%g_Earth*(e_tide_eq(i,j) + e_tide_sal(i,j))
    enddo
  endif

  if (use_EOS) then
    !   Calculate in-situ specific volumes (alpha_star).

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
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        p_ref(i) = 0 ; enddo
    endif
    !$OMP parallel do default(shared) private(rho_in_situ)
    do k=1,nz ; do j=Jsq,Jeq+1
      call calculate_density(T_use(:,j,k), S_use(:,j,k), p_ref, rho_in_situ, &
                             tv_a%eqn_of_state, EOSdom)
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        alpha_star(i,j,k) = 1.0 / rho_in_situ(i) ; enddo
    enddo ; enddo
  endif                                               ! use_EOS

  if (use_EOS) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,nz) = geopot_bot(i,j) + p(i,j,nz+1) * alpha_star(i,j,nz)
      enddo
      do k=nz-1,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,k) = M(i,j,k+1) + p(i,j,K+1) * (alpha_star(i,j,k) - alpha_star(i,j,k+1))
      enddo ; enddo
    enddo
  else ! not use_EOS
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,nz) = geopot_bot(i,j) + p(i,j,nz+1) * alpha_Lay(nz)
      enddo
      do k=nz-1,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,k) = M(i,j,k+1) + p(i,j,K+1) * dalpha_int(K+1)
      enddo ; enddo
    enddo
  endif ! use_EOS

  if (CS%GFS_scale < 1.0) then
    ! Adjust the Montgomery potential to make this a reduced gravity model.
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      dM(i,j) = (CS%GFS_scale - 1.0) * M(i,j,1)
    enddo
    do concurrent (k=bxHface%idxS(3):bxHface%idxE(3), j=bxHface%idxS(2):bxHface%idxE(2), &
                   i=bxHface%idxS(1):bxHface%idxE(1))
      M(i,j,k) = M(i,j,k) + dM(i,j)
    enddo

    !   Could instead do the following, to avoid taking small differences
    ! of large numbers...
!   do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
!     M(i,j,1) = CS%GFS_scale * M(i,j,1)
!   enddo ; enddo
!   if (use_EOS) then
!     do k=2,nz ; do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
!       M(i,j,k) = M(i,j,k-1) - p(i,j,K) * (alpha_star(i,j,k-1) - alpha_star(i,j,k))
!     enddo ; enddo ; enddo
!   else ! not use_EOS
!     do k=2,nz ; do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
!        M(i,j,k) = M(i,j,k-1) - p(i,j,K) * dalpha_int(K)
!     enddo ; enddo ; enddo
!   endif ! use_EOS

  endif

  ! Note that ddM/dPb = alpha_star(i,j,1)
  if (pbce_a%associated()) then
    call Set_pbce_nonBouss(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_use, vgrid, CS%GFS_scale, pbce_a, alpha_star_a)
  endif

!    Calculate the pressure force. On a Cartesian grid,
!      PFu = - dM/dx   and  PFv = - dM/dy.
  if (use_EOS) then
    !$OMP parallel do default(shared) private(dp_star,PFu_bc,PFv_bc)
    do k=1,nz
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        dp_star(i,j) = (p(i,j,K+1) - p(i,j,K)) + dp_neglect
      enddo
      do j=js,je ; do I=Isq,Ieq
        ! PFu_bc = p* grad alpha*
        PFu_bc = (alpha_star(i+1,j,k) - alpha_star(i,j,k)) * (IdxCu(I,j) * &
            ((dp_star(i,j)*dp_star(i+1,j) + ((p(i,j,K)*dp_star(i+1,j)) + (p(i+1,j,K)*dp_star(i,j)))) / &
             (dp_star(i,j) + dp_star(i+1,j))))
        PFu(I,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(I,j) + PFu_bc
        if (associated(PFu_bc_diag)) PFu_bc_diag(i,j,k) = PFu_bc
      enddo ; enddo
      do J=Jsq,Jeq ; do i=is,ie
        PFv_bc = (alpha_star(i,j+1,k) - alpha_star(i,j,k)) * (IdyCv(i,J) * &
            ((dp_star(i,j)*dp_star(i,j+1) + ((p(i,j,K)*dp_star(i,j+1)) + (p(i,j+1,K)*dp_star(i,j)))) / &
             (dp_star(i,j) + dp_star(i,j+1))))
        PFv(i,J,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,J) + PFv_bc
        if (associated(PFv_bc_diag)) PFv_bc_diag(i,j,k) = PFv_bc
      enddo ; enddo
    enddo ! k-loop
  else ! .not. use_EOS
    do concurrent (k=bxH0%idxS(3):bxH0%idxE(3))
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
        PFu(I,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(I,j)
      enddo
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
        PFv(i,J,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,J)
      enddo
    enddo
  endif ! use_EOS

  call tv_tmp_a%free()
  call p_a%free() ; call alpha_star_a%free() ; call dz_geo_a%free() ; call SSH_a%free()
end subroutine PressureForce_Mont_nonBouss_fortran

!> Runs PressureForce_Mont_nonBouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the PRESSUREFORCE_MONT_NONBOUSS_MODE environment variable.
subroutine PressureForce_Mont_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, h_a, tv_a, &
                                       PFu_a, PFv_a, Gcore, vgrid, Domain, Z_to_m, CS, sal_opts, SAL_CSp, &
                                       PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, e_tide_sal_a, &
                                       pbce_a, eta_a)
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
  type(Box_t),                                intent(in)  :: bxHhalo !< h-points with a halo of one point,
                                                                     !! [is-1:ie+1, js-1:je+1, ks:ke]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(MOM_domain_type),                    pointer, intent(in) :: Domain !< The ocean model domain,
                                                                          !! passed whole to calc_SAL
  real,                                     intent(in)  :: Z_to_m !< Converts depths to m in calc_SAL's
                                                                  !! reproducing sums [m Z-1 ~> 1]
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness, [H ~> kg m-2].
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables.
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration due to pressure gradients
                                                                 !! (equal to -dM/dx) [L T-2 ~> m s-2].
  type(RealArray_t),                         intent(inout) :: PFv_a !< Meridional acceleration due to pressure gradients
                                                                 !! (equal to -dM/dy) [L T-2 ~> m s-2].
  type(PF_Mont_opts_CS),                      intent(in)  :: CS  !< Montgomery potential PGF options
  type(SAL_scalar_CS),                        intent(in)  :: sal_opts !< SAL options and reference bottom pressure
  type(SAL_CS),                               pointer     :: SAL_CSp !< SAL control structure
  type(RealArray_t),                          intent(inout) :: PFu_bc_diag_a !< Zonal accelerations due to
                                                                 !! pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: PFv_bc_diag_a !< Meridional accelerations due
                                                                 !! to pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean or
                                                                 !! atmosphere-ocean [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(inout) :: &
    e_sal_a     !< Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_eq_a !< Bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_sal_a  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides [Z ~> m].
  type(RealArray_t),                          intent(inout) :: pbce_a !< The baroclinic pressure anomaly in
                                                                 !! each layer due to free surface height anomalies,
                                                                 !! [L2 T-2 H-1 ~> m s-2 or m4 kg-1 s-2].
  type(RealArray_t),                          intent(inout) :: eta_a !< The total column mass used to calculate
                                                                 !! PFu and PFv [H ~> kg m-2].
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHintI_c, bxHbuf_c, bxHisop_c, bxHhalo_c
  type(RealArray_C)  :: h_c, PFu_c, PFv_c, PFu_bc_diag_c, PFv_bc_diag_c, p_atm_c, e_sal_c, e_tide_eq_c, e_tide_sal_c, &
                        pbce_c, eta_c
  type(c_ptr)        :: Domain_c, SAL_CSp_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(PF_Mont_opts_CS_C) :: CS_cdesc
  type(SAL_scalar_CS_C) :: sal_opts_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "pressureforce_mont_nonbouss"
  mode = getenv_mode("PRESSUREFORCE_MONT_NONBOUSS_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxHhalo", bxHhalo)
        call rec%add("_h", h_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call rec%add("_PFu_before", PFu_a)
        call rec%add("_PFv_before", PFv_a)
        call rec%add("_bathyT", Gcore%bathyT)
        call rec%add("_IdxCu", Gcore%IdxCu)
        call rec%add("_IdyCv", Gcore%IdyCv)
        call rec%add("_meanSL", Gcore%meanSL)
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call rec%add("_Domain_associated", associated(Domain))
        call rec%add("_Z_to_m", Z_to_m)
        call record_PF_Mont_opts_CS(rec, "_CS", CS)
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "")
        call record_SAL_scalar_CS(rec, "_sal_opts", sal_opts, "_before")
        call rec%add("_SAL_CSp_associated", associated(SAL_CSp))
        call rec%add("_PFu_bc_diag_before", PFu_bc_diag_a)
        call rec%add("_PFv_bc_diag_before", PFv_bc_diag_a)
        call rec%add("_p_atm", p_atm_a)
        call rec%add("_e_sal_before", e_sal_a)
        call rec%add("_e_tide_eq", e_tide_eq_a)
        call rec%add("_e_tide_sal", e_tide_sal_a)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_eta_before", eta_a)
      endif

      call PressureForce_Mont_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, &
                                               h_a, tv_a, PFu_a, PFv_a, Gcore, vgrid, Domain, Z_to_m, CS, sal_opts, &
                                               SAL_CSp, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, &
                                               e_tide_sal_a, pbce_a, eta_a)

      if (capture) then
        call rec%add("_PFu_after", PFu_a)
        call rec%add("_PFv_after", PFv_a)
        call rec%add("_PFu_bc_diag_after", PFu_bc_diag_a)
        call rec%add("_PFv_bc_diag_after", PFv_bc_diag_a)
        call rec%add("_e_sal_after", e_sal_a)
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
      bxHhalo_c = bxHhalo%to_c()
      h_c = h_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      PFu_c = PFu_a%to_c()
      PFv_c = PFv_a%to_c()
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      if (associated(Domain)) then
        Domain_c = c_loc(Domain)
      else
        Domain_c = c_null_ptr
      endif
      CS_cdesc = PF_Mont_opts_CS_to_c(CS)
      sal_opts_cdesc = SAL_scalar_CS_to_c(sal_opts)
      if (associated(SAL_CSp)) then
        SAL_CSp_c = c_loc(SAL_CSp)
      else
        SAL_CSp_c = c_null_ptr
      endif
      PFu_bc_diag_c = PFu_bc_diag_a%to_c()
      PFv_bc_diag_c = PFv_bc_diag_a%to_c()
      p_atm_c = p_atm_a%to_c()
      e_sal_c = e_sal_a%to_c()
      e_tide_eq_c = e_tide_eq_a%to_c()
      e_tide_sal_c = e_tide_sal_a%to_c()
      pbce_c = pbce_a%to_c()
      eta_c = eta_a%to_c()
      call turbotmp_pressureforce_mont_nonbouss_bridge(bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHintI_c, bxHbuf_c, &
                                                       bxHisop_c, bxHhalo_c, h_c, tv_cdesc, PFu_c, PFv_c, Gcore%C, &
                                                       vgrid_cdesc, Domain_c, Z_to_m, CS_cdesc, sal_opts_cdesc, &
                                                       SAL_CSp_c, PFu_bc_diag_c, PFv_bc_diag_c, p_atm_c, e_sal_c, &
                                                       e_tide_eq_c, e_tide_sal_c, pbce_c, eta_c)
#endif

    case default
      call PressureForce_Mont_nonBouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHintI, bxHbuf, bxHisop, bxHhalo, &
                                               h_a, tv_a, PFu_a, PFv_a, Gcore, vgrid, Domain, Z_to_m, CS, sal_opts, &
                                               SAL_CSp, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, &
                                               e_tide_sal_a, pbce_a, eta_a)

  end select

end subroutine PressureForce_Mont_nonBouss

!> \brief Boussinesq Montgomery-potential form of pressure gradient
!!
!! Determines the acceleration due to pressure forces.
!!
!! To work, the following fields must be set outside of the usual (is:ie,js:je)
!! range before this subroutine is called:
!!   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
subroutine PressureForce_Mont_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h_a, tv_a, PFu_a, PFv_a, &
                                    Gcore, vgrid, CS, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, &
                                    e_tide_sal_a, pbce_a, eta_a)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                              !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                              !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                              intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                  !! layers,
                                                                  !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                              intent(in)  :: bxHisop !< h-points beside the faces in the interior layers,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> m].
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables.
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration due to pressure gradients
                                                                 !! (equal to -dM/dx) [L T-2 ~> m s-2].
  type(RealArray_t),                         intent(inout) :: PFv_a !< Meridional acceleration due to pressure gradients
                                                                 !! (equal to -dM/dy) [L T-2 ~> m s-2].
  type(PF_Mont_opts_CS),                      intent(in)  :: CS  !< Montgomery potential PGF options
  type(RealArray_t),                          intent(inout) :: PFu_bc_diag_a !< Zonal accelerations due to
                                                                 !! pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: PFv_bc_diag_a !< Meridional accelerations due
                                                                 !! to pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean or
                                                                !! atmosphere-ocean [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(in)  :: &
    e_sal_a     !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_eq_a !< Bottom geopotential anomaly due to tidal forces from astronomical sources
                !! [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_sal_a  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides, in depth units [Z ~> m].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure anomaly in
                                                                !! each layer due to free surface height anomalies
                                                                !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: eta_a      !< Free surface height [H ~> m].
  ! Local variables
  real, dimension(:,:), contiguous, pointer :: bathyT ! Gcore%bathyT viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: IdxCu ! Gcore%IdxCu viewed as an array [L-1 ~> m-1]
  real, dimension(:,:), contiguous, pointer :: IdyCv ! Gcore%IdyCv viewed as an array [L-1 ~> m-1]
  real, dimension(:), contiguous, pointer :: Rlay ! vgrid%Rlay_a viewed as an array [R ~> kg m-3]
  real, dimension(:), contiguous, pointer :: g_prime ! vgrid%g_prime_a viewed as an array [L2 Z-1 T-2 ~> m s-2]
  real, dimension(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2),bxH0%idxS(3):bxH0%idxE(3)) :: &
    M           ! The Montgomery potential, M = (p/rho + gz) [L2 T-2 ~> m2 s-2].
  real, dimension(:,:,:), contiguous, pointer :: &
    rho_star    ! In-situ density divided by the derivative with depth of the
                ! corrected e times (G_Earth/Rho0) [L2 Z-1 T-2 ~> m s-2].
  real, dimension(:,:,:), contiguous, pointer :: e ! Interface height [Z ~> m].
                ! e may be adjusted (with a nonlinear equation of state) so that
                ! its derivative compensates for the adiabatic compressibility
                ! in seawater, but e will still be close to the interface depth.
  real, dimension(:,:,:), pointer :: &
    T_tmp, &    ! Temporary array of temperatures where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [C ~> degC].
    S_tmp       ! Temporary array of salinities where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [S ~> ppt].

  real :: Rho_cv_BL(h_a%lb(1):h_a%ub(1)) !   The coordinate potential density in
                ! the deepest variable density near-surface layer [R ~> kg m-3].
  real :: h_star(h_a%lb(1):h_a%ub(1),h_a%lb(2):h_a%ub(2)) ! Layer thickness after compensation
                             ! for compressibility [Z ~> m].
  real :: p_ref(h_a%lb(1):h_a%ub(1))     !   The pressure used to calculate the coordinate
                             ! density [R L2 T-2 ~> Pa] (usually 2e7 Pa = 2000 dbar).
  real :: I_Rho0             ! 1/Rho0 [R-1 ~> m3 kg-1].
  real :: G_Rho0             ! G_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1].
  real :: PFu_bc, PFv_bc     ! The pressure gradient force due to along-layer
                             ! compensated density gradients [L T-2 ~> m s-2]
  real :: dz_neglect         ! A vertical distance that is so small it is usually lost
                             ! in roundoff and can be neglected [Z ~> m].
  real, dimension(:,:), pointer :: p_atm ! p_atm_a viewed as an array [R L2 T-2 ~> Pa]
  type(RealArray_t) :: e_a, rho_star_a ! The containers holding e and rho_star
  real, dimension(:,:), pointer :: eta ! eta_a viewed as an array [H ~> m]
  real, dimension(:,:,:), pointer :: PFu_bc_diag ! PFu_bc_diag_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), pointer :: PFv_bc_diag ! PFv_bc_diag_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: h ! h_a viewed as an array [H ~> m]
  real, dimension(:,:,:), contiguous, pointer :: PFu ! PFu_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: PFv ! PFv_a viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:), contiguous, pointer :: e_sal ! e_sal_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tide_eq ! e_tide_eq_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: e_tide_sal ! e_tide_sal_a viewed as an array [Z ~> m]
  logical :: use_p_atm       ! If true, use the atmospheric pressure.
  logical :: use_EOS         ! If true, density is calculated from T & S using
                             ! an equation of state.
  logical :: is_split        ! A flag indicating whether the pressure
                             ! gradient terms are to be split into
                             ! barotropic and baroclinic pieces.
  type(PressureForce_tv_type), target :: tv_tmp_a ! A structure of temporary T & S.
  type(PressureForce_tv_type), pointer :: tv_use ! tv_tmp_a, or tv_a when no layers are replaced.
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S, &        ! The salinity in tv_a [S ~> ppt].
    T_use, &    ! T_tmp, or T when no layers are replaced [C ~> degC].
    S_use       ! S_tmp, or S when no layers are replaced [S ~> ppt].
  integer, dimension(2) :: EOSdom ! The computational domain for the equation of state
  integer :: is, ie, js, je, Isq, Ieq, Jsq, Jeq, nz, nkmb
  integer :: i, j, k

  is = bxH0%idxS(1) ; ie = bxH0%idxE(1) ; js = bxH0%idxS(2) ; je = bxH0%idxE(2) ; nz = bxH0%idxE(3)
  nkmb=vgrid%nk_rho_varies
  Isq = bxQ0%idxS(1) ; Ieq = bxQ0%idxE(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2)
  EOSdom(1) = Isq - (h_a%lb(1)-1) ;  EOSdom(2) = bxH0%idxE(1)+1 - (h_a%lb(1)-1)

  call h_a%view(h)
  call Gcore%bathyT%view(bathyT)
  call Gcore%IdxCu%view(IdxCu)
  call Gcore%IdyCv%view(IdyCv)
  call vgrid%Rlay_a%view(Rlay)
  call vgrid%g_prime_a%view(g_prime)
  call PFu_a%view(PFu)
  call PFv_a%view(PFv)
  call e_sal_a%view(e_sal)
  call e_tide_eq_a%view(e_tide_eq)
  call e_tide_sal_a%view(e_tide_sal)
  nullify(p_atm, eta, PFu_bc_diag, PFv_bc_diag)
  if (p_atm_a%associated()) call p_atm_a%view(p_atm)
  if (eta_a%associated()) call eta_a%view(eta)
  if (PFu_bc_diag_a%associated()) call PFu_bc_diag_a%view(PFu_bc_diag)
  if (PFv_bc_diag_a%associated()) call PFv_bc_diag_a%view(PFv_bc_diag)
  use_p_atm = associated(p_atm)
  is_split = pbce_a%associated()
  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S, T_use, S_use, T_tmp, S_tmp)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  tv_use => tv_tmp_a
  call e_a%allocView(e, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)+1])
  call rho_star_a%allocView(rho_star, lb=[h_a%lb(1),h_a%lb(2),bxH0%idxS(3)], ub=[h_a%ub(1),h_a%ub(2),bxH0%idxE(3)])

  dz_neglect = vgrid%dZ_subroundoff
  I_Rho0 = 1.0/CS%Rho0
  G_Rho0 = vgrid%g_Earth / vgrid%Rho0

  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
    e(i,j,nz+1) = -bathyT(i,j)
  enddo

  ! Calculate and add the self-attraction and loading geopotential anomaly.
  if (CS%calculate_SAL) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      e(i,j,nz+1) = e(i,j,nz+1) - e_sal(i,j)
    enddo
  endif

  ! Calculate and add the tidal geopotential anomaly.
  if (CS%tides) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      e(i,j,nz+1) = e(i,j,nz+1) - (e_tide_eq(i,j) + e_tide_sal(i,j))
    enddo
  endif

  do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
    do k=nz,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
    e(i,j,K) = e(i,j,K+1) + h(i,j,k)*vgrid%H_to_Z
  enddo ; enddo ; enddo

  if (use_EOS) then
!   Calculate in-situ densities (rho_star).

! With a bulk mixed layer, replace the T & S of any layers that are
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
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        p_ref(i) = 0.0 ; enddo
    endif

    ! This no longer includes any pressure dependency, since this routine
    ! will come down with a fatal error if there is any compressibility.
    !$OMP parallel do default(shared)
    do k=1,nz ; do j=Jsq,Jeq+1
      call calculate_density(T_use(:,j,k), S_use(:,j,k), p_ref, rho_star(:,j,k), &
                             tv_a%eqn_of_state, EOSdom)
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        rho_star(i,j,k) = G_Rho0*rho_star(i,j,k) ; enddo
    enddo ; enddo
  endif                                               ! use_EOS

!    Here the layer Montgomery potentials, M, are calculated.
  if (use_EOS) then
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,1) = CS%GFS_scale * (rho_star(i,j,1) * e(i,j,1))
        if (use_p_atm) M(i,j,1) = M(i,j,1) + p_atm(i,j) * I_Rho0
      enddo
      do k=2,nz ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,k) = M(i,j,k-1) + (rho_star(i,j,k) - rho_star(i,j,k-1)) * e(i,j,K)
      enddo ; enddo
    enddo
  else ! not use_EOS
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,1) = g_prime(1) * e(i,j,1)
        if (use_p_atm) M(i,j,1) = M(i,j,1) + p_atm(i,j) * I_Rho0
      enddo
      do k=2,nz ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        M(i,j,k) = M(i,j,k-1) + g_prime(K) * e(i,j,K)
      enddo ; enddo
    enddo
  endif ! use_EOS

  if (pbce_a%associated()) then
    call Set_pbce_Bouss(bxH0, bxQ0, bxHface, e_a, tv_use, Gcore, vgrid, CS%Rho0, CS%GFS_scale, pbce_a, rho_star_a, 1)
  endif

!    Calculate the pressure force. On a Cartesian grid,
!      PFu = - dM/dx   and  PFv = - dM/dy.
  if (use_EOS) then
    !$OMP parallel do default(shared) private(h_star,PFu_bc,PFv_bc)
    do k=1,nz
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        h_star(i,j) = (e(i,j,K) - e(i,j,K+1)) + dz_neglect
      enddo
      do j=js,je ; do I=Isq,Ieq
        PFu_bc = -1.0*(rho_star(i+1,j,k) - rho_star(i,j,k)) * (IdxCu(I,j) * &
          ((h_star(i,j) * h_star(i+1,j) - ((e(i,j,K) * h_star(i+1,j)) + &
          (e(i+1,j,K) * h_star(i,j)))) / (h_star(i,j) + h_star(i+1,j))))
        PFu(I,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(I,j) + PFu_bc
        if (associated(PFu_bc_diag)) PFu_bc_diag(i,j,k) = PFu_bc
      enddo ; enddo
      do J=Jsq,Jeq ; do i=is,ie
        PFv_bc = -1.0*(rho_star(i,j+1,k) - rho_star(i,j,k)) * (IdyCv(i,J) * &
          ((h_star(i,j) * h_star(i,j+1) - ((e(i,j,K) * h_star(i,j+1)) + &
          (e(i,j+1,K) * h_star(i,j)))) / (h_star(i,j) + h_star(i,j+1))))
        PFv(i,J,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,J) + PFv_bc
        if (associated(PFv_bc_diag)) PFv_bc_diag(i,j,k) = PFv_bc
      enddo ; enddo
    enddo ! k-loop
  else ! .not. use_EOS
    do concurrent (k=bxH0%idxS(3):bxH0%idxE(3))
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1))
        PFu(I,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(I,j)
      enddo
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1))
        PFv(i,J,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,J)
      enddo
    enddo
  endif ! use_EOS

  if (eta_a%associated()) then
    ! eta is the sea surface height relative to a time-invariant geoid, for
    ! comparison with what is used for eta in btstep.  See how e was calculated
    ! about 200 lines above.
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      eta(i,j) = e(i,j,1)*vgrid%Z_to_H
    enddo
    if (CS%tides) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = eta(i,j) + (e_tide_eq(i,j)+e_tide_sal(i,j))*vgrid%Z_to_H
      enddo
    endif
    if (CS%calculate_SAL) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        eta(i,j) = eta(i,j) + e_sal(i,j)*vgrid%Z_to_H
      enddo
    endif
  endif

  call tv_tmp_a%free()
  call e_a%free() ; call rho_star_a%free()
end subroutine PressureForce_Mont_Bouss_fortran

!> Runs PressureForce_Mont_Bouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the PRESSUREFORCE_MONT_BOUSS_MODE environment variable.
subroutine PressureForce_Mont_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h_a, tv_a, PFu_a, PFv_a, Gcore, &
                                    vgrid, CS, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, e_tide_eq_a, &
                                    e_tide_sal_a, pbce_a, eta_a)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxU0 !< The u-point box of the whole column,
                                                              !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxV0 !< The v-point box of the whole column,
                                                              !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                              intent(in)  :: bxHbuf !< h-points beside the faces in the mixed and buffer
                                                                  !! layers,
                                                                  !! [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
  type(Box_t),                              intent(in)  :: bxHisop !< h-points beside the faces in the interior layers,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                          intent(in)  :: h_a !< Layer thickness [H ~> m].
  type(PressureForce_tv_type), target,        intent(in)  :: tv_a !< Thermodynamic variables.
  type(RealArray_t),                          intent(inout) :: PFu_a !< Zonal acceleration due to pressure gradients
                                                                 !! (equal to -dM/dx) [L T-2 ~> m s-2].
  type(RealArray_t),                         intent(inout) :: PFv_a !< Meridional acceleration due to pressure gradients
                                                                 !! (equal to -dM/dy) [L T-2 ~> m s-2].
  type(PF_Mont_opts_CS),                      intent(in)  :: CS  !< Montgomery potential PGF options
  type(RealArray_t),                          intent(inout) :: PFu_bc_diag_a !< Zonal accelerations due to
                                                                 !! pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: PFv_bc_diag_a !< Meridional accelerations due
                                                                 !! to pressure gradients deriving from density
                                                                 !! gradients within layers [L T-2 ~> m s-2].
  type(RealArray_t),                          intent(in)  :: p_atm_a !< The pressure at the ice-ocean or
                                                                !! atmosphere-ocean [R L2 T-2 ~> Pa].
  type(RealArray_t),                          intent(in)  :: &
    e_sal_a     !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_eq_a !< Bottom geopotential anomaly due to tidal forces from astronomical sources
                !! [Z ~> m].
  type(RealArray_t),                          intent(in)  :: &
    e_tide_sal_a  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides, in depth units [Z ~> m].
  type(RealArray_t),                          intent(inout) :: pbce_a      !< The baroclinic pressure anomaly in
                                                                !! each layer due to free surface height anomalies
                                                                !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                          intent(inout) :: eta_a      !< Free surface height [H ~> m].
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHbuf_c, bxHisop_c
  type(RealArray_C)  :: h_c, PFu_c, PFv_c, PFu_bc_diag_c, PFv_bc_diag_c, p_atm_c, e_sal_c, e_tide_eq_c, e_tide_sal_c, &
                        pbce_c, eta_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(PF_Mont_opts_CS_C) :: CS_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "pressureforce_mont_bouss"
  mode = getenv_mode("PRESSUREFORCE_MONT_BOUSS_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_h", h_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call rec%add("_PFu_before", PFu_a)
        call rec%add("_PFv_before", PFv_a)
        call rec%add("_bathyT", Gcore%bathyT)
        call rec%add("_IdxCu", Gcore%IdxCu)
        call rec%add("_IdyCv", Gcore%IdyCv)
        call rec%add("_meanSL", Gcore%meanSL)
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call record_PF_Mont_opts_CS(rec, "_CS", CS)
        call rec%add("_PFu_bc_diag_before", PFu_bc_diag_a)
        call rec%add("_PFv_bc_diag_before", PFv_bc_diag_a)
        call rec%add("_p_atm", p_atm_a)
        call rec%add("_e_sal", e_sal_a)
        call rec%add("_e_tide_eq", e_tide_eq_a)
        call rec%add("_e_tide_sal", e_tide_sal_a)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_eta_before", eta_a)
      endif

      call PressureForce_Mont_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h_a, tv_a, PFu_a, PFv_a, &
                                            Gcore, vgrid, CS, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, &
                                            e_tide_eq_a, e_tide_sal_a, pbce_a, eta_a)

      if (capture) then
        call rec%add("_PFu_after", PFu_a)
        call rec%add("_PFv_after", PFv_a)
        call rec%add("_PFu_bc_diag_after", PFu_bc_diag_a)
        call rec%add("_PFv_bc_diag_after", PFv_bc_diag_a)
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
      h_c = h_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      PFu_c = PFu_a%to_c()
      PFv_c = PFv_a%to_c()
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      CS_cdesc = PF_Mont_opts_CS_to_c(CS)
      PFu_bc_diag_c = PFu_bc_diag_a%to_c()
      PFv_bc_diag_c = PFv_bc_diag_a%to_c()
      p_atm_c = p_atm_a%to_c()
      e_sal_c = e_sal_a%to_c()
      e_tide_eq_c = e_tide_eq_a%to_c()
      e_tide_sal_c = e_tide_sal_a%to_c()
      pbce_c = pbce_a%to_c()
      eta_c = eta_a%to_c()
      call turbotmp_pressureforce_mont_bouss_bridge(bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHface_c, bxHbuf_c, bxHisop_c, &
                                                    h_c, tv_cdesc, PFu_c, PFv_c, Gcore%C, vgrid_cdesc, CS_cdesc, &
                                                    PFu_bc_diag_c, PFv_bc_diag_c, p_atm_c, e_sal_c, e_tide_eq_c, &
                                                    e_tide_sal_c, pbce_c, eta_c)
#endif

    case default
      call PressureForce_Mont_Bouss_fortran(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h_a, tv_a, PFu_a, PFv_a, &
                                            Gcore, vgrid, CS, PFu_bc_diag_a, PFv_bc_diag_a, p_atm_a, e_sal_a, &
                                            e_tide_eq_a, e_tide_sal_a, pbce_a, eta_a)

  end select

end subroutine PressureForce_Mont_Bouss

!> The Fortran-only work the Montgomery forms need done before them: checks that the module is
!! initialized and that the equation of state is supported, the self-attraction and loading
!! geopotential anomaly (PressureForce_Mont_Bouss only), and the tidal geopotential anomalies.
subroutine PressureForce_Mont_pre(bxH0, bxHface, h, tv, G, GV, US, CS, e_sal, e_tide_eq, e_tide_sal)
  type(Box_t),                               intent(in)    :: bxH0 !< The h-point box of the whole column,
                                                                   !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                               intent(in)    :: bxHface !< h-points on both sides of the u and v faces,
                                                                      !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(ocean_grid_type),                     intent(in)    :: G   !< Ocean grid structure.
  type(verticalGrid_type),                   intent(in)    :: GV  !< Vertical grid structure.
  type(unit_scale_type),                     intent(in)    :: US  !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(in)    :: h   !< Layer thickness [H ~> m or kg m-2].
  type(thermo_var_ptrs),                     intent(in)    :: tv  !< Thermodynamic variables.
  type(PressureForce_Mont_CS),               intent(in)    :: CS  !< Control structure for Montgomery potential PGF
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_sal       !< The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_tide_eq   !< Bottom geopotential anomaly due to tidal forces from astronomical sources
                !! [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)),          intent(inout) :: &
    e_tide_sal  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides, in depth units [Z ~> m].
  ! Local variables
  type(RealArray_t) :: SSH_a ! The container holding SSH
  type(RealArray_t) :: e_sal_a ! A copy of e_sal passed to calc_SAL
  real, dimension(:,:), contiguous, pointer :: SSH ! The sea surface height anomaly, in depth units [Z ~> m].
  logical :: use_EOS         ! If true, density is calculated from T & S using
                             ! an equation of state.
  integer :: Isq, Ieq, Jsq, Jeq, nz
  integer :: i, j, k

  nz = GV%ke
  Isq = G%IscB ; Ieq = G%IecB ; Jsq = G%JscB ; Jeq = G%JecB
  call SSH_a%allocView(SSH, lb=LBOUND(e_sal), ub=UBOUND(e_sal))

  use_EOS = associated(tv%eqn_of_state)

  if (.not.CS%initialized) call MOM_error(FATAL, &
       "MOM_PressureForce_Mont: Module must be initialized before it is used.")

  if (GV%Boussinesq) then
    if (use_EOS) then
      if (query_compressible(tv%eqn_of_state)) call MOM_error(FATAL, &
        "PressureForce_Mont_Bouss: The Montgomery form of the pressure force "//&
        "can no longer be used with a compressible EOS. Use #define ANALYTIC_FV_PGF.")
    endif

    ! Calculate and add the self-attraction and loading geopotential anomaly.
    if (CS%PF_Mont_opts_CS%calculate_SAL) then
      !   Determine the surface height anomaly for calculating self attraction
      ! and loading.  This should really be based on bottom pressure anomalies,
      ! but that is not yet implemented, and the current form is correct for
      ! barotropic tides.
      !$OMP parallel do default(shared)
      do j=Jsq,Jeq+1
        do i=Isq,Ieq+1 ; SSH(i,j) = min(-G%bathyT(i,j) - G%meanSL(i,j), 0.0) ; enddo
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
  else
    if (use_EOS) then
      if (query_compressible(tv%eqn_of_state)) call MOM_error(FATAL, &
        "PressureForce_Mont_nonBouss: The Montgomery form of the pressure force "//&
        "can no longer be used with a compressible EOS. Use #define ANALYTIC_FV_PGF.")
    endif
  endif

  ! Calculate and add the tidal geopotential anomaly.
  if (CS%PF_Mont_opts_CS%tides) then
    call calc_tidal_forcing(CS%Time, e_tide_eq, e_tide_sal, G, US, CS%tides_CSp)
  endif

  call SSH_a%free()

end subroutine PressureForce_Mont_pre

!> The diagnostics PressureForce_Mont_Bouss and PressureForce_Mont_nonBouss post, done after them.
subroutine PressureForce_Mont_post(G, CS, e_sal, e_tide_eq, e_tide_sal)
  type(ocean_grid_type),            intent(in) :: G   !< Ocean grid structure.
  type(PressureForce_Mont_CS),      intent(in) :: CS  !< Control structure for Montgomery potential PGF
  real, dimension(SZI_(G),SZJ_(G)), intent(in) :: &
    e_sal       !< Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), intent(in) :: &
    e_tide_eq   !< Bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), intent(in) :: &
    e_tide_sal  !< Bottom geopotential anomaly due to harmonic self-attraction and loading
                !! specific to tides [Z ~> m].
  ! Local variables
  real, dimension(:,:,:), pointer :: PFu_bc ! CS%PFu_bc viewed as an array [L T-2 ~> m s-2]
  real, dimension(:,:,:), pointer :: PFv_bc ! CS%PFv_bc viewed as an array [L T-2 ~> m s-2]

  if (CS%id_PFu_bc>0) then ; call CS%PFu_bc%view(PFu_bc) ; call post_data(CS%id_PFu_bc, PFu_bc, CS%diag) ; endif
  if (CS%id_PFv_bc>0) then ; call CS%PFv_bc%view(PFv_bc) ; call post_data(CS%id_PFv_bc, PFv_bc, CS%diag) ; endif
  ! To be consistent with old runs, tidal forcing diagnostic also includes total SAL.
  ! New diagnostics are given for each individual field.
  if (CS%id_e_tide>0) call post_data(CS%id_e_tide, e_sal+e_tide_eq+e_tide_sal, CS%diag)
  if (CS%id_e_sal>0) call post_data(CS%id_e_sal, e_sal, CS%diag)
  if (CS%id_e_tide_eq>0) call post_data(CS%id_e_tide_eq, e_tide_eq, CS%diag)
  if (CS%id_e_tide_sal>0) call post_data(CS%id_e_tide_sal, e_tide_sal, CS%diag)

end subroutine PressureForce_Mont_post

!> Determines the partial derivative of the acceleration due
!! to pressure forces with the free surface height.
subroutine Set_pbce_Bouss_fortran(bxH0, bxQ0, bxHface, e_a, tv_a, Gcore, vgrid, Rho0, GFS_scale, pbce_a, rho_star_a, &
                          nkblock)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                    intent(in)  :: e_a !< Interface height [Z ~> m].
  type(PressureForce_tv_type),          intent(in)  :: tv_a !< Thermodynamic variables
  real, dimension(:,:), contiguous, pointer :: meanSL ! Gcore%meanSL viewed as an array [Z ~> m]
  real, dimension(:), contiguous, pointer :: g_prime ! vgrid%g_prime_a viewed as an array [L2 Z-1 T-2 ~> m s-2]
  real,                                 intent(in)  :: Rho0 !< The "Boussinesq" ocean density [R ~> kg m-3].
  real,                                 intent(in)  :: GFS_scale !< Ratio between gravity applied to top
                                                            !! interface and the gravitational acceleration of
                                                            !! the planet [nondim]. Usually this ratio is 1.
  type(RealArray_t),                    intent(inout) :: pbce_a !< The baroclinic pressure anomaly in each layer due
                                                            !! to free surface height anomalies
                                                            !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                    intent(in)  :: rho_star_a !< The layer densities (maybe compressibility
                                                            !! compensated), times g/rho_0 [L2 Z-1 T-2 ~> m s-2].
  integer, intent(in) :: nkblock !< The number of vertical levels in each block for the variable density
                                 !! near-surface layer.  This is needed to determine whether rho_star is
                                 !! compressibility compensated or not.
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: &
    Ihtot  ! The inverse of the sum of the layer thicknesses [H-1 ~> m-1 or m2 kg-1].
  real :: press(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2),nkblock)  ! Interface pressure [R L2 T-2 ~> Pa].
  real :: T_int(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2),nkblock)  ! Interface temperature [C ~> degC]
  real :: S_int(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2),nkblock)  ! Interface salinity [S ~> ppt]
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2),nkblock) :: &
    dR_dT  ! Partial derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2),nkblock) :: &
    dR_dS  ! Partial derivative of density with salinity [R S-1 ~> kg m-3 ppt-1].
  real :: rho_in_situ(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2))  ! In-situ density at the top of a layer [R ~> kg m-3].
  real :: G_Rho0             ! A scaled version of g_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1]
  real :: Rho0xG             ! g_Earth * Rho0 [R L2 Z-1 T-2 ~> kg s-2 m-2]
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S           ! The salinity in tv_a [S ~> ppt].
  real, dimension(:,:,:), contiguous, pointer :: e ! e_a viewed as an array [Z ~> m]
  real, dimension(:,:,:), contiguous, pointer :: pbce ! pbce_a viewed as an array [L2 T-2 H-1 ~> m s-2]
  real, dimension(:,:,:), contiguous, pointer :: rho_star ! rho_star_a viewed as an array [L2 Z-1 T-2 ~> m s-2]
  logical :: use_EOS         ! If true, density is calculated from T & S using
                             ! an equation of state.
  real :: dz_neglect         ! A vertical distance that is so small it is usually lost
                             ! in roundoff and can be neglected [Z ~> m].
  integer :: EOSdom(3,2)     ! The computational domain for the equation of state
  integer :: Isq, Jsq, nz, i, j, k, kstart, kend, kk
  type(Box_t) :: bxHfaceBlk ! h-points on both sides of the u and v faces in one block of layers,
                            ! [Isq:Ieq+1, Jsq:Jeq+1, kstart:kend]

  Isq = bxQ0%idxS(1) ; Jsq = bxQ0%idxS(2) ; nz = bxH0%idxE(3)

  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  call e_a%view(e)
  call Gcore%meanSL%view(meanSL)
  call vgrid%g_prime_a%view(g_prime)
  call pbce_a%view(pbce)
  nullify(rho_star)
  if (rho_star_a%associated()) call rho_star_a%view(rho_star)
  dz_neglect = vgrid%dZ_subroundoff

  if (use_EOS) then
    if (rho_star_a%associated()) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2))
        do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          Ihtot(i,j) = vgrid%H_to_Z / ((e(i,j,1) - e(i,j,nz+1)) + dz_neglect)
          pbce(i,j,1) = GFS_scale * rho_star(i,j,1) * vgrid%H_to_Z
        enddo

        do k=2,nz
          do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
            pbce(i,j,k) = pbce(i,j,k-1) + (rho_star(i,j,k) - rho_star(i,j,k-1)) &
                * ((e(i,j,K) - e(i,j,nz+1)) * Ihtot(i,j))
          enddo
        enddo
      enddo
    else

      Rho0xG = Rho0 * vgrid%g_Earth
      G_Rho0 = vgrid%g_Earth / vgrid%Rho0

      EOSdom(1,:) = [Isq - (e_a%lb(1)-1), bxH0%idxE(1)+1 - (e_a%lb(1)-1)]
      EOSdom(2,:) = [Jsq - (e_a%lb(2)-1), bxH0%idxE(2)+1 - (e_a%lb(2)-1)]
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        Ihtot(i,j) = vgrid%H_to_Z / ((e(i,j,1) - e(i,j,nz+1)) + dz_neglect)
        press(i,j,1) = -Rho0xG * (e(i,j,1) - meanSL(i,j))
      enddo

      call calculate_density(T(:,:,1), S(:,:,1), press(:,:,1), rho_in_situ, &
                             tv_a%eqn_of_state, EOSdom(1:2,:))

      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        pbce(i,j,1) = G_Rho0 * (GFS_scale * rho_in_situ(i,j)) * vgrid%H_to_Z
      enddo

      EOSdom(3,1) = 1
      call bxHfaceBlk%safe_alloc(ndims=3)
      do kstart=2,nz,nkblock
        kend = min(kstart+nkblock-1, nz)
        call bxHfaceBlk%set(idxS=[bxHface%idxS(1),bxHface%idxS(2),kstart], &
                            idxE=[bxHface%idxE(1),bxHface%idxE(2),kend])
        do concurrent (k=bxHfaceBlk%idxS(3):bxHfaceBlk%idxE(3), j=bxHfaceBlk%idxS(2):bxHfaceBlk%idxE(2), &
                       i=bxHfaceBlk%idxS(1):bxHfaceBlk%idxE(1))
          kk=k-kstart+1
          press(i,j,kk) = -Rho0xG * (e(i,j,K) - meanSL(i,j))
          T_int(i,j,kk) = 0.5 * (T(i,j,k-1) + T(i,j,k))
          S_int(i,j,kk) = 0.5 * (S(i,j,k-1) + S(i,j,k))
        enddo
        EOSdom(3,2) = kend-kstart+1
        call calculate_density_derivs(T_int, S_int, press, dR_dT, dR_dS, &
                                      tv_a%eqn_of_state, EOSdom)

        do concurrent (j=bxHface%idxS(2):bxHface%idxE(2))
          do k=kstart,kend ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          kk=k-kstart+1
          pbce(i,j,k) = pbce(i,j,k-1) + G_Rho0 * &
             ((e(i,j,K) - e(i,j,nz+1)) * Ihtot(i,j)) * &
             (dR_dT(i,j,kk) * (T(i,j,k) - T(i,j,k-1)) + &
              dR_dS(i,j,kk) * (S(i,j,k) - S(i,j,k-1)))
          enddo ; enddo
        enddo
      enddo
      call bxHfaceBlk%free()
    endif
  else
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        Ihtot(i,j) = 1.0 / ((e(i,j,1) - e(i,j,nz+1)) + dz_neglect)
        pbce(i,j,1) = g_prime(1) * vgrid%H_to_Z
      enddo
      do k=2,nz
        do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          pbce(i,j,k) = pbce(i,j,k-1) + (g_prime(K) * vgrid%H_to_Z) &
              * ((e(i,j,K) - e(i,j,nz+1)) * Ihtot(i,j))
        enddo
      enddo
    enddo
  endif
end subroutine Set_pbce_Bouss_fortran

!> Runs Set_pbce_Bouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the SET_PBCE_BOUSS_MODE environment variable.
subroutine Set_pbce_Bouss(bxH0, bxQ0, bxHface, e_a, tv_a, Gcore, vgrid, Rho0, GFS_scale, pbce_a, rho_star_a, nkblock)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(grid_core_type),                     intent(in)  :: Gcore !< Persistent copies of the core ocean grid fields
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                    intent(in)  :: e_a !< Interface height [Z ~> m].
  type(PressureForce_tv_type),          intent(in)  :: tv_a !< Thermodynamic variables
  real,                                 intent(in)  :: Rho0 !< The "Boussinesq" ocean density [R ~> kg m-3].
  real,                                 intent(in)  :: GFS_scale !< Ratio between gravity applied to top
                                                            !! interface and the gravitational acceleration of
                                                            !! the planet [nondim]. Usually this ratio is 1.
  type(RealArray_t),                    intent(inout) :: pbce_a !< The baroclinic pressure anomaly in each layer due
                                                            !! to free surface height anomalies
                                                            !! [L2 T-2 H-1 ~> m s-2].
  type(RealArray_t),                    intent(in)  :: rho_star_a !< The layer densities (maybe compressibility
                                                            !! compensated), times g/rho_0 [L2 Z-1 T-2 ~> m s-2].
  integer, intent(in) :: nkblock !< The number of vertical levels in each block for the variable density
                                 !! near-surface layer.  This is needed to determine whether rho_star is
                                 !! compressibility compensated or not.

  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxHface_c
  type(RealArray_C)  :: e_c, pbce_c, rho_star_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "set_pbce_bouss"
  mode = getenv_mode("SET_PBCE_BOUSS_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxHface", bxHface)
        call rec%add("_e", e_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call rec%add("_meanSL", Gcore%meanSL)
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call rec%add("_Rho0", Rho0)
        call rec%add("_GFS_scale", GFS_scale)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_rho_star", rho_star_a)
        call rec%add("_nkblock", nkblock)
      endif

      call Set_pbce_Bouss_fortran(bxH0, bxQ0, bxHface, e_a, tv_a, Gcore, vgrid, Rho0, GFS_scale, pbce_a, rho_star_a, &
                                  nkblock)

      if (capture) then
        call rec%add("_pbce_after", pbce_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxQ0_c = bxQ0%to_c()
      bxHface_c = bxHface%to_c()
      e_c = e_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      pbce_c = pbce_a%to_c()
      rho_star_c = rho_star_a%to_c()
      call turbotmp_set_pbce_bouss_bridge(bxH0_c, bxQ0_c, bxHface_c, e_c, tv_cdesc, Gcore%C, vgrid_cdesc, Rho0, &
                                          GFS_scale, pbce_c, rho_star_c, int(nkblock, c_int))
#endif

    case default
      call Set_pbce_Bouss_fortran(bxH0, bxQ0, bxHface, e_a, tv_a, Gcore, vgrid, Rho0, GFS_scale, pbce_a, rho_star_a, &
                                  nkblock)

  end select

end subroutine Set_pbce_Bouss

!> Determines the partial derivative of the acceleration due
!! to pressure forces with the column mass.
subroutine Set_pbce_nonBouss_fortran(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_a, vgrid, GFS_scale, pbce_a, alpha_star_a)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                              intent(in)  :: bxHintI !< Interior interfaces, [is:ie, js:je, ks+1:ke]
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                    intent(in)  :: p_a !< Interface pressures [R L2 T-2 ~> Pa].
  type(PressureForce_tv_type),          intent(in)  :: tv_a !< Thermodynamic variables
  real,                                 intent(in)  :: GFS_scale !< Ratio between gravity applied to top
                                                          !! interface and the gravitational acceleration of
                                                          !! the planet [nondim]. Usually this ratio is 1.
  type(RealArray_t),                    intent(inout) :: pbce_a !< The baroclinic pressure anomaly in each
                                                          !! layer due to free surface height anomalies
                                                          !! [L2 H-1 T-2 ~> m4 kg-1 s-2].
  type(RealArray_t),                    intent(in)  :: alpha_star_a !< The layer specific volumes
                                                          !! (maybe compressibility compensated) [R-1 ~> m3 kg-1].
  ! Local variables
  real, dimension(:), contiguous, pointer :: Rlay ! vgrid%Rlay_a viewed as an array [R ~> kg m-3]
  real, dimension(p_a%lb(1):p_a%ub(1),p_a%lb(2):p_a%ub(2)) :: &
    dpbce, &      !   A barotropic correction to the pbce to enable the use of
                  ! a reduced gravity form of the equations [L2 H-1 T-2 ~> m4 kg-1 s-2].
    C_htot        ! dP_dH divided by the total ocean pressure [H-1 ~> m2 kg-1].
  real :: T_int(p_a%lb(1):p_a%ub(1))     ! Interface temperature [C ~> degC]
  real :: S_int(p_a%lb(1):p_a%ub(1))     ! Interface salinity [S ~> ppt]
  real :: dR_dT(p_a%lb(1):p_a%ub(1))     ! Partial derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
  real :: dR_dS(p_a%lb(1):p_a%ub(1))     ! Partial derivative of density with salinity [R S-1 ~> kg m-3 ppt-1].
  real :: rho_in_situ(p_a%lb(1):p_a%ub(1)) ! In-situ density at an interface [R ~> kg m-3].
  real :: alpha_Lay(bxH0%idxS(3):bxH0%idxE(3)) ! The specific volume of each layer [R-1 ~> m3 kg-1].
  real, dimension(bxH0%idxS(3):bxH0%idxE(3)+1) :: &
    dalpha_int ! The change in specific volume across each interface [R-1 ~> m3 kg-1].
  real :: dP_dH              ! A factor that converts from thickness to pressure times other dimensional
                             ! conversion factors [R L2 T-2 H-1 ~> Pa m2 kg-1].
  real :: dp_neglect         ! A thickness that is so small it is usually lost
                             ! in roundoff and can be neglected [R L2 T-2 ~> Pa].
  real, dimension(:,:,:), pointer :: &
    T, &        ! The potential temperature in tv_a [C ~> degC].
    S           ! The salinity in tv_a [S ~> ppt].
  real, dimension(:,:,:), contiguous, pointer :: p ! p_a viewed as an array [R L2 T-2 ~> Pa]
  real, dimension(:,:,:), contiguous, pointer :: pbce ! pbce_a viewed as an array [L2 H-1 T-2 ~> m4 kg-1 s-2]
  real, dimension(:,:,:), contiguous, pointer :: alpha_star ! alpha_star_a viewed as an array [R-1 ~> m3 kg-1]
  logical :: use_EOS         ! If true, density is calculated from T & S using an equation of state.
  integer, dimension(2) :: EOSdom ! The computational domain for the equation of state
  integer :: Isq, Jsq, Jeq, nz, i, j, k

  Isq = bxQ0%idxS(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2) ; nz = bxH0%idxE(3)
  EOSdom(1) = Isq - (p_a%lb(1)-1) ;  EOSdom(2) = bxH0%idxE(1)+1 - (p_a%lb(1)-1)

  use_EOS = associated(tv_a%eqn_of_state)
  nullify(T, S)
  if (tv_a%T_a%associated()) call tv_a%T_a%view(T)
  if (tv_a%S_a%associated()) call tv_a%S_a%view(S)
  call p_a%view(p)
  call vgrid%Rlay_a%view(Rlay)
  call pbce_a%view(pbce)
  nullify(alpha_star)
  if (alpha_star_a%associated()) call alpha_star_a%view(alpha_star)

  dP_dH = vgrid%g_Earth * vgrid%H_to_RZ
  dp_neglect = vgrid%g_Earth * vgrid%H_to_RZ * vgrid%H_subroundoff

  if (use_EOS) then
    if (alpha_star_a%associated()) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
        do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          C_htot(i,j) = dP_dH / ((p(i,j,nz+1)-p(i,j,1)) + dp_neglect)
          pbce(i,j,nz) = dP_dH * alpha_star(i,j,nz)
        enddo
        do k=nz-1,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,K+1)-p(i,j,1)) * C_htot(i,j)) * &
              (alpha_star(i,j,k) - alpha_star(i,j,k+1))
        enddo ; enddo
      enddo
    else
      !$OMP parallel do default(shared) private(T_int,S_int,dR_dT,dR_dS,rho_in_situ)
      do j=Jsq,Jeq+1
        call calculate_density(T(:,j,nz), S(:,j,nz), p(:,j,nz+1), rho_in_situ, &
                               tv_a%eqn_of_state, EOSdom)
        do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
          C_htot(i,j) = dP_dH / ((p(i,j,nz+1)-p(i,j,1)) + dp_neglect)
          pbce(i,j,nz) = dP_dH / (rho_in_situ(i))
        enddo
        do k=nz-1,1,-1
          do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
            T_int(i) = 0.5*(T(i,j,k)+T(i,j,k+1))
            S_int(i) = 0.5*(S(i,j,k)+S(i,j,k+1))
          enddo
          call calculate_density(T_int, S_int, p(:,j,k+1), rho_in_situ, tv_a%eqn_of_state, EOSdom)
          call calculate_density_derivs(T_int, S_int, p(:,j,k+1), dR_dT, dR_dS, &
                                        tv_a%eqn_of_state, EOSdom)
          do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
            pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,K+1)-p(i,j,1))*C_htot(i,j)) *  &
                ((dR_dT(i)*(T(i,j,k+1)-T(i,j,k)) + &
                  dR_dS(i)*(S(i,j,k+1)-S(i,j,k))) / (rho_in_situ(i)**2))
          enddo
        enddo
      enddo
    endif
  else ! not use_EOS

    do concurrent (k=bxH0%idxS(3):bxH0%idxE(3))
      alpha_Lay(k) = 1.0 / (Rlay(k)) ; enddo
    do concurrent (k=bxHintI%idxS(3):bxHintI%idxE(3))
      dalpha_int(K) = alpha_Lay(k-1) - alpha_Lay(k) ; enddo

    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2)) DO_LOCALITY(local(k))
      do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        C_htot(i,j) = dP_dH / ((p(i,j,nz+1)-p(i,j,1)) + dp_neglect)
        pbce(i,j,nz) = dP_dH * alpha_Lay(nz)
      enddo
      do k=nz-1,1,-1 ; do concurrent (i=bxHface%idxS(1):bxHface%idxE(1))
        pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,K+1)-p(i,j,1))*C_htot(i,j)) * dalpha_int(K+1)
      enddo ; enddo
    enddo
  endif ! use_EOS

  if (GFS_scale < 1.0) then
    ! Adjust the Montgomery potential to make this a reduced gravity model.
    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      dpbce(i,j) = (GFS_scale - 1.0) * pbce(i,j,1)
    enddo
    do concurrent (k=bxHface%idxS(3):bxHface%idxE(3), j=bxHface%idxS(2):bxHface%idxE(2), &
                   i=bxHface%idxS(1):bxHface%idxE(1))
      pbce(i,j,k) = pbce(i,j,k) + dpbce(i,j)
    enddo
  endif

end subroutine Set_pbce_nonBouss_fortran

!> Runs Set_pbce_nonBouss_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the SET_PBCE_NONBOUSS_MODE environment variable.
subroutine Set_pbce_nonBouss(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_a, vgrid, GFS_scale, pbce_a, alpha_star_a)
  type(Box_t),                              intent(in)  :: bxH0 !< The h-point box of the whole column,
                                                              !! [isc:iec, jsc:jec, 1:nz]
  type(Box_t),                              intent(in)  :: bxQ0 !< The B-grid-index box of the whole column,
                                                              !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),                              intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                                                   !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(Box_t),                              intent(in)  :: bxHintI !< Interior interfaces, [is:ie, js:je, ks+1:ke]
  type(PF_vgrid_consts_CS),                 intent(in)  :: vgrid !< The vertical grid constants
  type(RealArray_t),                    intent(in)  :: p_a !< Interface pressures [R L2 T-2 ~> Pa].
  type(PressureForce_tv_type),          intent(in)  :: tv_a !< Thermodynamic variables
  real,                                 intent(in)  :: GFS_scale !< Ratio between gravity applied to top
                                                          !! interface and the gravitational acceleration of
                                                          !! the planet [nondim]. Usually this ratio is 1.
  type(RealArray_t),                    intent(inout) :: pbce_a !< The baroclinic pressure anomaly in each
                                                          !! layer due to free surface height anomalies
                                                          !! [L2 H-1 T-2 ~> m4 kg-1 s-2].
  type(RealArray_t),                    intent(in)  :: alpha_star_a !< The layer specific volumes
                                                          !! (maybe compressibility compensated) [R-1 ~> m3 kg-1].
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxHface_c, bxHintI_c
  type(RealArray_C)  :: p_c, pbce_c, alpha_star_c
  type(PressureForce_tv_C) :: tv_cdesc
  type(PF_vgrid_consts_CS_C) :: vgrid_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "set_pbce_nonbouss"
  mode = getenv_mode("SET_PBCE_NONBOUSS_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxHface", bxHface)
        call rec%add("_bxHintI", bxHintI)
        call rec%add("_p", p_a)
        call record_PressureForce_tv(rec, "_tv", tv_a, "")
        call record_PressureForce_tv(rec, "_tv", tv_a, "_before")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "")
        call record_PF_vgrid_consts_CS(rec, "_vgrid", vgrid, "_before")
        call rec%add("_GFS_scale", GFS_scale)
        call rec%add("_pbce_before", pbce_a)
        call rec%add("_alpha_star", alpha_star_a)
      endif

      call Set_pbce_nonBouss_fortran(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_a, vgrid, GFS_scale, pbce_a, alpha_star_a)

      if (capture) then
        call rec%add("_pbce_after", pbce_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxQ0_c = bxQ0%to_c()
      bxHface_c = bxHface%to_c()
      bxHintI_c = bxHintI%to_c()
      p_c = p_a%to_c()
      tv_cdesc = PressureForce_tv_to_c(tv_a)
      vgrid_cdesc = PF_vgrid_consts_CS_to_c(vgrid)
      pbce_c = pbce_a%to_c()
      alpha_star_c = alpha_star_a%to_c()
      call turbotmp_set_pbce_nonbouss_bridge(bxH0_c, bxQ0_c, bxHface_c, bxHintI_c, p_c, tv_cdesc, vgrid_cdesc, &
                                             GFS_scale, pbce_c, alpha_star_c)
#endif

    case default
      call Set_pbce_nonBouss_fortran(bxH0, bxQ0, bxHface, bxHintI, p_a, tv_a, vgrid, GFS_scale, pbce_a, alpha_star_a)

  end select

end subroutine Set_pbce_nonBouss

!> Initialize the Montgomery-potential form of PGF control structure
subroutine PressureForce_Mont_init(Time, G, GV, US, param_file, diag, CS, SAL_CSp, tides_CSp)
  type(time_type), target, intent(in)    :: Time !< Current model time
  type(ocean_grid_type),   intent(in)    :: G  !< ocean grid structure
  type(verticalGrid_type), intent(in)    :: GV !< Vertical grid structure
  type(unit_scale_type),   intent(in)    :: US !< A dimensional unit scaling type
  type(param_file_type),   intent(in)    :: param_file !< Parameter file handles
  type(diag_ctrl), target, intent(inout) :: diag !< Diagnostics control structure
  type(PressureForce_Mont_CS), intent(inout) :: CS !< Montgomery PGF control structure
  type(SAL_CS), intent(in), target, optional :: SAL_CSp !< SAL control structure
  type(tidal_forcing_CS), intent(in), target, optional :: tides_CSp !< Tides control structure

  ! Local variables
  logical :: use_EOS
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl   ! This module's name.

  CS%initialized = .true.
  CS%diag => diag ; CS%Time => Time
  if (present(tides_CSp)) &
    CS%tides_CSp => tides_CSp
  if (present(SAL_CSp)) &
    CS%SAL_CSp => SAL_CSp

  mdl = "MOM_PressureForce_Mont"
  call log_version(param_file, mdl, version, "")
  call get_param(param_file, mdl, "RHO_0", CS%PF_Mont_opts_CS%Rho0, &
                 "The mean ocean density used with BOUSSINESQ true to "//&
                 "calculate accelerations and the mass for conservation "//&
                 "properties, or with BOUSSINESQ false to convert some "//&
                 "parameters from vertical units of m to kg m-2.", &
                 units="kg m-3", default=1035.0, scale=US%R_to_kg_m3)
  call get_param(param_file, mdl, "TIDES", CS%PF_Mont_opts_CS%tides, &
                 "If true, apply tidal momentum forcing.", default=.false.)
  call get_param(param_file, mdl, "CALCULATE_SAL", CS%PF_Mont_opts_CS%calculate_SAL, &
                 "If true, calculate self-attraction and loading.", default=CS%PF_Mont_opts_CS%tides)
  call get_param(param_file, mdl, "USE_EOS", use_EOS, default=.true., &
                 do_not_log=.true.) ! Input for diagnostic use only.

  if (use_EOS) then
    CS%id_PFu_bc = register_diag_field('ocean_model', 'PFu_bc', diag%axesCuL, Time, &
         'Density Gradient Zonal Pressure Force Accel.', "meter second-2", conversion=US%L_T2_to_m_s2)
    CS%id_PFv_bc = register_diag_field('ocean_model', 'PFv_bc', diag%axesCvL, Time, &
         'Density Gradient Meridional Pressure Force Accel.', "meter second-2", conversion=US%L_T2_to_m_s2)
    if (CS%id_PFu_bc > 0) &
      call CS%PFu_bc%alloc(lb=[G%IsdB,G%jsd,1], ub=[G%IedB,G%jed,GV%ke], source=0.)
    if (CS%id_PFv_bc > 0) &
      call CS%PFv_bc%alloc(lb=[G%isd,G%JsdB,1], ub=[G%ied,G%JedB,GV%ke], source=0.)
  endif

  if (CS%PF_Mont_opts_CS%calculate_SAL) then
    CS%id_e_sal = register_diag_field('ocean_model', 'e_sal', diag%axesT1, Time, &
        'Self-attraction and loading height anomaly', 'meter', conversion=US%Z_to_m)
  endif
  if (CS%PF_Mont_opts_CS%tides) then
    CS%id_e_tide = register_diag_field('ocean_model', 'e_tidal', diag%axesT1, Time, &
        'Tidal Forcing Astronomical and SAL Height Anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_e_tide_eq  = register_diag_field('ocean_model', 'e_tide_eq', diag%axesT1, Time, &
        'Equilibrium tides height anomaly', 'meter', conversion=US%Z_to_m)
    CS%id_e_tide_sal = register_diag_field('ocean_model', 'e_tide_sal', diag%axesT1, Time, &
        'Read-in tidal self-attraction and loading height anomaly', 'meter', conversion=US%Z_to_m)
  endif

  CS%PF_Mont_opts_CS%GFS_scale = 1.0
  if (GV%g_prime(1) /= GV%g_Earth) CS%PF_Mont_opts_CS%GFS_scale = GV%g_prime(1) / GV%g_Earth

  call log_param(param_file, mdl, "GFS / G_EARTH", CS%PF_Mont_opts_CS%GFS_scale, units="nondim")

  call PF_vgrid_consts_build(CS%PF_vgrid_consts_CS, GV)

end subroutine PressureForce_Mont_init

!>\namespace mom_pressureforce_mont
!!
!! Provides the Boussunesq and non-Boussinesq forms of the horizontal
!! accelerations due to pressure gradients using the Montgomery potential. A
!! second-order accurate, centered scheme is used. If a split time stepping
!! scheme is used, the vertical decomposition into barotropic and baroclinic
!! contributions described by Hallberg (J Comp Phys 1997) is used.  With a
!! nonlinear equation of state, compressibility is added along the lines proposed
!! by Sun et al. (JPO 1999), but with compressibility coefficients based on a fit
!! to a user-provided reference profile.

end module MOM_PressureForce_Mont
