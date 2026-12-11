! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

#include <do_concurrent_compat.h>

!> The equation of state using a poor implementation (missing parenthesis and bugs) of the
!! reduced range Wright 1997 expressions
module MOM_EOS_Wright

use MOM_EOS_base_type, only : EOS_base
use array_mod, only : RealArray_t, RealArray_C
use box_mod, only : Box_t, Box_C
use MOM_error_handler, only : is_root_pe
use iso_c_binding, only : c_int, c_null_char
use posix, only : mkdir_posix
use turbotmp_helperF, only : getenv_mode, io_recorder, already_recorded, mark_recorded, TIMH_runAMREX, TIMH_capture
use turbotmp_helperF, only : TIMH_runFORTRAN

implicit none ; private

public buggy_Wright_EOS
public int_density_dz_wright, int_spec_vol_dp_wright
public avg_spec_vol_buggy_Wright
public set_params_buggy_Wright

!>@{ Parameters in the Wright equation of state using the reduced range formula, which is a fit to the UNESCO
!    equation of state for the restricted range: -2 < theta < 30 [degC], 28 < S < 38 [PSU], 0  < p < 5e7 [Pa].

  ! Note that a0/a1 ~= 2028 [degC] ; a0/a2 ~= -6343 [PSU]
  !           b0/b1 ~= 165 [degC]  ; b0/b4 ~= 974 [PSU]
  !           c0/c1 ~= 216 [degC]  ; c0/c4 ~= -740 [PSU]
real, parameter :: a0 = 7.057924e-4  ! A parameter in the Wright alpha_0 fit [m3 kg-1]
real, parameter :: a1 = 3.480336e-7  ! A parameter in the Wright alpha_0 fit [m3 kg-1 degC-1]
real, parameter :: a2 = -1.112733e-7 ! A parameter in the Wright alpha_0 fit [m3 kg-1 PSU-1]
real, parameter :: b0 = 5.790749e8   ! A parameter in the Wright p_0 fit [Pa]
real, parameter :: b1 = 3.516535e6   ! A parameter in the Wright p_0 fit [Pa degC-1]
real, parameter :: b2 = -4.002714e4  ! A parameter in the Wright p_0 fit [Pa degC-2]
real, parameter :: b3 = 2.084372e2   ! A parameter in the Wright p_0 fit [Pa degC-3]
real, parameter :: b4 = 5.944068e5   ! A parameter in the Wright p_0 fit [Pa PSU-1]
real, parameter :: b5 = -9.643486e3  ! A parameter in the Wright p_0 fit [Pa degC-1 PSU-1]
real, parameter :: c0 = 1.704853e5   ! A parameter in the Wright lambda fit [m2 s-2]
real, parameter :: c1 = 7.904722e2   ! A parameter in the Wright lambda fit [m2 s-2 degC-1]
real, parameter :: c2 = -7.984422    ! A parameter in the Wright lambda fit [m2 s-2 degC-2]
real, parameter :: c3 = 5.140652e-2  ! A parameter in the Wright lambda fit [m2 s-2 degC-3]
real, parameter :: c4 = -2.302158e2  ! A parameter in the Wright lambda fit [m2 s-2 PSU-1]
real, parameter :: c5 = -3.079464    ! A parameter in the Wright lambda fit [m2 s-2 degC-1 PSU-1]
!>@}

!> The EOS_base implementation of the Wright 1997 equation of state with some bugs
type, extends (EOS_base) :: buggy_Wright_EOS

  real :: three = 3.0 !< A constant that can be adjusted to recreate some bugs [nondim]

contains
  !> Implementation of the in-situ density as an elemental function [kg m-3]
  procedure :: density_elem => density_elem_buggy_Wright
  !> Implementation of the in-situ density anomaly as an elemental function [kg m-3]
  procedure :: density_anomaly_elem => density_anomaly_elem_buggy_Wright
  !> Implementation of the in-situ specific volume as an elemental function [m3 kg-1]
  procedure :: spec_vol_elem => spec_vol_elem_buggy_Wright
  !> Implementation of the in-situ specific volume anomaly as an elemental function [m3 kg-1]
  procedure :: spec_vol_anomaly_elem => spec_vol_anomaly_elem_buggy_Wright
  !> Implementation of the calculation of derivatives of density
  procedure :: calculate_density_derivs_elem => calculate_density_derivs_elem_buggy_Wright
  !> Implementation of the calculation of second derivatives of density
  procedure :: calculate_density_second_derivs_elem => calculate_density_second_derivs_elem_buggy_Wright
  !> Implementation of the calculation of derivatives of specific volume
  procedure :: calculate_specvol_derivs_elem => calculate_specvol_derivs_elem_buggy_Wright
  !> Implementation of the calculation of compressibility
  procedure :: calculate_compress_elem => calculate_compress_elem_buggy_Wright
  !> Implementation of the range query function
  procedure :: EOS_fit_range => EOS_fit_range_buggy_Wright

  !> Instance specific function to set internal parameters
  procedure :: set_params_buggy_Wright => set_params_buggy_Wright

  !> Local implementation of generic calculate_density_array for efficiency
  procedure :: calculate_density_array => calculate_density_array_buggy_Wright
  !> Local implementation of generic calculate_density_array_2d for efficiency
  procedure :: calculate_density_array_2d => calculate_density_array_2d_buggy_Wright
  !> Local implementation of generic calculate_density_array_3d for efficiency
  procedure :: calculate_density_array_3d => calculate_density_array_3d_buggy_Wright
  !> Local implementation of generic calculate_spec_vol_array for efficiency
  procedure :: calculate_spec_vol_array => calculate_spec_vol_array_buggy_Wright
  !> Local implementation of generic calculate_density_derivs_2d for efficiency
  procedure :: calculate_density_derivs_2d => calculate_density_derivs_2d_buggy_Wright
  !> Local implementation of generic calculate_density_derivs_3d for efficiency
  procedure :: calculate_density_derivs_3d => calculate_density_derivs_3d_buggy_Wright

end type buggy_Wright_EOS

  !----------------------------------------
  ! C interface (bridge to C++)
  !----------------------------------------
  interface
    !> Bridge for the int_density_dz_wright subroutine
    subroutine turbotmp_int_density_dz_wright_bridge(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa, &
                                                     intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, &
                                                     MassWghtInterp, rho_scale, pres_scale, temp_scale, saln_scale, &
                                                     Z_0p) bind(C)
      use iso_c_binding, only : c_double, c_int
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      implicit none
      type(Box_C), intent(in)           :: bxH0           !< The h-point box of the whole column,
                                                          !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)           :: bxU0           !< The u-point box of the whole column,
                                                          !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)           :: bxV0           !< The v-point box of the whole column,
                                                          !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)           :: bxHface        !< h-points on both sides of the u and v faces,
                                                          !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(RealArray_C), intent(in)     :: T              !< Potential temperature relative to the surface
                                                          !! [C ~> degC].
      type(RealArray_C), intent(in)     :: S              !< Salinity [S ~> PSU].
      type(RealArray_C), intent(in)     :: e              !< Height of interfaces [Z ~> m]
      real(c_double), intent(in), value :: rho_ref        !< A mean density [R ~> kg m-3], that is subtracted
                                                          !! out to reduce the magnitude of each of the integrals.
                                                          !! (The pressure is calculated as p~=-z*rho_0*G_e.)
      real(c_double), intent(in), value :: rho_0          !< Density [R ~> kg m-3], that is used
                                                          !! to calculate the pressure (as p~=-z*rho_0*G_e)
                                                          !! used in the equation of state.
      real(c_double), intent(in), value :: G_e            !< The Earth's gravitational acceleration
                                                          !! [L2 Z-1 T-2 ~> m s-2].
      type(RealArray_C), intent(inout)  :: dpa            !< The change in the pressure anomaly across the
                                                          !! layer [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(inout)  :: intz_dpa       !< The integral through the thickness of the layer
                                                          !! of the pressure anomaly relative to the anomaly
                                                          !! at the top of the layer [R Z L2 T-2 ~> Pa m].
      type(RealArray_C), intent(inout)  :: intx_dpa       !< The integral in x of the difference between the
                                                          !! pressure anomaly at the top and bottom of the
                                                          !! layer divided by the x grid spacing [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(inout)  :: inty_dpa       !< The integral in y of the difference between the
                                                          !! pressure anomaly at the top and bottom of the
                                                          !! layer divided by the y grid spacing [R L2 T-2 ~> Pa].
      type(RealArray_C), intent(in)     :: bathyT         !< The depth of the bathymetry [Z ~> m].
      type(RealArray_C), intent(in)     :: SSH            !< The sea surface height [Z ~> m]
      real(c_double), intent(in), value :: dz_neglect     !< A miniscule thickness change [Z ~> m].
      integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                          !! mass weighting to interpolate T/S in integrals
      real(c_double), intent(in), value :: rho_scale      !< A multiplicative factor by which to scale density
                                                          !! from kg m-3 to the desired units [R m3 kg-1 ~> 1]
      real(c_double), intent(in), value :: pres_scale     !< A multiplicative factor to convert pressure
                                                          !! into Pa [Pa T2 R-1 L-2 ~> 1].
      real(c_double), intent(in), value :: temp_scale     !< A multiplicative factor by which to scale
                                                          !! temperature into degC [degC C-1 ~> 1]
      real(c_double), intent(in), value :: saln_scale     !< A multiplicative factor to convert pressure
                                                          !! into PSU [PSU S-1 ~> 1].
      type(RealArray_C), intent(in)     :: Z_0p           !< The height at which the pressure is 0 [Z ~> m]
    end subroutine turbotmp_int_density_dz_wright_bridge

    !> Bridge for the int_spec_vol_dp_wright subroutine
    subroutine turbotmp_int_spec_vol_dp_wright_bridge(bxH0, bxU0, bxV0, bxHdza, T, S, p, spv_ref, dza, intp_dza, &
                                                      intx_dza, inty_dza, bathyP, P_surf, dP_neglect, MassWghtInterp, &
                                                      SV_scale, pres_scale, temp_scale, saln_scale) bind(C)
      use iso_c_binding, only : c_double, c_int
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      implicit none
      type(Box_C), intent(in)           :: bxH0           !< The h-point box of the whole column,
                                                          !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)           :: bxU0           !< The u-point box of the whole column,
                                                          !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C), intent(in)           :: bxV0           !< The v-point box of the whole column,
                                                          !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C), intent(in)           :: bxHdza         !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                     !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                          !! computed
      type(RealArray_C), intent(in)     :: T              !< Potential temperature relative to the surface
                                                          !! [C ~> degC].
      type(RealArray_C), intent(in)     :: S              !< Salinity [S ~> PSU].
      type(RealArray_C), intent(in)     :: p              !< Interface pressures [R L2 T-2 ~> Pa].
      real(c_double), intent(in), value :: spv_ref        !< A mean specific volume that is subtracted out
                                                   !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                                                 !! The calculation is mathematically identical with different values of
                                                          !! spv_ref, but this reduces the effects of roundoff.
      type(RealArray_C), intent(inout)  :: dza            !< The change in the geopotential anomaly across
                                                          !! the layer [L2 T-2 ~> m2 s-2].
      type(RealArray_C), intent(inout)  :: intp_dza       !< The integral in pressure through the layer of
                                                          !! the geopotential anomaly relative to the anomaly
                                                          !! at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
      type(RealArray_C), intent(inout)  :: intx_dza       !< The integral in x of the difference between the
                                                          !! geopotential anomaly at the top and bottom of
                                                          !! the layer divided by the x grid spacing
                                                          !! [L2 T-2 ~> m2 s-2].
      type(RealArray_C), intent(inout)  :: inty_dza       !< The integral in y of the difference between the
                                                          !! geopotential anomaly at the top and bottom of
                                                          !! the layer divided by the y grid spacing
                                                          !! [L2 T-2 ~> m2 s-2].
      type(RealArray_C), intent(in)     :: bathyP         !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
      type(RealArray_C), intent(in)     :: P_surf         !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
      real(c_double), intent(in), value :: dP_neglect     !< A miniscule pressure change with
                                                          !! the same units as p_t [R L2 T-2 ~> Pa]
      integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                          !! mass weighting to interpolate T/S in integrals
      real(c_double), intent(in), value :: SV_scale       !< A multiplicative factor by which to scale specific
                                                          !! volume from m3 kg-1 to the desired units [kg m-3 R-1 ~> 1]
      real(c_double), intent(in), value :: pres_scale     !< A multiplicative factor to convert pressure
                                                          !! into Pa [Pa T2 R-1 L-2 ~> 1].
      real(c_double), intent(in), value :: temp_scale     !< A multiplicative factor by which to scale
                                                          !! temperature into degC [degC C-1 ~> 1]
      real(c_double), intent(in), value :: saln_scale     !< A multiplicative factor to convert pressure
                                                          !! into PSU [PSU S-1 ~> 1].
    end subroutine turbotmp_int_spec_vol_dp_wright_bridge
  end interface

contains

!> In situ density of sea water using a buggy implementation of Wright, 1997 [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of scalar and array inputs.
real elemental function density_elem_buggy_Wright_loc(T, S, pressure)
  real, intent(in) :: T        !< potential temperature relative to the surface [degC].
  real, intent(in) :: S        !< salinity [PSU].
  real, intent(in) :: pressure !< pressure [Pa].

  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]

  al0 = (a0 + a1*T) +a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*(b2 + b3*T) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*(c2 + c3*T) + c5*S)
  density_elem_buggy_Wright_loc = (pressure + p0) / (lambda + al0*(pressure + p0))

end function density_elem_buggy_Wright_loc

!> Wrapper for density_elem_buggy_Wright_loc created to preserve API while calling
!! density_elem_buggy_Wright without "this" variable that causes runtime errors on
!! gpu runs with nvfortran.
real elemental function density_elem_buggy_Wright(this, T, S, pressure)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real, intent(in) :: T        !< potential temperature relative to the surface [degC].
  real, intent(in) :: S        !< salinity [PSU].
  real, intent(in) :: pressure !< pressure [Pa].

  density_elem_buggy_Wright = density_elem_buggy_Wright_loc(T, S, pressure)
end function density_elem_buggy_Wright

!> In situ density anomaly of sea water using a buggy implementation of Wright, 1997 [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of scalar and array inputs.
real elemental function density_anomaly_elem_buggy_Wright(this, T, S, pressure, rho_ref)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real, intent(in) :: T        !< potential temperature relative to the surface [degC].
  real, intent(in) :: S        !< salinity [PSU].
  real, intent(in) :: pressure !< pressure [Pa].
  real, intent(in) :: rho_ref  !< A reference density [kg m-3].

  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]
  real :: al_TS   ! The contributions of temperature and salinity to al0 [m3 kg-1]
  real :: p_TSp   ! A combination of the pressure and the temperature and salinity contributions to p0 [Pa]
  real :: lam_TS  ! The contributions of temperature and salinity to lambda [m2 s-2]
  real :: pa_000  ! A corrected offset to the pressure, including contributions from rho_ref [Pa]

  pa_000 = (b0*(1.0 - a0*rho_ref) - rho_ref*c0)
  al_TS = a1*T +a2*S
  al0 = a0 + al_TS
  p_TSp = pressure + (b4*S + T * (b1 + (T*(b2 + b3*T) + b5*S)))
  lam_TS = c4*S + T * (c1 + (T*(c2 + c3*T) + c5*S))

  ! The following two expressions are mathematically equivalent.
  ! wright_density = (b0 + p0_TSp) / ((c0 + lam_TS) + al0*(b0 + p0_TSp)) - rho_ref
  density_anomaly_elem_buggy_Wright = &
           (pa_000 + (p_TSp - rho_ref*(p_TSp*al0 + (b0*al_TS + lam_TS)))) / &
           ( (c0 + lam_TS) + al0*(b0 + p_TSp) )

end function density_anomaly_elem_buggy_Wright

!> In situ specific volume of sea water using a buggy implementation of Wright, 1997 [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of scalar and array inputs.
real elemental function spec_vol_elem_buggy_Wright(this, T, S, pressure)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real,           intent(in) :: T        !< potential temperature relative to the surface [degC].
  real,           intent(in) :: S        !< salinity [PSU].
  real,           intent(in) :: pressure !< pressure [Pa].

  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]

  al0 = (a0 + a1*T) +a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*((b2 + b3*T)) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*((c2 + c3*T)) + c5*S)

  spec_vol_elem_buggy_Wright = (lambda + al0*(pressure + p0)) / (pressure + p0)

end function spec_vol_elem_buggy_Wright

!> In situ specific volume anomaly of sea water using a buggy implementation of Wright, 1997 [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of scalar and array inputs.
real elemental function spec_vol_anomaly_elem_buggy_Wright(this, T, S, pressure, spv_ref)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real,           intent(in) :: T        !< potential temperature relative to the surface [degC].
  real,           intent(in) :: S        !< salinity [PSU].
  real,           intent(in) :: pressure !< pressure [Pa].
  real,           intent(in) :: spv_ref  !< A reference specific volume [m3 kg-1].

  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]

  al0 = (a0 + a1*T) +a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*((b2 + b3*T)) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*((c2 + c3*T)) + c5*S)

  spec_vol_anomaly_elem_buggy_Wright = (lambda + (al0 - spv_ref)*(pressure + p0)) / (pressure + p0)

end function spec_vol_anomaly_elem_buggy_Wright

!> Calculate the partial derivatives of density with potential temperature and salinity
!! using the buggy implementation of the equation of state, as fit by Wright, 1997
elemental subroutine calculate_density_derivs_elem_buggy_Wright_loc( T, S, pressure, drho_dT, drho_dS)
  real,               intent(in)  :: T        !< Potential temperature relative to the surface [degC]
  real,               intent(in)  :: S        !< Salinity [PSU]
  real,               intent(in)  :: pressure !< Pressure [Pa]
  real,               intent(out) :: drho_dT  !< The partial derivative of density with potential
                                              !! temperature [kg m-3 degC-1]
  real,               intent(out) :: drho_dS  !< The partial derivative of density with salinity,
                                              !! in [kg m-3 PSU-1]
  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]
  real :: I_denom2 ! The inverse of the square of the denominator of density in the Wright EOS [s4 m-4]

  al0 = (a0 + a1*T) + a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*((b2 + b3*T)) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*((c2 + c3*T)) + c5*S)

  I_denom2 = 1.0 / (lambda + al0*(pressure + p0))
  I_denom2 = I_denom2 *I_denom2
  drho_dT = I_denom2 * &
    (lambda* (b1 + T*(2.0*b2 + 3.0*b3*T) + b5*S) - &
     (pressure+p0) * ( (pressure+p0)*a1 + &
      (c1 + T*(c2*2.0 + c3*3.0*T) + c5*S) ))
  drho_dS = I_denom2 * (lambda* (b4 + b5*T) - &
    (pressure+p0) * ( (pressure+p0)*a2 + (c4 + c5*T) ))

end subroutine calculate_density_derivs_elem_buggy_Wright_loc

!> Wrapper for density_elem_buggy_Wright_loc created to preserve API while calling
!! density_elem_buggy_Wright without "this" variable that causes runtime errors on
!! gpu runs with nvfortran.
elemental subroutine calculate_density_derivs_elem_buggy_Wright(this, T, S, pressure, drho_dT, drho_dS)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real,               intent(in)  :: T        !< Potential temperature relative to the surface [degC]
  real,               intent(in)  :: S        !< Salinity [PSU]
  real,               intent(in)  :: pressure !< Pressure [Pa]
  real,               intent(out) :: drho_dT  !< The partial derivative of density with potential
                                              !! temperature [kg m-3 degC-1]
  real,               intent(out) :: drho_dS  !< The partial derivative of density with salinity,
                                              !! in [kg m-3 PSU-1]

  call calculate_density_derivs_elem_buggy_Wright_loc(T, S, pressure, drho_dT, drho_dS)

end subroutine calculate_density_derivs_elem_buggy_Wright

!> Second derivatives of density with respect to temperature, salinity, and pressure,
!! using the poor implementation of the equation of state, as fit by Wright, 1997
elemental subroutine calculate_density_second_derivs_elem_buggy_Wright(this, T, S, pressure, &
                             drho_ds_ds, drho_ds_dt, drho_dt_dt, drho_ds_dp, drho_dt_dp)
  class(buggy_Wright_EOS), intent(in) :: this     !< This EOS
  real,               intent(in)    :: T          !< Potential temperature referenced to 0 dbar [degC]
  real,               intent(in)    :: S          !< Salinity [PSU]
  real,               intent(in)    :: pressure   !< Pressure [Pa]
  real,               intent(inout) :: drho_ds_ds !< Partial derivative of beta with respect
                                                  !! to S [kg m-3 PSU-2]
  real,               intent(inout) :: drho_ds_dt !< Partial derivative of beta with respect
                                                  !! to T [kg m-3 PSU-1 degC-1]
  real,               intent(inout) :: drho_dt_dt !< Partial derivative of alpha with respect
                                                  !! to T [kg m-3 degC-2]
  real,               intent(inout) :: drho_ds_dp !< Partial derivative of beta with respect
                                                  !! to pressure [kg m-3 PSU-1 Pa-1] = [s2 m-2 PSU-1]
  real,               intent(inout) :: drho_dt_dp !< Partial derivative of alpha with respect
                                                  !! to pressure [kg m-3 degC-1 Pa-1] = [s2 m-2 degC-1]
  ! Local variables
  real :: z0, z1 ! Local work variables [Pa]
  real :: z2, z4 ! Local work variables [m2 s-2]
  real :: z3, z5 ! Local work variables [Pa degC-1]
  real :: z6, z8 ! Local work variables [m2 s-2 degC-1]
  real :: z7     ! A local work variable [m2 s-2 PSU-1]
  real :: z9     ! A local work variable [m3 kg-1]
  real :: z10    ! A local work variable [Pa PSU-1]
  real :: z11    ! A local work variable [Pa m2 s-2 PSU-1] = [kg m s-4 PSU-1]
  real :: z2_2   ! A local work variable [m4 s-4]
  real :: z2_3   ! A local work variable [m6 s-6]
  real :: six    ! A constant that can be adjusted from 6. to 4. to recreate a bug [nondim]

  ! Based on the above expression with common terms factored, there probably exists a more numerically stable
  ! and/or efficient expression

  six = 2.0*this%three  ! When recreating a bug from the original version of this routine, six = 4.

  z0 = T*(b1 + b5*S + T*(b2 + b3*T))
  z1 = (b0 + pressure + b4*S + z0)
  z3 = (b1 + b5*S + T*(2.*b2 + this%three*b3*T))  ! When recreating a bug here this%three = 2.
  z4 = (c0 + c4*S + T*(c1 + c5*S + T*(c2 + c3*T)))
  z5 = (b1 + b5*S + T*(b2 + b3*T) + T*(b2 + 2.*b3*T))
  z6 = c1 + c5*S + T*(c2 + c3*T) + T*(c2 + 2.*c3*T)
  z7 = (c4 + c5*T + a2*z1)
  z8 = (c1 + c5*S + T*(2.*c2 + 3.*c3*T) + a1*z1)
  z9 = (a0 + a2*S + a1*T)
  z10 = (b4 + b5*T)
  z11 = (z10*z4 - z1*z7)
  z2 = (c0 + c4*S + T*(c1 + c5*S + T*(c2 + c3*T)) + z9*z1)
  z2_2 = z2*z2
  z2_3 = z2_2*z2

  drho_ds_ds = (z10*(c4 + c5*T) - a2*z10*z1 - z10*z7)/z2_2 - (2.*(c4 + c5*T + z9*z10 + a2*z1)*z11)/z2_3
  drho_ds_dt = (z10*z6 - z1*(c5 + a2*z5) + b5*z4 - z5*z7)/z2_2 - (2.*(z6 + z9*z5 + a1*z1)*z11)/z2_3
  drho_dt_dt = (z3*z6 - z1*(2.*c2 + 6.*c3*T + a1*z5) + (2.*b2 + six*b3*T)*z4 - z5*z8)/z2_2 - &
                  (2.*(z6 + z9*z5 + a1*z1)*(z3*z4 - z1*z8))/z2_3
  drho_ds_dp = (-c4 - c5*T - 2.*a2*z1)/z2_2 - (2.*z9*z11)/z2_3
  drho_dt_dp = (-c1 - c5*S - T*(2.*c2 + 3.*c3*T) - 2.*a1*z1)/z2_2 - (2.*z9*(z3*z4 - z1*z8))/z2_3

end subroutine calculate_density_second_derivs_elem_buggy_Wright

!> Calculate the partial derivatives of specific volume with temperature and salinity
!! using the poor implementation of the equation of state, as fit by Wright, 1997
elemental subroutine calculate_specvol_derivs_elem_buggy_Wright(this, T, S, pressure, dSV_dT, dSV_dS)
  class(buggy_Wright_EOS), intent(in) :: this   !< This EOS
  real,               intent(in)    :: T        !< Potential temperature [degC]
  real,               intent(in)    :: S        !< Salinity [PSU]
  real,               intent(in)    :: pressure !< Pressure [Pa]
  real,               intent(inout) :: dSV_dT   !< The partial derivative of specific volume with
                                                !! potential temperature [m3 kg-1 degC-1]
  real,               intent(inout) :: dSV_dS   !< The partial derivative of specific volume with
                                                !! salinity [m3 kg-1 PSU-1]
  ! Local variables
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]
  real :: I_denom ! The inverse of the denominator of specific volume in the Wright EOS [Pa-1]

! al0 = (a0 + a1*T) + a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*((b2 + b3*T)) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*((c2 + c3*T)) + c5*S)

  ! SV = al0 + lambda / (pressure + p0)

  I_denom = 1.0 / (pressure + p0)
  dSV_dT = (a1 + I_denom * (c1 + T*((2.0*c2 + 3.0*c3*T)) + c5*S)) - &
              (I_denom**2 * lambda) *  (b1 + T*((2.0*b2 + 3.0*b3*T)) + b5*S)
  dSV_dS = (a2 + I_denom * (c4 + c5*T)) - &
              (I_denom**2 * lambda) *  (b4 + b5*T)

end subroutine calculate_specvol_derivs_elem_buggy_Wright

!> Compute the in situ density of sea water (rho) and the compressibility (drho/dp == C_sound^-2)
!! at the given salinity, potential temperature and pressure
!! using the poor implementation of the equation of state, as fit by Wright, 1997
elemental subroutine calculate_compress_elem_buggy_Wright(this, T, S, pressure, rho, drho_dp)
  class(buggy_Wright_EOS), intent(in) :: this !< This EOS
  real,               intent(in)  :: T        !< Potential temperature relative to the surface [degC]
  real,               intent(in)  :: S        !< Salinity [PSU]
  real,               intent(in)  :: pressure !< Pressure [Pa]
  real,               intent(out) :: rho      !< In situ density [kg m-3]
  real,               intent(out) :: drho_dp  !< The partial derivative of density with pressure
                                              !! (also the inverse of the square of sound speed)
                                              !! [s2 m-2].

  ! Local variables
  real :: al0     ! The specific volume at 0 lambda in the Wright EOS [m3 kg-1]
  real :: p0      ! The pressure offset in the Wright EOS [Pa]
  real :: lambda  ! The sound speed squared at 0 alpha in the Wright EOS [m2 s-2]
  real :: I_denom ! The inverse of the denominator of density in the Wright EOS [s2 m-2]

  al0 = (a0 + a1*T) +a2*S
  p0 = (b0 + b4*S) + T * (b1 + T*((b2 + b3*T)) + b5*S)
  lambda = (c0 +c4*S) + T * (c1 + T*((c2 + c3*T)) + c5*S)

  I_denom = 1.0 / (lambda + al0*(pressure + p0))
  rho = (pressure + p0) * I_denom
  drho_dp = lambda * I_denom * I_denom

end subroutine calculate_compress_elem_buggy_Wright

!> Calculates analytical and nearly-analytical integrals, in pressure across layers, to determine
!! the layer-average specific volumes.  There are essentially no free assumptions, apart from a
!! truncation in the series for log(1-eps/1+eps) that assumes that |eps| < 0.34.
subroutine avg_spec_vol_buggy_Wright(T, S, p_t, dp, SpV_avg, start, npts)
  real, dimension(:), intent(in)    :: T         !< Potential temperature relative to the surface
                                                 !! [degC].
  real, dimension(:), intent(in)    :: S         !< Salinity [PSU].
  real, dimension(:), intent(in)    :: p_t       !< Pressure at the top of the layer [Pa]
  real, dimension(:), intent(in)    :: dp        !< Pressure change in the layer [Pa]
  real, dimension(:), intent(inout) :: SpV_avg   !< The vertical average specific volume
                                                 !! in the layer [m3 kg-1]
  integer,            intent(in)    :: start     !< the starting point in the arrays.
  integer,            intent(in)    :: npts      !< the number of values to calculate.

  ! Local variables
  real :: al0        ! A term in the Wright EOS [m3 kg-1]
  real :: p0         ! A term in the Wright EOS [Pa]
  real :: lambda     ! A term in the Wright EOS [m2 s-2]
  real :: eps2       ! The square of a nondimensional ratio [nondim]
  real :: I_pterm    ! The inverse of p0 plus p_ave [Pa-1].
  real, parameter :: C1_3 = 1.0/3.0, C1_7 = 1.0/7.0, C1_9 = 1.0/9.0 ! Rational constants [nondim]
  integer :: j

  !  alpha(j) = al0 + lambda / (pressure(j) + p0)
  do j=start,start+npts-1
    al0 = a0 + (a1*T(j) + a2*S(j))
    p0 = b0 + ( b4*S(j) + T(j) * (b1 + (T(j)*(b2 + b3*T(j)) + b5*S(j))) )
    lambda = c0 + ( c4*S(j) + T(j) * (c1 + (T(j)*(c2 + c3*T(j)) + c5*S(j))) )

    I_pterm = 1.0 / (p0 + (p_t(j) + 0.5*dp(j)))
    eps2 = (0.5 * dp(j) * I_pterm)**2
    SpV_avg(j) = al0 + (lambda * I_pterm) * &
                         (1.0 + eps2*(C1_3 + eps2*(0.2 + eps2*(C1_7 + eps2*C1_9))))
  enddo
end subroutine avg_spec_vol_buggy_Wright

!> Return the range of temperatures, salinities and pressures for which the reduced-range equation
!! of state from Wright (1997) has been fitted to observations.  Care should be taken when applying
!! this equation of state outside of its fit range.
subroutine EoS_fit_range_buggy_Wright(this, T_min, T_max, S_min, S_max, p_min, p_max)
  class(buggy_Wright_EOS), intent(in) :: this   !< This EOS
  real, optional, intent(out) :: T_min !< The minimum potential temperature over which this EoS is fitted [degC]
  real, optional, intent(out) :: T_max !< The maximum potential temperature over which this EoS is fitted [degC]
  real, optional, intent(out) :: S_min !< The minimum practical salinity over which this EoS is fitted [PSU]
  real, optional, intent(out) :: S_max !< The maximum practical salinity over which this EoS is fitted [PSU]
  real, optional, intent(out) :: p_min !< The minimum pressure over which this EoS is fitted [Pa]
  real, optional, intent(out) :: p_max !< The maximum pressure over which this EoS is fitted [Pa]

  if (present(T_min)) T_min = -2.0
  if (present(T_max)) T_max = 30.0
  if (present(S_min)) S_min = 28.0
  if (present(S_max)) S_max = 38.0
  if (present(p_min)) p_min = 0.0
  if (present(p_max)) p_max = 5.0e7

end subroutine EoS_fit_range_buggy_Wright

!> Calculates analytical and nearly-analytical integrals, in geopotential across layers, of pressure
!! anomalies, which are required for calculating the finite-volume form pressure accelerations in a
!! Boussinesq model.  There are essentially no free assumptions, apart from the use of Boole's rule
!! rule to do the horizontal integrals, and from a truncation in the series for log(1-eps/1+eps)
!! that assumes that |eps| < 0.34.
subroutine int_density_dz_wright_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, dpa_a, &
                                 intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, MassWghtInterp, &
                                 rho_scale, pres_scale, temp_scale, saln_scale, Z_0p_a)
  type(Box_t),         intent(in)  :: bxH0     !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0     !< The u-point box of the whole column,
                                                !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0     !< The v-point box of the whole column,
                                                !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHface  !< h-points on both sides of the u and v faces,
                                               !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(RealArray_t),    intent(in)  :: T_a      !< Potential temperature relative to the surface
                                                !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a      !< Salinity [S ~> PSU].
  type(RealArray_t),    intent(in)  :: e_a      !< Height of interfaces [Z ~> m]
  real,                 intent(in)  :: rho_ref  !< A mean density [R ~> kg m-3], that is subtracted
                                                !! out to reduce the magnitude of each of the integrals.
                                                !! (The pressure is calculated as p~=-z*rho_0*G_e.)
  real,                 intent(in)  :: rho_0    !< Density [R ~> kg m-3], that is used
                                                !! to calculate the pressure (as p~=-z*rho_0*G_e)
                                                !! used in the equation of state.
  real,                 intent(in)  :: G_e      !< The Earth's gravitational acceleration
                                                !! [L2 Z-1 T-2 ~> m s-2].
  type(RealArray_t),    intent(inout) :: dpa_a  !< The change in the pressure anomaly across the
                                                !! layer [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(inout) :: intz_dpa_a !< The integral through the thickness of the layer
                                                !! of the pressure anomaly relative to the anomaly
                                                !! at the top of the layer [R Z L2 T-2 ~> Pa m].
  type(RealArray_t),    intent(inout) :: intx_dpa_a !< The integral in x of the difference between the
                                                !! pressure anomaly at the top and bottom of the
                                                !! layer divided by the x grid spacing [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(inout) :: inty_dpa_a !< The integral in y of the difference between the
                                                !! pressure anomaly at the top and bottom of the
                                                !! layer divided by the y grid spacing [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(in)  :: bathyT_a !< The depth of the bathymetry [Z ~> m].
  type(RealArray_t),    intent(in)  :: SSH_a     !< The sea surface height [Z ~> m]
  real,                 intent(in)  :: dz_neglect !< A miniscule thickness change [Z ~> m].
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  real,                 intent(in)  :: rho_scale !< A multiplicative factor by which to scale density
                                                 !! from kg m-3 to the desired units [R m3 kg-1 ~> 1]
  real,                 intent(in)  :: pres_scale !< A multiplicative factor to convert pressure
                                                 !! into Pa [Pa T2 R-1 L-2 ~> 1].
  real,                 intent(in)  :: temp_scale  !< A multiplicative factor by which to scale
                            !! temperature into degC [degC C-1 ~> 1]
  real,                 intent(in)  :: saln_scale !< A multiplicative factor to convert pressure
                            !! into PSU [PSU S-1 ~> 1].
  type(RealArray_t),    intent(in)  :: Z_0p_a    !< The height at which the pressure is 0 [Z ~> m]

  ! Local variables
  integer :: kstart, kend ! The first and last layers to work on, the k-range of bxH0
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: al0_2d ! A term in the Wright EOS [m3 kg-1]
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: p0_2d  ! A term in the Wright EOS [Pa]
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: lambda_2d ! A term in the Wright EOS [m2 s-2]
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: z0pres ! The height at which the pressure is zero [Z ~> m]
  real :: al0        ! A term in the Wright EOS [m3 kg-1]
  real :: p0         ! A term in the Wright EOS [Pa]
  real :: lambda     ! A term in the Wright EOS [m2 s-2]
  real :: rho_anom   ! The density anomaly from rho_ref [kg m-3].
  real :: eps, eps2  ! A nondimensional ratio and its square [nondim]
  real :: rem        ! [kg m-1 s-2]
  real :: GxRho      ! The gravitational acceleration times density and unit conversion factors [Pa Z-1 ~> kg m-2 s-2]
  real :: g_Earth    ! The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
  real :: I_Rho      ! The inverse of the Boussinesq density [m3 kg-1]
  real :: rho_ref_mks ! The reference density in MKS units [kg m-3]
  real :: p_ave      ! The layer averaged pressure [Pa]
  real :: I_al0      ! The inverse of al0 [kg m-3]
  real :: I_Lzz      ! The inverse of the denominator [Pa-1]
  real :: dz         ! The layer thickness [Z ~> m].
  real :: hWght      ! A pressure-thickness below topography [Z ~> m].
  real :: hL, hR     ! Pressure-thicknesses of the columns to the left and right [Z ~> m].
  real :: iDenom     ! The inverse of the denominator in the weights [Z-2 ~> m-2].
  real :: hWt_LL, hWt_LR ! hWt_LA is the weighted influence of A on the left column [nondim].
  real :: hWt_RL, hWt_RR ! hWt_RA is the weighted influence of A on the right column [nondim].
  real :: wt_L, wt_R ! The linear weights of the left and right columns [nondim].
  real :: wtT_L, wtT_R ! The weights for tracers from the left and right columns [nondim].
  real :: intz(5)    ! The gravitational acceleration times the integrals of density
                     ! with height at the 5 sub-column locations [R L2 T-2 ~> Pa].
  real :: Pa_to_RL2_T2 ! A conversion factor of pressures from Pa to the output units indicated by
                       ! pres_scale [R L2 T-2 Pa-1 ~> 1].
  real :: a1s        ! Partly rescaled version of a1 [m3 kg-1 C-1 ~> m3 kg-1 degC-1]
  real :: a2s        ! Partly rescaled version of a2 [m3 kg-1 S-1 ~> m3 kg-1 PSU-1]
  real :: b1s        ! Partly rescaled version of b1 [Pa C-1 ~> Pa degC-1]
  real :: b2s        ! Partly rescaled version of b2 [Pa C-2 ~> Pa degC-2]
  real :: b3s        ! Partly rescaled version of b3 [Pa C-3 ~> Pa degC-3]
  real :: b4s        ! Partly rescaled version of b4 [Pa S-1 ~> Pa PSU-1]
  real :: b5s        ! Partly rescaled version of b5 [Pa C-1 S-1 ~> Pa degC-1 PSU-1]
  real :: c1s        ! Partly rescaled version of c1 [m2 s-2 C-1 ~> m2 s-2 degC-1]
  real :: c2s        ! Partly rescaled version of c2 [m2 s-2 C-2 ~> m2 s-2 degC-2]
  real :: c3s        ! Partly rescaled version of c3 [m2 s-2 C-3 ~> m2 s-2 degC-3]
  real :: c4s        ! Partly rescaled version of c4 [m2 s-2 S-1 ~> m2 s-2 PSU-1]
  real :: c5s        ! Partly rescaled version of c5 [m2 s-2 C-1 S-1 ~> m2 s-2 degC-1 PSU-1]
  logical :: do_massWeight ! Indicates whether to do mass weighting.
  logical :: top_massWeight ! Indicates whether to do mass weighting the sea surface
  real, parameter :: C1_3 = 1.0/3.0, C1_7 = 1.0/7.0    ! Rational constants [nondim]
  real, parameter :: C1_9 = 1.0/9.0, C1_90 = 1.0/90.0  ! Rational constants [nondim]
  integer :: i, j, m
  real, dimension(:,:), contiguous, pointer :: T ! Layer k of T_a [C ~> degC]
  real, dimension(:,:), contiguous, pointer :: S ! Layer k of S_a [S ~> PSU]
  real, dimension(:,:), contiguous, pointer :: dpa ! Layer k of dpa_a [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: intz_dpa ! Layer k of intz_dpa_a [R Z L2 T-2 ~> Pa m]
  real, dimension(:,:), contiguous, pointer :: intx_dpa ! Layer k of intx_dpa_a [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: inty_dpa ! Layer k of inty_dpa_a [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: bathyT ! bathyT_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: SSH ! SSH_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: Z_0p ! Z_0p_a viewed as an array [Z ~> m]
  real, dimension(:,:), contiguous, pointer :: z_t ! Height at the top of the layer in depth units [Z ~> m].
  real, dimension(:,:), contiguous, pointer :: z_b ! Height at the top of the layer [Z ~> m].
  integer :: k   ! Layer index to calculate integrals for
  real, dimension(:,:,:), contiguous, pointer :: view3d ! A 3-d view of a container, used to point at its layer k

  kstart = bxH0%idxS(3) ; kend = bxH0%idxE(3)
  nullify(intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, Z_0p)
  if (bathyT_a%associated()) call bathyT_a%view(bathyT)
  if (SSH_a%associated()) call SSH_a%view(SSH)
  if (Z_0p_a%associated()) call Z_0p_a%view(Z_0p)
  do k=kstart,kend
    call e_a%view(view3d)
    z_t(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    z_b(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k+1)
    call T_a%view(view3d) ; T(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    call S_a%view(view3d) ; S(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    call dpa_a%view(view3d) ; dpa(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    if (intz_dpa_a%associated()) then
      call intz_dpa_a%view(view3d) ; intz_dpa(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif
    if (intx_dpa_a%associated()) then
      call intx_dpa_a%view(view3d) ; intx_dpa(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif
    if (inty_dpa_a%associated()) then
      call inty_dpa_a%view(view3d) ; inty_dpa(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif

    ! These array bounds work for the indexing convention of the input arrays, but
    ! on the computational domain defined for the output arrays.

    GxRho = pres_scale * G_e * rho_0 ; g_Earth = pres_scale * G_e
    Pa_to_RL2_T2 = 1.0 / pres_scale
    g_Earth = g_Earth * rho_scale
    rho_ref_mks = rho_ref / rho_scale ; I_Rho = rho_scale / rho_0
    if (Z_0p_a%associated()) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        z0pres(i,j) = Z_0p(i,j)
      enddo
    else
      do concurrent (j=e_a%lb(2):e_a%ub(2), i=e_a%lb(1):e_a%ub(1))
        z0pres(i,j) = 0.0
      enddo
    endif

    a1s = a1 ; a2s = a2
    b1s = b1 ; b2s = b2 ; b3s = b3 ; b4s = b4 ; b5s = b5
    c1s = c1 ; c2s = c2 ; c3s = c3 ; c4s = c4 ; c5s = c5

    if (temp_scale /= 1.0) then
      a1s = a1s * temp_scale
      b1s = b1s * temp_scale    ; b2s = b2s * temp_scale**2
      b3s = b3s * temp_scale**3 ; b5s = b5s * temp_scale
      c1s = c1s * temp_scale    ; c2s = c2s * temp_scale**2
      c3s = c3s * temp_scale**3 ; c5s = c5s * temp_scale
    endif

    if (saln_scale /= 1.0) then
      a2s = a2s * saln_scale
      b4s = b4s * saln_scale ; b5s = b5s * saln_scale
      c4s = c4s * saln_scale ; c5s = c5s * saln_scale
    endif

    do_massWeight = BTEST(MassWghtInterp, 0)   ! True for odd values
    top_massWeight = BTEST(MassWghtInterp, 1)   ! True if the 2 bit is set

    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
      al0_2d(i,j) = (a0 + a1s*T(i,j)) + a2s*S(i,j)
      p0_2d(i,j) = (b0 + b4s*S(i,j)) + T(i,j) * (b1s + T(i,j)*((b2s + b3s*T(i,j))) + b5s*S(i,j))
      lambda_2d(i,j) = (c0 +c4s*S(i,j)) + T(i,j) * (c1s + T(i,j)*((c2s + c3s*T(i,j))) + c5s*S(i,j))

      al0 = al0_2d(i,j) ; p0 = p0_2d(i,j) ; lambda = lambda_2d(i,j)

      dz = z_t(i,j) - z_b(i,j)
      p_ave = -GxRho*(0.5*(z_t(i,j)+z_b(i,j)) - z0pres(i,j))

      I_al0 = 1.0 / al0
      I_Lzz = 1.0 / (p0 + (lambda * I_al0) + p_ave)
      eps = 0.5*GxRho*dz*I_Lzz ; eps2 = eps*eps

  !     rho(j) = (pressure(j) + p0) / (lambda + al0*(pressure(j) + p0))

      rho_anom = (p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks
      rem = I_Rho * (lambda * I_al0**2) * eps2 * &
            (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2)))
      dpa(i,j) = Pa_to_RL2_T2 * (g_Earth*rho_anom*dz - 2.0*eps*rem)
      if (intz_dpa_a%associated()) &
        intz_dpa(i,j) = Pa_to_RL2_T2 * (0.5*g_Earth*rho_anom*dz**2 - dz*(1.0+eps)*rem)
    enddo

    if (intx_dpa_a%associated()) then
      do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1)) &
          DO_LOCALITY(local(hWght, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L, wt_R, wtT_L, wtT_R, al0, p0)) &
          DO_LOCALITY(local(lambda, dz, p_ave, I_al0, I_Lzz, eps, eps2, intz, m))
        ! hWght is the distance measure by which the cell is violation of
        ! hydrostatic consistency. For large hWght we bias the interpolation of
        ! T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0
        if (do_massWeight) &
          hWght = max(0., -bathyT(i,j)-z_t(i+1,j), -bathyT(i+1,j)-z_t(i,j))
        if (top_massWeight) &
          hWght = max(hWght, z_b(i+1,j)-SSH(i,j), z_b(i,j)-SSH(i+1,j))
        if (hWght > 0.) then
          hL = (z_t(i,j) - z_b(i,j)) + dz_neglect
          hR = (z_t(i+1,j) - z_b(i+1,j)) + dz_neglect
          hWght = hWght * ( (hL-hR)/(hL+hR) )**2
          iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
          hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
          hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom
        else
          hWt_LL = 1.0 ; hWt_LR = 0.0 ; hWt_RR = 1.0 ; hWt_RL = 0.0
        endif

        intz(1) = dpa(i,j) ; intz(5) = dpa(i+1,j)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          al0 = (wtT_L*al0_2d(i,j)) + (wtT_R*al0_2d(i+1,j))
          p0 = (wtT_L*p0_2d(i,j)) + (wtT_R*p0_2d(i+1,j))
          lambda = (wtT_L*lambda_2d(i,j)) + (wtT_R*lambda_2d(i+1,j))

          dz = (wt_L*(z_t(i,j) - z_b(i,j))) + (wt_R*(z_t(i+1,j) - z_b(i+1,j)))
          p_ave = -GxRho*((wt_L * (0.5*(z_t(i,j)+z_b(i,j)) - z0pres(i,j))) + &
                          (wt_R * (0.5*(z_t(i+1,j)+z_b(i+1,j)) - z0pres(i+1,j))))

          I_al0 = 1.0 / al0
          I_Lzz = 1.0 / (p0 + (lambda * I_al0) + p_ave)
          eps = 0.5*GxRho*dz*I_Lzz ; eps2 = eps*eps

          intz(m) = Pa_to_RL2_T2 * ( g_Earth*dz*((p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks) - 2.0*eps * &
                    I_Rho * (lambda * I_al0**2) * eps2 * (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2))) )
        enddo
        ! Use Boole's rule to integrate the values.
        intx_dpa(i,j) = C1_90*(7.0*(intz(1)+intz(5)) + 32.0*(intz(2)+intz(4)) + 12.0*intz(3))
      enddo
    endif

    if (inty_dpa_a%associated()) then
      do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1)) &
          DO_LOCALITY(local(hWght, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L, wt_R, wtT_L, wtT_R, al0, p0)) &
          DO_LOCALITY(local(lambda, dz, p_ave, I_al0, I_Lzz, eps, eps2, intz, m))
        ! hWght is the distance measure by which the cell is violation of
        ! hydrostatic consistency. For large hWght we bias the interpolation of
        ! T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0
        if (do_massWeight) &
          hWght = max(0., -bathyT(i,j)-z_t(i,j+1), -bathyT(i,j+1)-z_t(i,j))
        if (top_massWeight) &
          hWght = max(hWght, z_b(i,j+1)-SSH(i,j), z_b(i,j)-SSH(i,j+1))
        if (hWght > 0.) then
          hL = (z_t(i,j) - z_b(i,j)) + dz_neglect
          hR = (z_t(i,j+1) - z_b(i,j+1)) + dz_neglect
          hWght = hWght * ( (hL-hR)/(hL+hR) )**2
          iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
          hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
          hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom
        else
          hWt_LL = 1.0 ; hWt_LR = 0.0 ; hWt_RR = 1.0 ; hWt_RL = 0.0
        endif

        intz(1) = dpa(i,j) ; intz(5) = dpa(i,j+1)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          al0 = (wtT_L*al0_2d(i,j)) + (wtT_R*al0_2d(i,j+1))
          p0 = (wtT_L*p0_2d(i,j)) + (wtT_R*p0_2d(i,j+1))
          lambda = (wtT_L*lambda_2d(i,j)) + (wtT_R*lambda_2d(i,j+1))

          dz = (wt_L*(z_t(i,j) - z_b(i,j))) + (wt_R*(z_t(i,j+1) - z_b(i,j+1)))
          p_ave = -GxRho*((wt_L*(0.5*(z_t(i,j)+z_b(i,j))-z0pres(i,j))) + &
                          (wt_R*(0.5*(z_t(i,j+1)+z_b(i,j+1))-z0pres(i,j+1))))

          I_al0 = 1.0 / al0
          I_Lzz = 1.0 / (p0 + (lambda * I_al0) + p_ave)
          eps = 0.5*GxRho*dz*I_Lzz ; eps2 = eps*eps

          intz(m) = Pa_to_RL2_T2 * ( g_Earth*dz*((p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks) - 2.0*eps * &
                    I_Rho * (lambda * I_al0**2) * eps2 * (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2))) )
        enddo
        ! Use Boole's rule to integrate the values.
        inty_dpa(i,j) = C1_90*(7.0*(intz(1)+intz(5)) + 32.0*(intz(2)+intz(4)) + 12.0*intz(3))
      enddo
    endif
  enddo

end subroutine int_density_dz_wright_fortran

!> Runs int_density_dz_wright_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the INT_DENSITY_DZ_WRIGHT_MODE environment variable.
subroutine int_density_dz_wright(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, dpa_a, intz_dpa_a, &
                                 intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, MassWghtInterp, rho_scale, &
                                 pres_scale, temp_scale, saln_scale, Z_0p_a)
  type(Box_t),         intent(in)  :: bxH0     !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0     !< The u-point box of the whole column,
                                                !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0     !< The v-point box of the whole column,
                                                !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHface  !< h-points on both sides of the u and v faces,
                                               !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(RealArray_t),    intent(in)  :: T_a      !< Potential temperature relative to the surface
                                                !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a      !< Salinity [S ~> PSU].
  type(RealArray_t),    intent(in)  :: e_a      !< Height of interfaces [Z ~> m]
  real,                 intent(in)  :: rho_ref  !< A mean density [R ~> kg m-3], that is subtracted
                                                !! out to reduce the magnitude of each of the integrals.
                                                !! (The pressure is calculated as p~=-z*rho_0*G_e.)
  real,                 intent(in)  :: rho_0    !< Density [R ~> kg m-3], that is used
                                                !! to calculate the pressure (as p~=-z*rho_0*G_e)
                                                !! used in the equation of state.
  real,                 intent(in)  :: G_e      !< The Earth's gravitational acceleration
                                                !! [L2 Z-1 T-2 ~> m s-2].
  type(RealArray_t),    intent(inout) :: dpa_a  !< The change in the pressure anomaly across the
                                                !! layer [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(inout) :: intz_dpa_a !< The integral through the thickness of the layer
                                                !! of the pressure anomaly relative to the anomaly
                                                !! at the top of the layer [R Z L2 T-2 ~> Pa m].
  type(RealArray_t),    intent(inout) :: intx_dpa_a !< The integral in x of the difference between the
                                                !! pressure anomaly at the top and bottom of the
                                                !! layer divided by the x grid spacing [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(inout) :: inty_dpa_a !< The integral in y of the difference between the
                                                !! pressure anomaly at the top and bottom of the
                                                !! layer divided by the y grid spacing [R L2 T-2 ~> Pa].
  type(RealArray_t),    intent(in)  :: bathyT_a !< The depth of the bathymetry [Z ~> m].
  type(RealArray_t),    intent(in)  :: SSH_a     !< The sea surface height [Z ~> m]
  real,                 intent(in)  :: dz_neglect !< A miniscule thickness change [Z ~> m].
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  real,                 intent(in)  :: rho_scale !< A multiplicative factor by which to scale density
                                                 !! from kg m-3 to the desired units [R m3 kg-1 ~> 1]
  real,                 intent(in)  :: pres_scale !< A multiplicative factor to convert pressure
                                                 !! into Pa [Pa T2 R-1 L-2 ~> 1].
  real,                 intent(in)  :: temp_scale  !< A multiplicative factor by which to scale
                            !! temperature into degC [degC C-1 ~> 1]
  real,                 intent(in)  :: saln_scale !< A multiplicative factor to convert pressure
                            !! into PSU [PSU S-1 ~> 1].
  type(RealArray_t),    intent(in)  :: Z_0p_a    !< The height at which the pressure is 0 [Z ~> m]

  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxU0_c, bxV0_c, bxHface_c
  type(RealArray_C)  :: T_c, S_c, e_c, dpa_c, intz_dpa_c, intx_dpa_c, inty_dpa_c, bathyT_c, SSH_c, Z_0p_c
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "int_density_dz_wright"
  mode = getenv_mode("INT_DENSITY_DZ_WRIGHT_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxU0", bxU0)
        call rec%add("_bxV0", bxV0)
        call rec%add("_bxHface", bxHface)
        call rec%add("_T", T_a)
        call rec%add("_S", S_a)
        call rec%add("_e", e_a)
        call rec%add("_rho_ref", rho_ref)
        call rec%add("_rho_0", rho_0)
        call rec%add("_G_e", G_e)
        call rec%add("_dpa_before", dpa_a)
        call rec%add("_intz_dpa_before", intz_dpa_a)
        call rec%add("_intx_dpa_before", intx_dpa_a)
        call rec%add("_inty_dpa_before", inty_dpa_a)
        call rec%add("_bathyT", bathyT_a)
        call rec%add("_SSH", SSH_a)
        call rec%add("_dz_neglect", dz_neglect)
        call rec%add("_MassWghtInterp", MassWghtInterp)
        call rec%add("_rho_scale", rho_scale)
        call rec%add("_pres_scale", pres_scale)
        call rec%add("_temp_scale", temp_scale)
        call rec%add("_saln_scale", saln_scale)
        call rec%add("_Z_0p", Z_0p_a)
      endif

      call int_density_dz_wright_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, dpa_a, &
                                         intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, &
                                         MassWghtInterp, rho_scale, pres_scale, temp_scale, saln_scale, Z_0p_a)

      if (capture) then
        call rec%add("_dpa_after", dpa_a)
        call rec%add("_intz_dpa_after", intz_dpa_a)
        call rec%add("_intx_dpa_after", intx_dpa_a)
        call rec%add("_inty_dpa_after", inty_dpa_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxU0_c = bxU0%to_c()
      bxV0_c = bxV0%to_c()
      bxHface_c = bxHface%to_c()
      T_c = T_a%to_c()
      S_c = S_a%to_c()
      e_c = e_a%to_c()
      dpa_c = dpa_a%to_c()
      intz_dpa_c = intz_dpa_a%to_c()
      intx_dpa_c = intx_dpa_a%to_c()
      inty_dpa_c = inty_dpa_a%to_c()
      bathyT_c = bathyT_a%to_c()
      SSH_c = SSH_a%to_c()
      Z_0p_c = Z_0p_a%to_c()
      call turbotmp_int_density_dz_wright_bridge(bxH0_c, bxU0_c, bxV0_c, bxHface_c, T_c, S_c, e_c, rho_ref, rho_0, &
                                                 G_e, dpa_c, intz_dpa_c, intx_dpa_c, inty_dpa_c, bathyT_c, SSH_c, &
                                                 dz_neglect, int(MassWghtInterp, c_int), rho_scale, pres_scale, &
                                                 temp_scale, saln_scale, Z_0p_c)
#endif

    case default
      call int_density_dz_wright_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, dpa_a, &
                                         intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, &
                                         MassWghtInterp, rho_scale, pres_scale, temp_scale, saln_scale, Z_0p_a)

  end select

end subroutine int_density_dz_wright

!> Calculates analytical and nearly-analytical integrals, in pressure across layers, of geopotential
!! anomalies, which are required for calculating the finite-volume form pressure accelerations in a
!! non-Boussinesq model.  There are essentially no free assumptions, apart from the use of Boole's
!! rule to do the horizontal integrals, and from a truncation in the series for log(1-eps/1+eps)
!! that assumes that |eps| < 0.34.
subroutine int_spec_vol_dp_wright_fortran(bxH0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, spv_ref, dza_a, intp_dza_a, &
                                  intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_neglect, MassWghtInterp, SV_scale, &
                                  pres_scale, temp_scale, saln_scale)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0      !< The u-point box of the whole column,
                                                 !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0      !< The v-point box of the whole column,
                                                 !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHdza    !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                !! computed
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> PSU].
  type(RealArray_t),    intent(in)  :: p_a       !< Interface pressures [R L2 T-2 ~> Pa].
  real,                 intent(in)  :: spv_ref   !< A mean specific volume that is subtracted out
                            !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                            !! The calculation is mathematically identical with different values of
                            !! spv_ref, but this reduces the effects of roundoff.
  type(RealArray_t),    intent(inout) :: dza_a   !< The change in the geopotential anomaly across
                                                 !! the layer [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(inout) :: intp_dza_a !< The integral in pressure through the layer of
                                                 !! the geopotential anomaly relative to the anomaly
                                                 !! at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
  type(RealArray_t),    intent(inout) :: intx_dza_a !< The integral in x of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the x grid spacing
                                                 !! [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(inout) :: inty_dza_a !< The integral in y of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the y grid spacing
                                                 !! [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(in)  :: bathyP_a  !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: P_surf_a  !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
  real,                 intent(in)  :: dP_neglect !< A miniscule pressure change with
                                                 !! the same units as p_t [R L2 T-2 ~> Pa]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  real,                 intent(in)  :: SV_scale  !< A multiplicative factor by which to scale specific
                            !! volume from m3 kg-1 to the desired units [kg m-3 R-1 ~> 1]
  real,                 intent(in)  :: pres_scale !< A multiplicative factor to convert pressure
                            !! into Pa [Pa T2 R-1 L-2 ~> 1].
  real,                 intent(in)  :: temp_scale  !< A multiplicative factor by which to scale
                            !! temperature into degC [degC C-1 ~> 1]
  real,                 intent(in)  :: saln_scale !< A multiplicative factor to convert pressure
                            !! into PSU [PSU S-1 ~> 1].

  ! Local variables
  integer :: kstart, kend ! The first and last layers to work on, the k-range of bxH0
  real, dimension(p_a%lb(1):p_a%ub(1),p_a%lb(2):p_a%ub(2)) :: al0_2d ! A term in the Wright EOS [R-1 ~> m3 kg-1]
  real, dimension(p_a%lb(1):p_a%ub(1),p_a%lb(2):p_a%ub(2)) :: p0_2d  ! A term in the Wright EOS [R L2 T-2 ~> Pa]
  real, dimension(p_a%lb(1):p_a%ub(1),p_a%lb(2):p_a%ub(2)) :: lambda_2d ! A term in the Wright EOS [L2 T-2 ~> m2 s-2]
  real :: al0        ! A term in the Wright EOS [R-1 ~> m3 kg-1]
  real :: p0         ! A term in the Wright EOS [R L2 T-2 ~> Pa]
  real :: lambda     ! A term in the Wright EOS [L2 T-2 ~> m2 s-2]
  real :: al0_scale  ! Scaling factor to convert al0 from MKS units [kg m-3 R-1 ~> 1]
  real :: p0_scale   ! Scaling factor to convert p0 from MKS units [R L2 T-2 Pa-1 ~> 1]
  real :: lam_scale  ! Scaling factor to convert lambda from MKS units [L2 s2 T-2 m-2 ~> 1]
  real :: p_ave      ! The layer average pressure [R L2 T-2 ~> Pa]
  real :: rem        ! [L2 T-2 ~> m2 s-2]
  real :: eps, eps2  ! A nondimensional ratio and its square [nondim]
  real :: alpha_anom ! The depth averaged specific volume anomaly [R-1 ~> m3 kg-1].
  real :: dp         ! The pressure change through a layer [R L2 T-2 ~> Pa].
  real :: hWght      ! A pressure-thickness below topography [R L2 T-2 ~> Pa].
  real :: hL, hR     ! Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa].
  real :: iDenom     ! The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2].
  real :: hWt_LL, hWt_LR ! hWt_LA is the weighted influence of A on the left column [nondim].
  real :: hWt_RL, hWt_RR ! hWt_RA is the weighted influence of A on the right column [nondim].
  real :: wt_L, wt_R ! The linear weights of the left and right columns [nondim].
  real :: wtT_L, wtT_R ! The weights for tracers from the left and right columns [nondim].
  real :: intp(5)    ! The integrals of specific volume with pressure at the
                     ! 5 sub-column locations [L2 T-2 ~> m2 s-2].
  real :: a1s        ! Partly rescaled version of a1 [m3 kg-1 C-1 ~> m3 kg-1 degC-1]
  real :: a2s        ! Partly rescaled version of a2 [m3 kg-1 S-1 ~> m3 kg-1 PSU-1]
  real :: b1s        ! Partly rescaled version of b1 [Pa C-1 ~> Pa degC-1]
  real :: b2s        ! Partly rescaled version of b2 [Pa C-2 ~> Pa degC-2]
  real :: b3s        ! Partly rescaled version of b3 [Pa C-3 ~> Pa degC-3]
  real :: b4s        ! Partly rescaled version of b4 [Pa S-1 ~> Pa PSU-1]
  real :: b5s        ! Partly rescaled version of b5 [Pa C-1 S-1 ~> Pa degC-1 PSU-1]
  real :: c1s        ! Partly rescaled version of c1 [m2 s-2 C-1 ~> m2 s-2 degC-1]
  real :: c2s        ! Partly rescaled version of c2 [m2 s-2 C-2 ~> m2 s-2 degC-2]
  real :: c3s        ! Partly rescaled version of c3 [m2 s-2 C-3 ~> m2 s-2 degC-3]
  real :: c4s        ! Partly rescaled version of c4 [m2 s-2 S-1 ~> m2 s-2 PSU-1]
  real :: c5s        ! Partly rescaled version of c5 [m2 s-2 C-1 S-1 ~> m2 s-2 degC-1 PSU-1]
  logical :: do_massWeight ! Indicates whether to do mass weighting.
  logical :: top_massWeight ! Indicates whether to do mass weighting the sea surface
  logical :: massWeight_bug ! If true, use an incorrect expression to determine where to apply mass weighting
  real, parameter :: C1_3 = 1.0/3.0, C1_7 = 1.0/7.0    ! Rational constants [nondim]
  real, parameter :: C1_9 = 1.0/9.0, C1_90 = 1.0/90.0  ! Rational constants [nondim]
  integer :: i, j, m
  real, dimension(:,:), contiguous, pointer :: T ! Layer k of T_a [C ~> degC]
  real, dimension(:,:), contiguous, pointer :: S ! Layer k of S_a [S ~> PSU]
  real, dimension(:,:), contiguous, pointer :: dza ! Layer k of dza_a [L2 T-2 ~> m2 s-2]
  real, dimension(:,:), contiguous, pointer :: intp_dza ! Layer k of intp_dza_a [R L4 T-4 ~> Pa m2 s-2]
  real, dimension(:,:), contiguous, pointer :: intx_dza ! Layer k of intx_dza_a [L2 T-2 ~> m2 s-2]
  real, dimension(:,:), contiguous, pointer :: inty_dza ! Layer k of inty_dza_a [L2 T-2 ~> m2 s-2]
  real, dimension(:,:), contiguous, pointer :: bathyP ! bathyP_a viewed as an array [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: P_surf ! P_surf_a viewed as an array [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: p_t ! Pressure at the top of the layer [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: p_b ! Pressure at the top of the layer [R L2 T-2 ~> Pa]
  integer :: k   ! Layer index to calculate integrals for
  real, dimension(:,:,:), contiguous, pointer :: view3d ! A 3-d view of a container, used to point at its layer k

  kstart = bxH0%idxS(3) ; kend = bxH0%idxE(3)
  nullify(intp_dza, intx_dza, inty_dza, bathyP, P_surf)
  if (bathyP_a%associated()) call bathyP_a%view(bathyP)
  if (P_surf_a%associated()) call P_surf_a%view(P_surf)
  do k=kstart,kend
    call p_a%view(view3d)
    p_t(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    p_b(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k+1)
    call T_a%view(view3d) ; T(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    call S_a%view(view3d) ; S(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    call dza_a%view(view3d) ; dza(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    if (intp_dza_a%associated()) then
      call intp_dza_a%view(view3d) ; intp_dza(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif
    if (intx_dza_a%associated()) then
      call intx_dza_a%view(view3d) ; intx_dza(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif
    if (inty_dza_a%associated()) then
      call inty_dza_a%view(view3d) ; inty_dza(LBOUND(view3d,1):,LBOUND(view3d,2):) => view3d(:,:,k)
    endif



    al0_scale = SV_scale
    p0_scale = 1.0
    if (pres_scale /= 1.0) then
      p0_scale = 1.0 / pres_scale
    endif
    lam_scale = al0_scale * p0_scale

    a1s = a1 ; a2s = a2
    b1s = b1 ; b2s = b2 ; b3s = b3 ; b4s = b4 ; b5s = b5
    c1s = c1 ; c2s = c2 ; c3s = c3 ; c4s = c4 ; c5s = c5

    if (temp_scale /= 1.0) then
      a1s = a1s * temp_scale
      b1s = b1s * temp_scale    ; b2s = b2s * temp_scale**2
      b3s = b3s * temp_scale**3 ; b5s = b5s * temp_scale
      c1s = c1s * temp_scale    ; c2s = c2s * temp_scale**2
      c3s = c3s * temp_scale**3 ; c5s = c5s * temp_scale
    endif

    if (saln_scale /= 1.0) then
      a2s = a2s * saln_scale
      b4s = b4s * saln_scale ; b5s = b5s * saln_scale
      c4s = c4s * saln_scale ; c5s = c5s * saln_scale
    endif

    do_massWeight = BTEST(MassWghtInterp, 0)   ! True for odd values
    top_massWeight = BTEST(MassWghtInterp, 1)   ! True if the 2 bit is set
    massWeight_bug = BTEST(MassWghtInterp, 3)   ! True if the 8 bit is set

    !  alpha(j) = (lambda + al0*(pressure(j) + p0)) / (pressure(j) + p0)
    do concurrent (j=bxHdza%idxS(2):bxHdza%idxE(2), i=bxHdza%idxS(1):bxHdza%idxE(1)) &
        DO_LOCALITY(local(al0, p0, lambda, dp, p_ave, eps, eps2, alpha_anom, rem))
      al0_2d(i,j) = al0_scale * ( (a0 + a1s*T(i,j)) + a2s*S(i,j) )
      p0_2d(i,j) = p0_scale * ( (b0 + b4s*S(i,j)) + T(i,j) * (b1s + T(i,j)*((b2s + b3s*T(i,j))) + b5s*S(i,j)) )
      lambda_2d(i,j) = lam_scale * ( (c0 + c4s*S(i,j)) + T(i,j) * (c1s + T(i,j)*((c2s + c3s*T(i,j))) + c5s*S(i,j)) )

      al0 = al0_2d(i,j) ; p0 = p0_2d(i,j) ; lambda = lambda_2d(i,j)
      dp = p_b(i,j) - p_t(i,j)
      p_ave = 0.5*(p_t(i,j)+p_b(i,j))

      eps = 0.5 * dp / (p0 + p_ave) ; eps2 = eps*eps
      alpha_anom = al0 + lambda / (p0 + p_ave) - spv_ref
      rem = lambda * eps2 * (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2)))
      dza(i,j) = alpha_anom*dp + 2.0*eps*rem
      if (intp_dza_a%associated()) &
        intp_dza(i,j) = 0.5*alpha_anom*dp**2 - dp*(1.0-eps)*rem
    enddo

    if (intx_dza_a%associated()) then ; do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1)) &
        DO_LOCALITY(local(hWght, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L, wt_R, wtT_L, wtT_R, al0, p0)) &
        DO_LOCALITY(local(lambda, dp, p_ave, eps, eps2, intp, m))
      ! hWght is the distance measure by which the cell is violation of
      ! hydrostatic consistency. For large hWght we bias the interpolation of
      ! T & S along the top and bottom integrals, akin to thickness weighting.
      hWght = 0.0
      if (do_massWeight .and. massWeight_bug) then
        hWght = max(0., bathyP(i,j)-p_t(i+1,j), bathyP(i+1,j)-p_t(i,j))
      elseif (do_massWeight) then
        hWght = max(0., p_t(i+1,j)-bathyP(i,j), p_t(i,j)-bathyP(i+1,j))
      endif
      if (top_massWeight) &
        hWght = max(hWght, P_surf(i,j)-p_b(i+1,j), P_surf(i+1,j)-p_b(i,j))
      if (hWght > 0.) then
        hL = (p_b(i,j) - p_t(i,j)) + dP_neglect
        hR = (p_b(i+1,j) - p_t(i+1,j)) + dP_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom
      else
        hWt_LL = 1.0 ; hWt_LR = 0.0 ; hWt_RR = 1.0 ; hWt_RL = 0.0
      endif

      intp(1) = dza(i,j) ; intp(5) = dza(i+1,j)
      do m=2,4
        wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
        wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

        ! T, S and p are interpolated in the horizontal.  The p interpolation
        ! is linear, but for T and S it may be thickness weighted.
        al0 = (wtT_L*al0_2d(i,j)) + (wtT_R*al0_2d(i+1,j))
        p0 = (wtT_L*p0_2d(i,j)) + (wtT_R*p0_2d(i+1,j))
        lambda = (wtT_L*lambda_2d(i,j)) + (wtT_R*lambda_2d(i+1,j))

        dp = (wt_L*(p_b(i,j) - p_t(i,j))) + (wt_R*(p_b(i+1,j) - p_t(i+1,j)))
        p_ave = 0.5*((wt_L*(p_t(i,j)+p_b(i,j))) + (wt_R*(p_t(i+1,j)+p_b(i+1,j))))

        eps = 0.5 * dp / (p0 + p_ave) ; eps2 = eps*eps
        intp(m) = (al0 + lambda / (p0 + p_ave) - spv_ref)*dp + 2.0*eps* &
                 lambda * eps2 * (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2)))
      enddo
      ! Use Boole's rule to integrate the values.
      intx_dza(i,j) = C1_90*(7.0*(intp(1)+intp(5)) + 32.0*(intp(2)+intp(4)) + &
                             12.0*intp(3))
    enddo ; endif

    if (inty_dza_a%associated()) then ; do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1)) &
        DO_LOCALITY(local(hWght, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L, wt_R, wtT_L, wtT_R, al0, p0)) &
        DO_LOCALITY(local(lambda, dp, p_ave, eps, eps2, intp, m))
      ! hWght is the distance measure by which the cell is violation of
      ! hydrostatic consistency. For large hWght we bias the interpolation of
      ! T & S along the top and bottom integrals, akin to thickness weighting.
      hWght = 0.0
      if (do_massWeight .and. massWeight_bug) then
        hWght = max(0., bathyP(i,j)-p_t(i,j+1), bathyP(i,j+1)-p_t(i,j))
      elseif (do_massWeight) then
        hWght = max(0., p_t(i,j+1)-bathyP(i,j), p_t(i,j)-bathyP(i,j+1))
      endif
      if (top_massWeight) &
        hWght = max(hWght, P_surf(i,j)-p_b(i,j+1), P_surf(i,j+1)-p_b(i,j))
      if (hWght > 0.) then
        hL = (p_b(i,j) - p_t(i,j)) + dP_neglect
        hR = (p_b(i,j+1) - p_t(i,j+1)) + dP_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom
      else
        hWt_LL = 1.0 ; hWt_LR = 0.0 ; hWt_RR = 1.0 ; hWt_RL = 0.0
      endif

      intp(1) = dza(i,j) ; intp(5) = dza(i,j+1)
      do m=2,4
        wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
        wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

        ! T, S and p are interpolated in the horizontal.  The p interpolation
        ! is linear, but for T and S it may be thickness weighted.
        al0 = (wt_L*al0_2d(i,j)) + (wt_R*al0_2d(i,j+1))
        p0 = (wt_L*p0_2d(i,j)) + (wt_R*p0_2d(i,j+1))
        lambda = (wt_L*lambda_2d(i,j)) + (wt_R*lambda_2d(i,j+1))

        dp = (wt_L*(p_b(i,j) - p_t(i,j))) + (wt_R*(p_b(i,j+1) - p_t(i,j+1)))
        p_ave = 0.5*((wt_L*(p_t(i,j)+p_b(i,j))) + (wt_R*(p_t(i,j+1)+p_b(i,j+1))))

        eps = 0.5 * dp / (p0 + p_ave) ; eps2 = eps*eps
        intp(m) = (al0 + lambda / (p0 + p_ave) - spv_ref)*dp + 2.0*eps* &
                 lambda * eps2 * (C1_3 + eps2*(0.2 + eps2*(C1_7 + C1_9*eps2)))
      enddo
      ! Use Boole's rule to integrate the values.
      inty_dza(i,j) = C1_90*(7.0*(intp(1)+intp(5)) + 32.0*(intp(2)+intp(4)) + &
                             12.0*intp(3))
    enddo ; endif
  enddo
end subroutine int_spec_vol_dp_wright_fortran

!> Runs int_spec_vol_dp_wright_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the INT_SPEC_VOL_DP_WRIGHT_MODE environment variable.
subroutine int_spec_vol_dp_wright(bxH0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, spv_ref, dza_a, intp_dza_a, intx_dza_a, &
                                  inty_dza_a, bathyP_a, P_surf_a, dP_neglect, MassWghtInterp, SV_scale, pres_scale, &
                                  temp_scale, saln_scale)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0      !< The u-point box of the whole column,
                                                 !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0      !< The v-point box of the whole column,
                                                 !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHdza    !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                !! computed
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> PSU].
  type(RealArray_t),    intent(in)  :: p_a       !< Interface pressures [R L2 T-2 ~> Pa].
  real,                 intent(in)  :: spv_ref   !< A mean specific volume that is subtracted out
                            !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                            !! The calculation is mathematically identical with different values of
                            !! spv_ref, but this reduces the effects of roundoff.
  type(RealArray_t),    intent(inout) :: dza_a   !< The change in the geopotential anomaly across
                                                 !! the layer [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(inout) :: intp_dza_a !< The integral in pressure through the layer of
                                                 !! the geopotential anomaly relative to the anomaly
                                                 !! at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
  type(RealArray_t),    intent(inout) :: intx_dza_a !< The integral in x of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the x grid spacing
                                                 !! [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(inout) :: inty_dza_a !< The integral in y of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the y grid spacing
                                                 !! [L2 T-2 ~> m2 s-2].
  type(RealArray_t),    intent(in)  :: bathyP_a  !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: P_surf_a  !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
  real,                 intent(in)  :: dP_neglect !< A miniscule pressure change with
                                                 !! the same units as p_t [R L2 T-2 ~> Pa]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  real,                 intent(in)  :: SV_scale  !< A multiplicative factor by which to scale specific
                            !! volume from m3 kg-1 to the desired units [kg m-3 R-1 ~> 1]
  real,                 intent(in)  :: pres_scale !< A multiplicative factor to convert pressure
                            !! into Pa [Pa T2 R-1 L-2 ~> 1].
  real,                 intent(in)  :: temp_scale  !< A multiplicative factor by which to scale
                            !! temperature into degC [degC C-1 ~> 1]
  real,                 intent(in)  :: saln_scale !< A multiplicative factor to convert pressure
                            !! into PSU [PSU S-1 ~> 1].

  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxU0_c, bxV0_c, bxHdza_c
  type(RealArray_C)  :: T_c, S_c, p_c, dza_c, intp_dza_c, intx_dza_c, inty_dza_c, bathyP_c, P_surf_c
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "int_spec_vol_dp_wright"
  mode = getenv_mode("INT_SPEC_VOL_DP_WRIGHT_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxU0", bxU0)
        call rec%add("_bxV0", bxV0)
        call rec%add("_bxHdza", bxHdza)
        call rec%add("_T", T_a)
        call rec%add("_S", S_a)
        call rec%add("_p", p_a)
        call rec%add("_spv_ref", spv_ref)
        call rec%add("_dza_before", dza_a)
        call rec%add("_intp_dza_before", intp_dza_a)
        call rec%add("_intx_dza_before", intx_dza_a)
        call rec%add("_inty_dza_before", inty_dza_a)
        call rec%add("_bathyP", bathyP_a)
        call rec%add("_P_surf", P_surf_a)
        call rec%add("_dP_neglect", dP_neglect)
        call rec%add("_MassWghtInterp", MassWghtInterp)
        call rec%add("_SV_scale", SV_scale)
        call rec%add("_pres_scale", pres_scale)
        call rec%add("_temp_scale", temp_scale)
        call rec%add("_saln_scale", saln_scale)
      endif

      call int_spec_vol_dp_wright_fortran(bxH0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, spv_ref, dza_a, intp_dza_a, &
                                          intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_neglect, MassWghtInterp, &
                                          SV_scale, pres_scale, temp_scale, saln_scale)

      if (capture) then
        call rec%add("_dza_after", dza_a)
        call rec%add("_intp_dza_after", intp_dza_a)
        call rec%add("_intx_dza_after", intx_dza_a)
        call rec%add("_inty_dza_after", inty_dza_a)
        call rec%close()
        call mark_recorded(trim(kernel))
      endif

#ifdef _TIM
    case (TIMH_runAMREX)
      bxH0_c = bxH0%to_c()
      bxU0_c = bxU0%to_c()
      bxV0_c = bxV0%to_c()
      bxHdza_c = bxHdza%to_c()
      T_c = T_a%to_c()
      S_c = S_a%to_c()
      p_c = p_a%to_c()
      dza_c = dza_a%to_c()
      intp_dza_c = intp_dza_a%to_c()
      intx_dza_c = intx_dza_a%to_c()
      inty_dza_c = inty_dza_a%to_c()
      bathyP_c = bathyP_a%to_c()
      P_surf_c = P_surf_a%to_c()
      call turbotmp_int_spec_vol_dp_wright_bridge(bxH0_c, bxU0_c, bxV0_c, bxHdza_c, T_c, S_c, p_c, spv_ref, dza_c, &
                                                  intp_dza_c, intx_dza_c, inty_dza_c, bathyP_c, P_surf_c, dP_neglect, &
                                                  int(MassWghtInterp, c_int), SV_scale, pres_scale, temp_scale, &
                                                  saln_scale)
#endif

    case default
      call int_spec_vol_dp_wright_fortran(bxH0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, spv_ref, dza_a, intp_dza_a, &
                                          intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_neglect, MassWghtInterp, &
                                          SV_scale, pres_scale, temp_scale, saln_scale)

  end select

end subroutine int_spec_vol_dp_wright

!> Calculate the in-situ density for 1D arraya inputs and outputs.
subroutine calculate_density_array_buggy_Wright(this, T, S, pressure, rho, start, npts, rho_ref)
  class(buggy_Wright_EOS),  intent(in) :: this !< This EOS
  real, dimension(:), intent(in)  :: T         !< Potential temperature relative to the surface [degC]
  real, dimension(:), intent(in)  :: S         !< Salinity [PSU]
  real, dimension(:), intent(in)  :: pressure  !< Pressure [Pa]
  real, dimension(:), intent(out) :: rho       !< In situ density [kg m-3]
  integer,            intent(in)  :: start     !< The starting index for calculations
  integer,            intent(in)  :: npts      !< The number of values to calculate
  real,     optional, intent(in)  :: rho_ref   !< A reference density [kg m-3]

  ! Local variables
  integer :: j

  if (present(rho_ref)) then
    do j = start, start+npts-1
      rho(j) = density_anomaly_elem_buggy_Wright(this, T(j), S(j), pressure(j), rho_ref)
    enddo
  else
    do j = start, start+npts-1
      rho(j) = density_elem_buggy_Wright_loc(T(j), S(j), pressure(j))
    enddo
  endif
end subroutine calculate_density_array_buggy_Wright

!> Calculate the in-situ density for 2D arraya inputs and outputs.
subroutine calculate_density_array_2d_buggy_Wright(this, T, S, pressure, rho, &
    dom, rho_ref)
  class(buggy_Wright_EOS), intent(in) :: this
    !< This EOS
  real, intent(in) :: T(:,:)
    !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S(:,:)
    !< Salinity [PSU]
  real, intent(in) :: pressure(:,:)
    !< Pressure [Pa]
  real, intent(out) :: rho(:,:)
    !< In situ density [kg m-3]
  integer, intent(in) :: dom(2,2)
    !< Index bounds of domain.  First index is rank, second is bounds
  real, optional, intent(in) :: rho_ref
    !< A reference density [kg m-3]

  integer :: is, ie, js, je
  integer :: i, j

  is = dom(1,1) ; ie = dom(1,2)
  js = dom(2,1) ; je = dom(2,2)

  ! NOTE: There is an implicit copy of `this` which cannot yet be prevented.
  !   Possibly because Nvidia cannot associate `this` with `EOS%type`.

  if (present(rho_ref)) then
    do concurrent (j=js:je, i=is:ie)
      rho(i,j) = density_anomaly_elem_buggy_Wright(this, T(i,j), S(i,j), &
          pressure(i,j), rho_ref)
    enddo
  else
    do concurrent (j=js:je, i=is:ie)
      rho(i,j) = density_elem_buggy_Wright_loc( T(i,j), S(i,j), pressure(i,j))
    enddo
  endif
end subroutine calculate_density_array_2d_buggy_Wright

!> Calculate the in-situ density for 3D array inputs and outputs.
subroutine calculate_density_array_3d_buggy_Wright(this, T, S, pressure, rho, &
    dom, rho_ref)
  class(buggy_Wright_EOS), intent(in) :: this
    !< This EOS
  real, intent(in) :: T(:,:,:)
    !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S(:,:,:)
    !< Salinity [PSU]
  real, intent(in) :: pressure(:,:,:)
    !< Pressure [Pa]
  real, intent(out) :: rho(:,:,:)
    !< In situ density [kg m-3]
  integer, intent(in) :: dom(3,2)
    !< Index bounds of domain.  First index is rank, second is bounds
  real, optional, intent(in) :: rho_ref
    !< A reference density [kg m-3]

  integer :: is, ie, js, je, ks, ke
  integer :: i, j, k

  is = dom(1,1) ; ie = dom(1,2)
  js = dom(2,1) ; je = dom(2,2)
  ks = dom(3,1) ; ke = dom(3,2)

  ! NOTE: There is an implicit copy of `this` which cannot yet be prevented.
  !   Possibly because Nvidia cannot associate `this` with `EOS%type`.

  if (present(rho_ref)) then
    do concurrent (k=ks:ke, j=js:je, i=is:ie)
      rho(i,j,k) = density_anomaly_elem_buggy_Wright(this, T(i,j,k), S(i,j,k), &
          pressure(i,j,k), rho_ref)
    enddo
  else
    do concurrent (k=ks:ke, j=js:je, i=is:ie)
      rho(i,j,k) = density_elem_buggy_Wright_loc( T(i,j,k), S(i,j,k), pressure(i,j,k))
    enddo
  endif
end subroutine calculate_density_array_3d_buggy_Wright

!> Calculate the in-situ specific volume for 1D array inputs and outputs.
subroutine calculate_spec_vol_array_buggy_Wright(this, T, S, pressure, specvol, start, npts, spv_ref)
  class(buggy_Wright_EOS),  intent(in) :: this !< This EOS
  real, dimension(:), intent(in)  :: T         !< Potential temperature relative to the surface [degC]
  real, dimension(:), intent(in)  :: S         !< Salinity [PSU]
  real, dimension(:), intent(in)  :: pressure  !< Pressure [Pa]
  real, dimension(:), intent(out) :: specvol   !< In situ specific volume [m3 kg-1]
  integer,            intent(in)  :: start     !< The starting index for calculations
  integer,            intent(in)  :: npts      !< The number of values to calculate
  real,     optional, intent(in)  :: spv_ref   !< A reference specific volume [m3 kg-1]

  ! Local variables
  integer :: j

  if (present(spv_ref)) then
    do j = start, start+npts-1
      specvol(j) = spec_vol_anomaly_elem_buggy_Wright(this, T(j), S(j), pressure(j), spv_ref)
    enddo
  else
    do j = start, start+npts-1
      specvol(j) = spec_vol_elem_buggy_Wright(this, T(j), S(j), pressure(j) )
    enddo
  endif

end subroutine calculate_spec_vol_array_buggy_Wright


!> Calculate the in-situ density derivatives for 2D array inputs and outputs.
subroutine calculate_density_derivs_2d_buggy_Wright(this, T, S, pressure, &
    drho_dT, drho_dS, dom)
  class(buggy_Wright_EOS), intent(in) :: this
    !< This EOS
  real, intent(in) :: T(:,:)
    !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S(:,:)
    !< Salinity [PSU]
  real, intent(in) :: pressure(:,:)
    !< Pressure [Pa]
  real, intent(out) :: drho_dT(:,:)
    !< Partial derivative of density with potential temperature [kg m-3 degC-1]
  real, intent(out) :: drho_dS(:,:)
    !< Partial derivative of density with salinity [kg m-3 PSU-1]
  integer, intent(in) :: dom(2,2)
    !< Index bounds of domain.  First index is rank, second is bounds

  integer :: is, ie, js, je
  integer :: i, j

  is = dom(1,1) ; ie = dom(1,2)
  js = dom(2,1) ; je = dom(2,2)

  ! NOTE: There is an implicit copy of `this` which cannot yet be prevented.

  do concurrent (j=js:je, i=is:ie)
    call calculate_density_derivs_elem_buggy_Wright_loc( T(i,j), S(i,j), &
        pressure(i,j), drho_dT(i,j), drho_dS(i,j))
  enddo
end subroutine calculate_density_derivs_2d_buggy_Wright

!> Calculate the in-situ density derivatives for 3D array inputs and outputs.
subroutine calculate_density_derivs_3d_buggy_Wright(this, T, S, pressure, &
    drho_dT, drho_dS, dom)
  class(buggy_Wright_EOS), intent(in) :: this
    !< This EOS
  real, intent(in) :: T(:,:,:)
    !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S(:,:,:)
    !< Salinity [PSU]
  real, intent(in) :: pressure(:,:,:)
    !< Pressure [Pa]
  real, intent(out) :: drho_dT(:,:,:)
    !< Partial derivative of density with potential temperature [kg m-3 degC-1]
  real, intent(out) :: drho_dS(:,:,:)
    !< Partial derivative of density with salinity [kg m-3 PSU-1]
  integer, intent(in) :: dom(3,2)
    !< Index bounds of domain.  First index is rank, second is bounds

  integer :: is, ie, js, je, ks, ke
  integer :: i, j, k

  is = dom(1,1) ; ie = dom(1,2)
  js = dom(2,1) ; je = dom(2,2)
  ks = dom(3,1) ; ke = dom(3,2)

  ! NOTE: There is an implicit copy of `this` which cannot yet be prevented.

  do concurrent (k=ks:ke, j=js:je, i=is:ie)
    call calculate_density_derivs_elem_buggy_Wright_loc( T(i,j,k), S(i,j,k), &
        pressure(i,j,k), drho_dT(i,j,k), drho_dS(i,j,k))
  enddo
end subroutine calculate_density_derivs_3d_buggy_Wright

!> Set coefficients that can correct bugs un the buggy Wright equation of state.
subroutine set_params_buggy_Wright(this, use_Wright_2nd_deriv_bug)
  class(buggy_Wright_EOS), intent(inout) :: this !< This EOS
  logical, optional, intent(in)    :: use_Wright_2nd_deriv_bug !< If true, use a buggy
                           !! buggy version of the calculations of the second
                           !! derivative of density with temperature and with temperature and
                           !! pressure.  This bug is corrected in the default version.

  this%three = 3.0
  if (present(use_Wright_2nd_deriv_bug)) then
    if (use_Wright_2nd_deriv_bug) then ; this%three = 2.0
    else  ; this%three = 3.0 ; endif
  endif

end subroutine set_params_buggy_Wright


!> \namespace mom_eos_wright
!!
!! \section section_EOS_Wright Wright equation of state
!!
!! Wright, 1997, provide an approximation for the in situ density as a function of
!! potential temperature, salinity and pressure. The formula follow the Tumlirz
!! equation of state which are easier to evaluate and make efficient.
!!
!! Two ranges are provided by Wright: a "full" range and "reduced" range. The version in this
!! module uses the reduced range.
!!
!! Originally coded in 2000 by R. Hallberg.
!! Anomaly form coded in 3/18.
!!
!! \subsection section_EOS_Wright_references References
!!
!! Wright, D., 1997: An Equation of State for Use in Ocean Models: Eckart's Formula Revisited.
!! J. Ocean. Atmosph. Tech., 14 (3), 735-740.
!! https://journals.ametsoc.org/doi/abs/10.1175/1520-0426%281997%29014%3C0735%3AAEOSFU%3E2.0.CO%3B2

end module MOM_EOS_Wright
