! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

#include <do_concurrent_compat.h>

!> A simple linear equation of state for sea water with constant coefficients
module MOM_EOS_linear

use MOM_EOS_base_type, only : EOS_base
use MOM_error_handler, only : is_root_pe
use array_mod, only : RealArray_t, RealArray_C
use box_mod, only : Box_t, Box_C
use iso_c_binding, only : c_int, c_null_char
use posix, only : mkdir_posix
use turbotmp_helperF, only : getenv_mode, io_recorder, already_recorded, mark_recorded
use turbotmp_helperF, only : TIMH_runAMREX, TIMH_capture, TIMH_runFORTRAN

implicit none ; private

public linear_EOS
public int_density_dz_linear
public int_spec_vol_dp_linear
public avg_spec_vol_linear

!> The EOS_base implementation of a linear equation of state
type, extends (EOS_base) :: linear_EOS

  real :: Rho_T0_S0 !< The density at T=0, S=0 and p=0 [kg m-3].
  real :: dRho_dT   !< The derivative of density with temperature [kg m-3 degC-1].
  real :: dRho_dS   !< The derivative of density with salinity [kg m-3 ppt-1].
  real :: dRho_dp   !< The derivative of density with pressure [s2 m-2].

contains
  !> Implementation of the in-situ density as an elemental function [kg m-3]
  procedure :: density_elem => density_elem_linear
  !> Implementation of the in-situ density anomaly as an elemental function [kg m-3]
  procedure :: density_anomaly_elem => density_anomaly_elem_linear
  !> Implementation of the in-situ specific volume as an elemental function [m3 kg-1]
  procedure :: spec_vol_elem => spec_vol_elem_linear
  !> Implementation of the in-situ specific volume anomaly as an elemental function [m3 kg-1]
  procedure :: spec_vol_anomaly_elem => spec_vol_anomaly_elem_linear
  !> Implementation of the calculation of derivatives of density
  procedure :: calculate_density_derivs_elem => calculate_density_derivs_elem_linear
  !> Implementation of the calculation of second derivatives of density
  procedure :: calculate_density_second_derivs_elem => calculate_density_second_derivs_elem_linear
  !> Implementation of the calculation of derivatives of specific volume
  procedure :: calculate_specvol_derivs_elem => calculate_specvol_derivs_elem_linear
  !> Implementation of the calculation of compressibility
  procedure :: calculate_compress_elem => calculate_compress_elem_linear
  !> Implementation of the range query function
  procedure :: EOS_fit_range => EOS_fit_range_linear

  !> Instance specific function to set internal parameters
  procedure :: set_params_linear => set_params_linear

  !> Local implementation of generic calculate_density_array for efficiency
  procedure :: calculate_density_array => calculate_density_array_linear
  !> Local implementation of generic calculate_spec_vol_array for efficiency
  procedure :: calculate_spec_vol_array => calculate_spec_vol_array_linear

end type linear_EOS

  !----------------------------------------
  ! C interface (bridge to C++)
  !----------------------------------------
  interface
    !> Bridge for the int_density_dz_linear subroutine
    subroutine turbotmp_int_density_dz_linear_bridge(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, &
                                                     Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dpa, intz_dpa, intx_dpa, &
                                                     inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, Z_0p) bind(C)
      use iso_c_binding, only : c_int, c_double
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      implicit none
      type(Box_C),       intent(in)    :: bxH0      !< The h-point box of the whole column,
                                                    !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C),       intent(in)    :: bxU0      !< The u-point box of the whole column,
                                                    !! [IscB:IecB, jsc:jec, 1:nz]
      type(Box_C),       intent(in)    :: bxV0      !< The v-point box of the whole column,
                                                    !! [isc:iec, JscB:JecB, 1:nz]
      type(Box_C),       intent(in)    :: bxHface   !< h-points on both sides of the u and v faces,
                                                    !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
      type(RealArray_C), intent(in)    :: T         !< Potential temperature relative to the surface
                                                    !! [C ~> degC].
      type(RealArray_C), intent(in)    :: S         !< Salinity [S ~> ppt].
      type(RealArray_C), intent(in)    :: e         !< Height of interfaces [Z ~> m]
      real(c_double), intent(in), value :: rho_ref  !< A mean density [R ~> kg m-3], that
                                                    !! is subtracted out to reduce the magnitude of
                                                    !! each of the integrals.
      real(c_double), intent(in), value :: rho_0    !< A density [R ~> kg m-3], used to calculate
                                                    !! the pressure (as p~=-z*rho_0*G_e) used in
                                                    !! the equation of state.
      real(c_double), intent(in), value :: G_e      !< The Earth's gravitational acceleration
                                                    !! [L2 Z-1 T-2 ~> m s-2]
      real(c_double), intent(in), value :: Rho_T0_S0 !< The density at T=0, S=0 [R ~> kg m-3]
      real(c_double), intent(in), value :: dRho_dT  !< The derivative of density with temperature,
                                                    !! [R C-1 ~> kg m-3 degC-1]
      real(c_double), intent(in), value :: dRho_dS  !< The derivative of density with salinity,
                                                    !! in [R S-1 ~> kg m-3 ppt-1]
      real(c_double), intent(in), value :: dRho_dp  !< The derivative of density with pressure,
                                                    !! in [L-2 T2 ~> m-2 s2]
      type(RealArray_C), intent(inout) :: dpa       !< The change in the pressure anomaly across the
                                                    !! layer [R L2 T-2 ~> Pa]
      type(RealArray_C), intent(inout) :: intz_dpa  !< The integral through the thickness of the layer
                                                    !! of the pressure anomaly relative to the anomaly
                                                    !! at the top of the layer [R L2 Z T-2 ~> Pa m]
      type(RealArray_C), intent(inout) :: intx_dpa  !< The integral in x of the difference between the
                                                    !! pressure anomaly at the top and bottom of the
                                                    !! layer divided by the x grid spacing [R L2 T-2 ~> Pa]
      type(RealArray_C), intent(inout) :: inty_dpa  !< The integral in y of the difference between the
                                                    !! pressure anomaly at the top and bottom of the
                                                    !! layer divided by the y grid spacing [R L2 T-2 ~> Pa]
      type(RealArray_C), intent(in)    :: bathyT    !< The depth of the bathymetry [Z ~> m].
      type(RealArray_C), intent(in)    :: SSH       !< The sea surface height [Z ~> m]
      real(c_double), intent(in), value :: dz_neglect !< A miniscule thickness change [Z ~> m].
      integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                    !! mass weighting to interpolate T/S in integrals
      type(RealArray_C), intent(in)    :: Z_0p      !< The height at which the pressure is 0 [Z ~> m]
    end subroutine turbotmp_int_density_dz_linear_bridge

    !> Bridge for the int_spec_vol_dp_linear subroutine
    subroutine turbotmp_int_spec_vol_dp_linear_bridge(bxH0, bxQ0, bxHdza, T, S, p, alpha_ref, Rho_T0_S0, dRho_dT, &
                                                      dRho_dS, dRho_dp, dza, intp_dza, intx_dza, inty_dza, bathyP, &
                                                      P_surf, dP_neglect, MassWghtInterp) bind(C)
      use iso_c_binding, only : c_double, c_int
      use array_mod, only : RealArray_C
      use box_mod, only : Box_C
      implicit none
      type(Box_C), intent(in)           :: bxH0           !< The h-point box of the whole column,
                                                          !! [isc:iec, jsc:jec, 1:nz]
      type(Box_C), intent(in)           :: bxQ0           !< The B-grid-index box of the whole column,
                                                          !! [IscB:IecB, JscB:JecB, 1:nz]
      type(Box_C), intent(in)           :: bxHdza         !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                     !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                          !! computed
      type(RealArray_C), intent(in)     :: T              !< Potential temperature relative to the surface
                                                          !! [C ~> degC].
      type(RealArray_C), intent(in)     :: S              !< Salinity [S ~> ppt].
      type(RealArray_C), intent(in)     :: p              !< Interface pressures [R L2 T-2 ~> Pa].
      real(c_double), intent(in), value :: alpha_ref      !< A mean specific volume that is subtracted out
                                                   !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                                                 !! The calculation is mathematically identical with different values of
                                                          !! alpha_ref, but this reduces the effects of roundoff.
      real(c_double), intent(in), value :: Rho_T0_S0      !< The density at T=0, S=0 [R ~> kg m-3]
      real(c_double), intent(in), value :: dRho_dT        !< The derivative of density with temperature
                                                          !! [R C-1 ~> kg m-3 degC-1]
      real(c_double), intent(in), value :: dRho_dS        !< The derivative of density with salinity,
                                                          !! in [R S-1 ~> kg m-3 ppt-1]
      real(c_double), intent(in), value :: dRho_dp        !< The derivative of density with pressure,
                                                          !! in [L-2 T2 ~> m-2 s2]
      type(RealArray_C), intent(inout)  :: dza            !< The change in the geopotential anomaly across
                                                          !! the layer [L2 T-2 ~> m2 s-2]
      type(RealArray_C), intent(inout)  :: intp_dza       !< The integral in pressure through the layer of the
                                                          !! geopotential anomaly relative to the anomaly at the
                                                          !! bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
      type(RealArray_C), intent(inout)  :: intx_dza       !< The integral in x of the difference between the
                                                          !! geopotential anomaly at the top and bottom of
                                                          !! the layer divided by the x grid spacing
                                                          !! [L2 T-2 ~> m2 s-2]
      type(RealArray_C), intent(inout)  :: inty_dza       !< The integral in y of the difference between the
                                                          !! geopotential anomaly at the top and bottom of
                                                          !! the layer divided by the y grid spacing
                                                          !! [L2 T-2 ~> m2 s-2]
      type(RealArray_C), intent(in)     :: bathyP         !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
      type(RealArray_C), intent(in)     :: P_surf         !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
      real(c_double), intent(in), value :: dP_neglect     !< A miniscule pressure change with
                                                          !! the same units as p_t [R L2 T-2 ~> Pa]
      integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                          !! mass weighting to interpolate T/S in integrals
    end subroutine turbotmp_int_spec_vol_dp_linear_bridge
  end interface

contains

!> Density computed as a linear function of T and S [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of
!! scalar and array inputs.
real elemental function density_elem_linear(this, T, S, pressure)
  class(linear_EOS), intent(in) :: this     !< This EOS
  real, intent(in) :: T        !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S        !< Salinity [ppt]
  real, intent(in) :: pressure !< Pressure [Pa]

  density_elem_linear = this%Rho_T0_S0 + this%dRho_dT*T + this%dRho_dS*S + this%dRho_dp*pressure

end function density_elem_linear

!> Density anomaly computed as a linear function of T and S [kg m-3]
!!
!! This is an elemental function that can be applied to any combination of
!! scalar and array inputs.
real elemental function density_anomaly_elem_linear(this, T, S, pressure, rho_ref)
  class(linear_EOS), intent(in) :: this     !< This EOS
  real, intent(in) :: T        !< Potential temperature relative to the surface [degC]
  real, intent(in) :: S        !< Salinity [ppt]
  real, intent(in) :: pressure !< Pressure [Pa]
  real, intent(in) :: rho_ref  !< A reference density [kg m-3]

  density_anomaly_elem_linear = &
      (this%Rho_T0_S0 - rho_ref) + ((this%dRho_dT*T + this%dRho_dS*S) + this%dRho_dp*pressure)

end function density_anomaly_elem_linear

!> Specific volume using a linear equation of state for density [m3 kg-1]
!!
!! This is an elemental function that can be applied to any combination of
!! scalar and array inputs.
real elemental function spec_vol_elem_linear(this, T, S, pressure)
  class(linear_EOS), intent(in) :: this     !< This EOS
  real,              intent(in) :: T        !< Potential temperature relative to the surface [degC].
  real,              intent(in) :: S        !< Salinity [ppt].
  real,              intent(in) :: pressure !< Pressure [Pa].

  spec_vol_elem_linear = &
      1.0 / ( this%Rho_T0_S0 + ((this%dRho_dT*T + this%dRho_dS*S) + this%dRho_dp*pressure) )

end function spec_vol_elem_linear

!> Specific volume anomaly using a linear equation of state for density [m3 kg-1]
!!
!! This is an elemental function that can be applied to any combination of
!! scalar and array inputs.
real elemental function spec_vol_anomaly_elem_linear(this, T, S, pressure, spv_ref)
  class(linear_EOS), intent(in) :: this     !< This EOS
  real,              intent(in) :: T        !< Potential temperature relative to the surface [degC].
  real,              intent(in) :: S        !< Salinity [ppt].
  real,              intent(in) :: pressure !< Pressure [Pa].
  real,              intent(in) :: spv_ref  !< A reference specific volume [m3 kg-1].

  spec_vol_anomaly_elem_linear = &
      ((1.0 - this%Rho_T0_S0*spv_ref) - &
        spv_ref*((this%dRho_dT*T + this%dRho_dS*S) + this%dRho_dp*pressure)) / &
      ( this%Rho_T0_S0 + ((this%dRho_dT*T + this%dRho_dS*S) + this%dRho_dp*pressure) )

end function spec_vol_anomaly_elem_linear

!> This subroutine calculates the partial derivatives of density
!! with potential temperature and salinity.
elemental subroutine calculate_density_derivs_elem_linear(this, T, S, pressure, dRho_dT, dRho_dS)
  class(linear_EOS),    intent(in)   :: this     !< This EOS
  real,    intent(in)  :: T        !< Potential temperature relative to the surface [degC].
  real,    intent(in)  :: S        !< Salinity [ppt].
  real,    intent(in)  :: pressure !< Pressure [Pa].
  real,    intent(out) :: drho_dT  !< The partial derivative of density with
                                   !! potential temperature [kg m-3 degC-1].
  real,    intent(out) :: drho_dS  !< The partial derivative of density with
                                   !! salinity [kg m-3 ppt-1].

  drho_dT = this%dRho_dT
  drho_dS = this%dRho_dS

end subroutine calculate_density_derivs_elem_linear

!> This subroutine calculates the five, partial second derivatives of density w.r.t.
!! potential temperature and salinity and pressure which for a linear equation of state should all be 0.
elemental subroutine calculate_density_second_derivs_elem_linear(this, T, S, pressure, &
                                  drho_dS_dS, drho_dS_dT, drho_dT_dT, drho_dS_dP, drho_dT_dP)
  class(linear_EOS), intent(in) :: this !< This EOS
  real, intent(in)    :: T           !< Potential temperature relative to the surface [degC].
  real, intent(in)    :: S           !< Salinity [ppt].
  real, intent(in)    :: pressure    !< pressure [Pa].
  real, intent(inout) :: drho_dS_dS  !< The second derivative of density with
                                     !! salinity [kg m-3 ppt-2].
  real, intent(inout) :: drho_dS_dT  !< The second derivative of density with
                                     !! temperature and salinity [kg m-3 ppt-1 degC-1].
  real, intent(inout) :: drho_dT_dT  !< The second derivative of density with
                                     !! temperature [kg m-3 degC-2].
  real, intent(inout) :: drho_dS_dP  !< The second derivative of density with
                                     !! salinity and pressure [kg m-3 ppt-1 Pa-1].
  real, intent(inout) :: drho_dT_dP  !< The second derivative of density with
                                     !! temperature and pressure [kg m-3 degC-1 Pa-1].

  drho_dS_dS = 0.
  drho_dS_dT = 0.
  drho_dT_dT = 0.
  drho_dS_dP = 0.
  drho_dT_dP = 0.

end subroutine calculate_density_second_derivs_elem_linear

!> Calculate the derivatives of specific volume with temperature and salinity
elemental subroutine calculate_specvol_derivs_elem_linear(this, T, S, pressure, dSV_dT, dSV_dS)
  class(linear_EOS),  intent(in)    :: this     !< This EOS
  real,               intent(in)    :: T        !< Potential temperature [degC]
  real,               intent(in)    :: S        !< Salinity [ppt]
  real,               intent(in)    :: pressure !< pressure [Pa]
  real,               intent(inout) :: dSV_dS   !< The partial derivative of specific volume with
                                                !! salinity [m3 kg-1 ppt-1]
  real,               intent(inout) :: dSV_dT   !< The partial derivative of specific volume with
                                                !! potential temperature [m3 kg-1 degC-1]
  ! Local variables
  real :: I_rho2  ! The inverse of density squared [m6 kg-2]

  ! Sv = 1.0 / (Rho_T0_S0 + dRho_dT*T + dRho_dS*S)
  I_rho2 = 1.0 / (this%Rho_T0_S0 + ((this%dRho_dT*T + this%dRho_dS*S) + this%dRho_dp*pressure))**2
  dSV_dT = -this%dRho_dT * I_rho2
  dSV_dS = -this%dRho_dS * I_rho2

end subroutine calculate_specvol_derivs_elem_linear

!> This subroutine computes the in situ density of sea water (rho)
!! and the compressibility (drho/dp == C_sound^-2) at the given
!! salinity, potential temperature, and pressure.
elemental subroutine calculate_compress_elem_linear(this, T, S, pressure, rho, drho_dp)
  class(linear_EOS), intent(in)  :: this      !< This EOS
  real,              intent(in)  :: T         !< Potential temperature relative to the surface [degC].
  real,              intent(in)  :: S         !< Salinity [ppt].
  real,              intent(in)  :: pressure  !< pressure [Pa].
  real,              intent(out) :: rho       !< In situ density [kg m-3].
  real,              intent(out) :: drho_dp   !< The partial derivative of density with pressure
                                              !! (also the inverse of the square of sound speed)
                                              !! [s2 m-2].

  rho = this%Rho_T0_S0 + this%dRho_dT*T + this%dRho_dS*S + this%dRho_dp*pressure
  drho_dp = this%dRho_dp

end subroutine calculate_compress_elem_linear

!> Calculates the layer average specific volumes. The analytical solution is
!! SpV_avg = 1 / (drho_dp*dp) * ln[(1+eps)/(1-eps)] and the expression here is the first five terms of its
!! Taylor series with a trunction error of O(eps**10). |eps|<0.02 for real ocean parameters.
subroutine avg_spec_vol_linear(T, S, p_t, dp, SpV_avg, start, npts, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp)
  real, dimension(:), intent(in)    :: T         !< Potential temperature [degC]
  real, dimension(:), intent(in)    :: S         !< Salinity [ppt]
  real, dimension(:), intent(in)    :: p_t       !< Pressure at the top of the layer [Pa]
  real, dimension(:), intent(in)    :: dp        !< Pressure change in the layer [Pa]
  real, dimension(:), intent(inout) :: SpV_avg   !< The vertical average specific volume
                                                 !! in the layer [m3 kg-1]
  integer,            intent(in)    :: start     !< the starting point in the arrays.
  integer,            intent(in)    :: npts      !< the number of values to calculate.
  real,               intent(in)    :: Rho_T0_S0 !< The density at T=0, S=0 [kg m-3]
  real,               intent(in)    :: dRho_dT   !< The derivative of density with temperature
                                                 !! [kg m-3 degC-1]
  real,               intent(in)    :: dRho_dS   !< The derivative of density with salinity
                                                 !! [kg m-3 ppt-1]
  real,               intent(in)    :: dRho_dp   !< The derivative of density with pressure
                                                 !! [s2 m-2]
  ! Local variables
  real :: eps2        ! The square of a nondimensional ratio [nondim]
  real :: alpha_p_ave ! The specific volume at pressure mid-point [R-1 ~> m3 kg-1]
  real, parameter :: C1_3 = 1.0/3.0, C1_7 = 1.0/7.0, C1_9 = 1.0/9.0 ! Rational constants [nondim]
  integer :: j

  do j=start,start+npts-1
    alpha_p_ave = &
      1.0 / (Rho_T0_S0 + ((dRho_dT*T(j) + dRho_dS*S(j)) + dRho_dp*(p_t(j) + 0.5 * dp(j))))
    eps2 = (0.5 * (dRho_dp * dp(j)) * alpha_p_ave)**2
    SpV_avg(j) = alpha_p_ave * (1.0 + eps2 * (C1_3 + eps2 * (0.2 + eps2 * (C1_7 + C1_9 * eps2))))
  enddo
end subroutine avg_spec_vol_linear

!> Return the range of temperatures, salinities and pressures permitted for linear equation of state.
!! Care should be taken when applying this equation of state outside of its fit range.
subroutine EoS_fit_range_linear(this, T_min, T_max, S_min, S_max, p_min, p_max)
  class(linear_EOS), intent(in) :: this !< This EOS
  real, optional, intent(out) :: T_min !< The minimum potential temperature over which this EoS is fitted [degC]
  real, optional, intent(out) :: T_max !< The maximum potential temperature over which this EoS is fitted [degC]
  real, optional, intent(out) :: S_min !< The minimum salinity over which this EoS is fitted [ppt]
  real, optional, intent(out) :: S_max !< The maximum salinity over which this EoS is fitted [ppt]
  real, optional, intent(out) :: p_min !< The minimum pressure over which this EoS is fitted [Pa]
  real, optional, intent(out) :: p_max !< The maximum pressure over which this EoS is fitted [Pa]

  if (present(T_min)) T_min = -273.0
  if (present(T_max)) T_max = 100.0
  if (present(S_min)) S_min = 0.0
  if (present(S_max)) S_max = 1000.0
  if (present(p_min)) p_min = 0.0
  if (present(p_max)) p_max = 1.0e9

end subroutine EoS_fit_range_linear

!> Set coefficients for the linear equation of state
subroutine set_params_linear(this, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp)
  class(linear_EOS), intent(inout) :: this !< This EOS
  real, optional,    intent(in)    :: Rho_T0_S0 !< The density at T=0, S=0 [kg m-3]
  real, optional,    intent(in)    :: dRho_dT   !< The derivative of density with temperature,
                                                !! [kg m-3 degC-1]
  real, optional,    intent(in)    :: dRho_dS   !< The derivative of density with salinity,
                                                !! in [kg m-3 ppt-1]
  real, optional,    intent(in)    :: dRho_dp   !< The derivative of density with pressure,
                                                !! in [s2 m-2]

  if (present(Rho_T0_S0)) this%Rho_T0_S0 = Rho_T0_S0
  if (present(dRho_dT)) this%dRho_dT = dRho_dT
  if (present(dRho_dS)) this%dRho_dS = dRho_dS
  if (present(dRho_dp)) this%dRho_dp = dRho_dp

end subroutine set_params_linear

!>   This subroutine calculates analytical and nearly-analytical integrals of
!! pressure anomalies across layers, which are required for calculating the
!! finite-volume form pressure accelerations in a Boussinesq model.
subroutine int_density_dz_linear_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, Rho_T0_S0, &
                                 dRho_dT, dRho_dS, dRho_dp, dpa_a, intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, &
                                 SSH_a, dz_neglect, MassWghtInterp, Z_0p_a)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0      !< The u-point box of the whole column,
                                                 !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0      !< The v-point box of the whole column,
                                                 !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHface   !< h-points on both sides of the u and v faces,
                                                !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> ppt].
  type(RealArray_t),    intent(in)  :: e_a       !< Height of interfaces [Z ~> m]
  real,                 intent(in)  :: rho_ref   !< A mean density [R ~> kg m-3], that
                                                 !! is subtracted out to reduce the magnitude of
                                                 !! each of the integrals.
  real,                 intent(in)  :: rho_0     !< A density [R ~> kg m-3], used to calculate
                                                 !! the pressure (as p~=-z*rho_0*G_e) used in
                                                 !! the equation of state.
  real,                 intent(in)  :: G_e       !< The Earth's gravitational acceleration
                                                 !! [L2 Z-1 T-2 ~> m s-2]
  real,                 intent(in)  :: Rho_T0_S0 !< The density at T=0, S=0 [R ~> kg m-3]
  real,                 intent(in)  :: dRho_dT   !< The derivative of density with temperature,
                                                 !! [R C-1 ~> kg m-3 degC-1]
  real,                 intent(in)  :: dRho_dS   !< The derivative of density with salinity,
                                                 !! in [R S-1 ~> kg m-3 ppt-1]
  real,                 intent(in)  :: dRho_dp   !< The derivative of density with pressure,
                                                 !! in [L-2 T2 ~> m-2 s2]
  type(RealArray_t),  intent(inout) :: dpa_a     !< The change in the pressure anomaly across the
                                                 !! layer [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: intz_dpa_a  !< The integral through the thickness of the layer
                                                 !! of the pressure anomaly relative to the anomaly
                                                 !! at the top of the layer [R L2 Z T-2 ~> Pa m]
  type(RealArray_t),  intent(inout) :: intx_dpa_a  !< The integral in x of the difference between the
                                                 !! pressure anomaly at the top and bottom of the
                                                 !! layer divided by the x grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: inty_dpa_a  !< The integral in y of the difference between the
                                                 !! pressure anomaly at the top and bottom of the
                                                 !! layer divided by the y grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: bathyT_a  !< The depth of the bathymetry [Z ~> m].
  type(RealArray_t),    intent(in)  :: SSH_a     !< The sea surface height [Z ~> m]
  real,                 intent(in)  :: dz_neglect !< A miniscule thickness change [Z ~> m].
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  type(RealArray_t),    intent(in)  :: Z_0p_a    !< The height at which the pressure is 0 [Z ~> m]

  ! Local variables
  integer :: kstart, kend ! The first and last layers to work on, the k-range of bxH0
  real, dimension(e_a%lb(1):e_a%ub(1),e_a%lb(2):e_a%ub(2)) :: z0pres ! The height at which the pressure is zero [Z ~> m]
  real :: rho_anom      ! The density anomaly from rho_ref [R ~> kg m-3].
  real :: raL, raR      ! rho_anom to the left and right [R ~> kg m-3].
  real :: dz, dzL, dzR  ! Layer thicknesses [Z ~> m].
  real :: GxRho      ! The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
  real :: p_ave      ! The layer averaged pressure [R L2 T-2 ~> Pa]
  real :: hWght      ! A pressure-thickness below topography [Z ~> m].
  real :: hL, hR     ! Pressure-thicknesses of the columns to the left and right [Z ~> m].
  real :: iDenom     ! The inverse of the denominator in the weights [Z-2 ~> m-2].
  real :: hWt_LL, hWt_LR ! hWt_LA is the weighted influence of A on the left column [nondim].
  real :: hWt_RL, hWt_RR ! hWt_RA is the weighted influence of A on the right column [nondim].
  real :: wt_L, wt_R ! The linear weights of the left and right columns [nondim].
  real :: wtT_L, wtT_R ! The weights for tracers from the left and right columns [nondim].
  real :: intz(5)    ! The integrals of density with height at the
                     ! 5 sub-column locations [R L2 T-2 ~> Pa]
  logical :: do_massWeight ! Indicates whether to do mass weighting.
  logical :: top_massWeight ! Indicates whether to do mass weighting the sea surface
  real, parameter :: C1_6 = 1.0/6.0, C1_90 = 1.0/90.0  ! Rational constants [nondim].
  integer :: i, j, m
  real, dimension(:,:), contiguous, pointer :: T ! Layer k of T_a [C ~> degC]
  real, dimension(:,:), contiguous, pointer :: S ! Layer k of S_a [S ~> ppt]
  real, dimension(:,:), contiguous, pointer :: dpa ! Layer k of dpa_a [R L2 T-2 ~> Pa]
  real, dimension(:,:), contiguous, pointer :: intz_dpa ! Layer k of intz_dpa_a [R L2 Z T-2 ~> Pa m]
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

    GxRho = G_e * rho_0

    if (Z_0p_a%associated()) then
      do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1))
        z0pres(i,j) = Z_0p(i,j)
      enddo
    else
      z0pres(:,:) = 0.0
    endif

    do_massWeight = BTEST(MassWghtInterp, 0)   ! True for odd values
    top_massWeight = BTEST(MassWghtInterp, 1)   ! True if the 2 bit is set

    do concurrent (j=bxHface%idxS(2):bxHface%idxE(2), i=bxHface%idxS(1):bxHface%idxE(1)) &
        DO_LOCALITY(local(dz, p_ave, rho_anom))
      dz = z_t(i,j) - z_b(i,j)
      p_ave = -GxRho * (0.5 * (z_t(i,j) + z_b(i,j)) - z0pres(i,j))
      rho_anom = (Rho_T0_S0 - rho_ref) + dRho_dT * T(i,j) + dRho_dS * S(i,j) + dRho_dp * p_ave
      dpa(i,j) = G_e * rho_anom * dz
      if (intz_dpa_a%associated()) &
        intz_dpa(i,j) = 0.5 * G_e * (rho_anom - C1_6 * dRho_dp * (GxRho * dz)) * dz**2
    enddo

    if (intx_dpa_a%associated()) then ; do concurrent (j=bxU0%idxS(2):bxU0%idxE(2), I=bxU0%idxS(1):bxU0%idxE(1)) &
        DO_LOCALITY(local(hWght, dzL, dzR, p_ave, raL, raR, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L)) &
        DO_LOCALITY(local(wt_R, wtT_L, wtT_R, dz, rho_anom, intz, m))
      ! hWght is the distance measure by which the cell is violation of
      ! hydrostatic consistency. For large hWght we bias the interpolation of
      ! T & S along the top and bottom integrals, akin to thickness weighting.
      hWght = 0.0
      if (do_massWeight) &
        hWght = max(0., -bathyT(i,j)-z_t(i+1,j), -bathyT(i+1,j)-z_t(i,j))
      if (top_massWeight) &
        hWght = max(hWght, z_b(i+1,j)-SSH(i,j), z_b(i,j)-SSH(i+1,j))

      if (hWght <= 0.0) then
        dzL = z_t(i,j) - z_b(i,j) ; dzR = z_t(i+1,j) - z_b(i+1,j)

        p_ave = -GxRho * (0.5 * (z_t(i,j) + z_b(i,j)) - z0pres(i,j))
        raL = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j) + dRho_dS*S(i,j)) + dRho_dp*p_ave)

        p_ave = -GxRho * (0.5 * (z_t(i+1,j) + z_b(i+1,j)) - z0pres(i+1,j))
        raR = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i+1,j) + dRho_dS*S(i+1,j)) + dRho_dp*p_ave)

        intx_dpa(i,j) = G_e*C1_6 * ((dzL*(2.0*raL + raR)) + (dzR*(2.0*raR + raL)))
      else
        hL = (z_t(i,j) - z_b(i,j)) + dz_neglect
        hR = (z_t(i+1,j) - z_b(i+1,j)) + dz_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom

        intz(1) = dpa(i,j) ; intz(5) = dpa(i+1,j)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          dz = (wt_L*(z_t(i,j) - z_b(i,j))) + (wt_R*(z_t(i+1,j) - z_b(i+1,j)))
          p_ave = -GxRho * ((wt_L * (0.5 * (z_t(i,j) + z_b(i,j)) - z0pres(i,j))) + &
                            (wt_R * (0.5 * (z_t(i+1,j) + z_b(i+1,j)) - z0pres(i+1,j))))
          rho_anom = (Rho_T0_S0 - rho_ref) + &
                     ((dRho_dT * ((wtT_L*T(i,j)) + (wtT_R*T(i+1,j))) + &
                       dRho_dS * ((wtT_L*S(i,j)) + (wtT_R*S(i+1,j)))) + dRho_dp * p_ave)
          intz(m) = G_e*rho_anom*dz
        enddo
        ! Use Boole's rule to integrate the values.
        intx_dpa(i,j) = C1_90*(7.0*(intz(1)+intz(5)) + 32.0*(intz(2)+intz(4)) + &
                               12.0*intz(3))
      endif
    enddo ; endif

    if (inty_dpa_a%associated()) then ; do concurrent (J=bxV0%idxS(2):bxV0%idxE(2), i=bxV0%idxS(1):bxV0%idxE(1)) &
        DO_LOCALITY(local(hWght, dzL, dzR, p_ave, raL, raR, hL, hR, iDenom, hWt_LL, hWt_LR, hWt_RR, hWt_RL, wt_L)) &
        DO_LOCALITY(local(wt_R, wtT_L, wtT_R, dz, rho_anom, intz, m))
      ! hWght is the distance measure by which the cell is violation of
      ! hydrostatic consistency. For large hWght we bias the interpolation of
      ! T & S along the top and bottom integrals, akin to thickness weighting.
      hWght = 0.0
      if (do_massWeight) &
        hWght = max(0., -bathyT(i,j)-z_t(i,j+1), -bathyT(i,j+1)-z_t(i,j))
      if (top_massWeight) &
        hWght = max(hWght, z_b(i,j+1)-SSH(i,j), z_b(i,j)-SSH(i,j+1))

      if (hWght <= 0.0) then
        dzL = z_t(i,j) - z_b(i,j) ; dzR = z_t(i,j+1) - z_b(i,j+1)

        p_ave = -GxRho * (0.5 * (z_t(i,j) + z_b(i,j)) - z0pres(i,j))
        raL = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j) + dRho_dS*S(i,j)) + dRho_dp*p_ave)

        p_ave = -GxRho * (0.5 * (z_t(i,j+1) + z_b(i,j+1)) - z0pres(i,j+1))
        raR = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j+1) + dRho_dS*S(i,j+1)) + dRho_dp*p_ave)

        inty_dpa(i,j) = G_e*C1_6 * ((dzL*(2.0*raL + raR)) + (dzR*(2.0*raR + raL)))
      else
        hL = (z_t(i,j) - z_b(i,j)) + dz_neglect
        hR = (z_t(i,j+1) - z_b(i,j+1)) + dz_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom

        intz(1) = dpa(i,j) ; intz(5) = dpa(i,j+1)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          dz = (wt_L*(z_t(i,j) - z_b(i,j))) + (wt_R*(z_t(i,j+1) - z_b(i,j+1)))
          p_ave = -GxRho * ((wt_L * (0.5 * (z_t(i,j) + z_b(i,j)) - z0pres(i,j))) + &
                            (wt_R * (0.5 * (z_t(i,j+1) + z_b(i,j+1)) - z0pres(i,j+1))))
          rho_anom = (Rho_T0_S0 - rho_ref) + &
                     ((dRho_dT * ((wtT_L*T(i,j)) + (wtT_R*T(i,j+1))) + &
                       dRho_dS * ((wtT_L*S(i,j)) + (wtT_R*S(i,j+1)))) + dRho_dp * p_ave)
          intz(m) = G_e*rho_anom*dz
        enddo
        ! Use Boole's rule to integrate the values.
        inty_dpa(i,j) = C1_90*(7.0*(intz(1)+intz(5)) + 32.0*(intz(2)+intz(4)) + &
                               12.0*intz(3))
      endif

    enddo ; endif
  enddo
end subroutine int_density_dz_linear_fortran

!> Runs int_density_dz_linear_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the INT_DENSITY_DZ_LINEAR_MODE environment variable.
subroutine int_density_dz_linear(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, Rho_T0_S0, dRho_dT, &
                                 dRho_dS, dRho_dp, dpa_a, intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, &
                                 dz_neglect, MassWghtInterp, Z_0p_a)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0      !< The u-point box of the whole column,
                                                 !! [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0      !< The v-point box of the whole column,
                                                 !! [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHface   !< h-points on both sides of the u and v faces,
                                                !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> ppt].
  type(RealArray_t),    intent(in)  :: e_a       !< Height of interfaces [Z ~> m]
  real,                 intent(in)  :: rho_ref   !< A mean density [R ~> kg m-3], that
                                                 !! is subtracted out to reduce the magnitude of
                                                 !! each of the integrals.
  real,                 intent(in)  :: rho_0     !< A density [R ~> kg m-3], used to calculate
                                                 !! the pressure (as p~=-z*rho_0*G_e) used in
                                                 !! the equation of state.
  real,                 intent(in)  :: G_e       !< The Earth's gravitational acceleration
                                                 !! [L2 Z-1 T-2 ~> m s-2]
  real,                 intent(in)  :: Rho_T0_S0 !< The density at T=0, S=0 [R ~> kg m-3]
  real,                 intent(in)  :: dRho_dT   !< The derivative of density with temperature,
                                                 !! [R C-1 ~> kg m-3 degC-1]
  real,                 intent(in)  :: dRho_dS   !< The derivative of density with salinity,
                                                 !! in [R S-1 ~> kg m-3 ppt-1]
  real,                 intent(in)  :: dRho_dp   !< The derivative of density with pressure,
                                                 !! in [L-2 T2 ~> m-2 s2]
  type(RealArray_t),  intent(inout) :: dpa_a     !< The change in the pressure anomaly across the
                                                 !! layer [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: intz_dpa_a  !< The integral through the thickness of the layer
                                                 !! of the pressure anomaly relative to the anomaly
                                                 !! at the top of the layer [R L2 Z T-2 ~> Pa m]
  type(RealArray_t),  intent(inout) :: intx_dpa_a  !< The integral in x of the difference between the
                                                 !! pressure anomaly at the top and bottom of the
                                                 !! layer divided by the x grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: inty_dpa_a  !< The integral in y of the difference between the
                                                 !! pressure anomaly at the top and bottom of the
                                                 !! layer divided by the y grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: bathyT_a  !< The depth of the bathymetry [Z ~> m].
  type(RealArray_t),    intent(in)  :: SSH_a     !< The sea surface height [Z ~> m]
  real,                 intent(in)  :: dz_neglect !< A miniscule thickness change [Z ~> m].
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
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

  kernel = "int_density_dz_linear"
  mode = getenv_mode("INT_DENSITY_DZ_LINEAR_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_Rho_T0_S0", Rho_T0_S0)
        call rec%add("_dRho_dT", dRho_dT)
        call rec%add("_dRho_dS", dRho_dS)
        call rec%add("_dRho_dp", dRho_dp)
        call rec%add("_dpa_before", dpa_a)
        call rec%add("_intz_dpa_before", intz_dpa_a)
        call rec%add("_intx_dpa_before", intx_dpa_a)
        call rec%add("_inty_dpa_before", inty_dpa_a)
        call rec%add("_bathyT", bathyT_a)
        call rec%add("_SSH", SSH_a)
        call rec%add("_dz_neglect", dz_neglect)
        call rec%add("_MassWghtInterp", MassWghtInterp)
        call rec%add("_Z_0p", Z_0p_a)
      endif

      call int_density_dz_linear_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, Rho_T0_S0, &
                                         dRho_dT, dRho_dS, dRho_dp, dpa_a, intz_dpa_a, intx_dpa_a, inty_dpa_a, &
                                         bathyT_a, SSH_a, dz_neglect, MassWghtInterp, Z_0p_a)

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
      call turbotmp_int_density_dz_linear_bridge(bxH0_c, bxU0_c, bxV0_c, bxHface_c, T_c, S_c, e_c, rho_ref, rho_0, &
                                                 G_e, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dpa_c, intz_dpa_c, &
                                                 intx_dpa_c, inty_dpa_c, bathyT_c, SSH_c, dz_neglect, &
                                                 int(MassWghtInterp, c_int), Z_0p_c)
#endif

    case default
      call int_density_dz_linear_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, Rho_T0_S0, &
                                         dRho_dT, dRho_dS, dRho_dp, dpa_a, intz_dpa_a, intx_dpa_a, inty_dpa_a, &
                                         bathyT_a, SSH_a, dz_neglect, MassWghtInterp, Z_0p_a)

  end select

end subroutine int_density_dz_linear

!> Calculates analytical and nearly-analytical integrals in
!! pressure across layers of geopotential anomalies, which are required for
!! calculating the finite-volume form pressure accelerations in a non-Boussinesq
!! model.  Specific volume is assumed to vary linearly between adjacent points.
subroutine int_spec_vol_dp_linear_fortran(bxH0, bxQ0, bxHdza, T_a, S_a, p_a, alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, &
                                  dRho_dp, dza_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_neglect, &
                                  MassWghtInterp)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxQ0      !< The B-grid-index box of the whole column,
                                                 !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHdza    !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                !! computed
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> ppt].
  type(RealArray_t),    intent(in)  :: p_a       !< Interface pressures [R L2 T-2 ~> Pa].
  real,                 intent(in)  :: alpha_ref   !< A mean specific volume that is subtracted out
                            !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                            !! The calculation is mathematically identical with different values of
                            !! alpha_ref, but this reduces the effects of roundoff.
  real,                 intent(in)  :: Rho_T0_S0 !< The density at T=0, S=0 [R ~> kg m-3]
  real,                 intent(in)  :: dRho_dT   !< The derivative of density with temperature
                                                 !! [R C-1 ~> kg m-3 degC-1]
  real,                 intent(in)  :: dRho_dS   !< The derivative of density with salinity,
                                                 !! in [R S-1 ~> kg m-3 ppt-1]
  real,                 intent(in)  :: dRho_dp   !< The derivative of density with pressure,
                                                 !! in [L-2 T2 ~> m-2 s2]
  type(RealArray_t),  intent(inout) :: dza_a     !< The change in the geopotential anomaly across
                                                 !! the layer [L2 T-2 ~> m2 s-2]
  type(RealArray_t),  intent(inout) :: intp_dza_a  !< The integral in pressure through the layer of the
                                                 !! geopotential anomaly relative to the anomaly at the
                                                 !! bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
  type(RealArray_t),  intent(inout) :: intx_dza_a  !< The integral in x of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the x grid spacing
                                                 !! [L2 T-2 ~> m2 s-2]
  type(RealArray_t),  intent(inout) :: inty_dza_a  !< The integral in y of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the y grid spacing
                                                 !! [L2 T-2 ~> m2 s-2]
  type(RealArray_t),    intent(in)  :: bathyP_a  !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: P_surf_a  !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
  real,                 intent(in)  :: dP_neglect !< A miniscule pressure change with
                                                 !! the same units as p_t [R L2 T-2 ~> Pa]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  ! Local variables
  integer :: kstart, kend ! The first and last layers to work on, the k-range of bxH0
  real :: dRho          ! The density anomaly due to T, S and p [R ~> kg m-3]
  real :: lambda        ! The sound speed squared [L2 T-2 ~> m2 s-2]
  real :: eps, eps2     ! A nondimensional ratio and its square [nondim]
  real :: rem           ! [L2 T-2 ~> m2 s-2]
  real :: p_ave         ! The layer averaged pressure [R L2 T-2 ~> Pa]
  real :: alpha_p_ave   ! The specific volume at p_ave [R-1 ~> m3 kg-1]
  real :: alpha_anom    ! The specific volume anomaly from 1/rho_ref [R-1 ~> m3 kg-1]
  real :: aaL, aaR      ! The specific volume anomaly to the left and right [R-1 ~> m3 kg-1]
  real :: dp, dpL, dpR  ! Layer pressure thicknesses [R L2 T-2 ~> Pa]
  real :: hWght      ! A pressure-thickness below topography [R L2 T-2 ~> Pa]
  real :: hL, hR     ! Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
  real :: iDenom     ! The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
  real :: hWt_LL, hWt_LR ! hWt_LA is the weighted influence of A on the left column [nondim].
  real :: hWt_RL, hWt_RR ! hWt_RA is the weighted influence of A on the right column [nondim].
  real :: wt_L, wt_R ! The linear weights of the left and right columns [nondim].
  real :: wtT_L, wtT_R ! The weights for tracers from the left and right columns [nondim].
  real :: intp(5)    ! The integrals of specific volume with pressure at the
                     ! 5 sub-column locations [L2 T-2 ~> m2 s-2]
  logical :: do_massWeight ! Indicates whether to do mass weighting.
  logical :: top_massWeight ! Indicates whether to do mass weighting the sea surface
  logical :: massWeight_bug ! If true, use an incorrect expression to determine where to apply mass weighting
  real, parameter :: C1_3 = 1.0/3.0, C1_7 = 1.0/7.0, C1_9 = 1.0/9.0  ! Rational constants [nondim]
  real, parameter :: C1_6 = 1.0/6.0, C1_90 = 1.0/90.0  ! Rational constants [nondim].
  integer :: Isq, Ieq, Jsq, Jeq, ish, ieh, jsh, jeh, i, j, m
  real, dimension(:,:), contiguous, pointer :: T ! Layer k of T_a [C ~> degC]
  real, dimension(:,:), contiguous, pointer :: S ! Layer k of S_a [S ~> ppt]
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

    Isq = bxQ0%idxS(1) ; Ieq = bxQ0%idxE(1) ; Jsq = bxQ0%idxS(2) ; Jeq = bxQ0%idxE(2)
    ish = bxHdza%idxS(1) ; ieh = bxHdza%idxE(1) ; jsh = bxHdza%idxS(2) ; jeh = bxHdza%idxE(2)

    do_massWeight = BTEST(MassWghtInterp, 0)   ! True for odd values
    top_massWeight = BTEST(MassWghtInterp, 1)   ! True if the 2 bit is set
    massWeight_bug = BTEST(MassWghtInterp, 3)   ! True if the 8 bit is set

    lambda = 0.0 ; if (dRho_dp/=0.0) lambda = 1.0 / dRho_dp
    do j=jsh,jeh ; do i=ish,ieh
      dp = p_b(i,j) - p_t(i,j)
      p_ave = 0.5 * (p_t(i,j) + p_b(i,j))

      drho = (dRho_dT * T(i,j) + dRho_dS * S(i,j)) + dRho_dp * p_ave
      alpha_p_ave = 1.0 / (Rho_T0_S0 + drho)

      ! A realistic upbound of eps is ~0.02, using dRho_dp ~ (1500 m/s)**(-2), alpha_p_ave ~ 1/(1030 kg/m3)
      ! and dp ~ 1e8 Pa [~dz=10000m]. And if we use dp ~ 1e6 [~dz=100m], eps ~ 2e-4.
      ! Analytically dza = 1/dRho_dp * ln[(1+eps)/(1-eps)] - alpha_ref * dp, and the expression here gives the first
      ! five terms from its Taylor series with a truncation error of O(eps**11), which is beyond double floating
      ! point precision.
      eps = 0.5 * (dRho_dp * dp) * alpha_p_ave ; eps2 = eps * eps
      ! alpha_anom = 1.0/(Rho_T0_S0 + dRho) - alpha_ref
      alpha_anom = ((1.0 - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) / (Rho_T0_S0 + drho)
      ! The following expression would be more efficient but I suspect it changes answer.
      ! alpha_anom = ((1.0 - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) * alpha_p_ave
      rem = (lambda * eps2) * (C1_3 + eps2 * (0.2 + eps2 * (C1_7 + C1_9 * eps2)))
      dza(i,j) = alpha_anom * dp + 2.0 * eps * rem
      if (intp_dza_a%associated()) &
        intp_dza(i,j) = 0.5 * alpha_anom * dp**2 - dp * ((1.0 - eps) * rem)
    enddo ; enddo

    if (intx_dza_a%associated()) then ; do j=bxH0%idxS(2),bxH0%idxE(2) ; do I=Isq,Ieq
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

      if (hWght <= 0.0) then
        dpL = p_b(i,j) - p_t(i,j) ; dpR = p_b(i+1,j) - p_t(i+1,j)

        p_ave = 0.5 * (p_b(i,j) + p_t(i,j))
        drho = (dRho_dT*T(i,j) + dRho_dS*S(i,j)) + dRho_dp * p_ave
        aaL = ((1.0 - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)

        p_ave = 0.5 * (p_b(i+1,j) + p_t(i+1,j))
        drho = (dRho_dT*T(i+1,j) + dRho_dS*S(i+1,j)) + dRho_dp * p_ave
        aaR = ((1.0 - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)

        intx_dza(i,j) = C1_6 * (2.0*((dpL*aaL) + (dpR*aaR)) + ((dpL*aaR) + (dpR*aaL)))
      else
        hL = (p_b(i,j) - p_t(i,j)) + dP_neglect
        hR = (p_b(i+1,j) - p_t(i+1,j)) + dP_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom

        intp(1) = dza(i,j) ; intp(5) = dza(i+1,j)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          ! T, S, and p are interpolated in the horizontal.  The p interpolation
          ! is linear, but for T and S it may be thickness weighted.
          dp = (wt_L*(p_b(i,j) - p_t(i,j))) + (wt_R*(p_b(i+1,j) - p_t(i+1,j)))
          p_ave = 0.5*((wt_L*(p_t(i,j)+p_b(i,j))) + (wt_R*(p_t(i+1,j)+p_b(i+1,j))))

          drho = (dRho_dT*((wtT_L*T(i,j)) + (wtT_R*T(i+1,j))) + &
                  dRho_dS*((wtT_L*S(i,j)) + (wtT_R*S(i+1,j)))) + dRho_dp * p_ave
          ! alpha_anom = 1.0/(Rho_T0_S0  + drho)) - alpha_ref
          alpha_anom = ((1.0-Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)
          intp(m) = alpha_anom*dp
        enddo
        ! Use Boole's rule to integrate the interface height anomaly values in y.
        intx_dza(i,j) = C1_90*(7.0*(intp(1)+intp(5)) + 32.0*(intp(2)+intp(4)) + &
                               12.0*intp(3))
      endif
    enddo ; enddo ; endif

    if (inty_dza_a%associated()) then ; do J=Jsq,Jeq ; do i=bxH0%idxS(1),bxH0%idxE(1)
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

      if (hWght <= 0.0) then
        dpL = p_b(i,j) - p_t(i,j) ; dpR = p_b(i,j+1) - p_t(i,j+1)

        p_ave = 0.5 * (p_b(i,j) + p_t(i,j)) + dRho_dp * p_ave
        drho = (dRho_dT*T(i,j) + dRho_dS*S(i,j)) + dRho_dp * p_ave
        aaL = ((1.0 - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)

        p_ave = 0.5 * (p_b(i,j+1) + p_t(i,j+1)) + dRho_dp * p_ave
        drho = (dRho_dT*T(i,j+1) + dRho_dS*S(i,j+1)) + dRho_dp * p_ave
        aaR = ((1.0 - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)

        inty_dza(i,j) = C1_6 * (2.0*((dpL*aaL) + (dpR*aaR)) + ((dpL*aaR) + (dpR*aaL)))
      else
        hL = (p_b(i,j) - p_t(i,j)) + dP_neglect
        hR = (p_b(i,j+1) - p_t(i,j+1)) + dP_neglect
        hWght = hWght * ( (hL-hR)/(hL+hR) )**2
        iDenom = 1.0 / ( hWght*(hR + hL) + hL*hR )
        hWt_LL = (hWght*hL + hR*hL) * iDenom ; hWt_LR = (hWght*hR) * iDenom
        hWt_RR = (hWght*hR + hR*hL) * iDenom ; hWt_RL = (hWght*hL) * iDenom

        intp(1) = dza(i,j) ; intp(5) = dza(i,j+1)
        do m=2,4
          wt_L = 0.25*real(5-m) ; wt_R = 1.0-wt_L
          wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL) ; wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR)

          ! T, S, and p are interpolated in the horizontal.  The p interpolation
          ! is linear, but for T and S it may be thickness weighted.
          dp = (wt_L*(p_b(i,j) - p_t(i,j))) + (wt_R*(p_b(i,j+1) - p_t(i,j+1)))
          p_ave = 0.5*((wt_L*(p_t(i,j)+p_b(i,j))) + (wt_R*(p_t(i,j+1)+p_b(i,j+1))))

          drho = (dRho_dT*((wtT_L*T(i,j)) + (wtT_R*T(i,j+1))) + &
                  dRho_dS*((wtT_L*S(i,j)) + (wtT_R*S(i,j+1)))) + dRho_dp * p_ave
          ! alpha_anom = 1.0/(Rho_T0_S0  + drho)) - alpha_ref
          alpha_anom = ((1.0-Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho)
          intp(m) = alpha_anom*dp
        enddo
        ! Use Boole's rule to integrate the interface height anomaly values in y.
        inty_dza(i,j) = C1_90*(7.0*(intp(1)+intp(5)) + 32.0*(intp(2)+intp(4)) + &
                               12.0*intp(3))
      endif
    enddo ; enddo ; endif
  enddo
end subroutine int_spec_vol_dp_linear_fortran

!> Runs int_spec_vol_dp_linear_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the INT_SPEC_VOL_DP_LINEAR_MODE environment variable.
subroutine int_spec_vol_dp_linear(bxH0, bxQ0, bxHdza, T_a, S_a, p_a, alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, &
                                  dza_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_neglect, &
                                  MassWghtInterp)
  type(Box_t),         intent(in)  :: bxH0      !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxQ0      !< The B-grid-index box of the whole column,
                                                 !! [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHdza    !< h-points where dza is computed,
                                                !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in
                                                !! i if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is
                                                !! computed
  type(RealArray_t),    intent(in)  :: T_a       !< Potential temperature relative to the surface
                                                 !! [C ~> degC].
  type(RealArray_t),    intent(in)  :: S_a       !< Salinity [S ~> ppt].
  type(RealArray_t),    intent(in)  :: p_a       !< Interface pressures [R L2 T-2 ~> Pa].
  real,                 intent(in)  :: alpha_ref   !< A mean specific volume that is subtracted out
                            !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1].
                            !! The calculation is mathematically identical with different values of
                            !! alpha_ref, but this reduces the effects of roundoff.
  real,                 intent(in)  :: Rho_T0_S0 !< The density at T=0, S=0 [R ~> kg m-3]
  real,                 intent(in)  :: dRho_dT   !< The derivative of density with temperature
                                                 !! [R C-1 ~> kg m-3 degC-1]
  real,                 intent(in)  :: dRho_dS   !< The derivative of density with salinity,
                                                 !! in [R S-1 ~> kg m-3 ppt-1]
  real,                 intent(in)  :: dRho_dp   !< The derivative of density with pressure,
                                                 !! in [L-2 T2 ~> m-2 s2]
  type(RealArray_t),  intent(inout) :: dza_a     !< The change in the geopotential anomaly across
                                                 !! the layer [L2 T-2 ~> m2 s-2]
  type(RealArray_t),  intent(inout) :: intp_dza_a  !< The integral in pressure through the layer of the
                                                 !! geopotential anomaly relative to the anomaly at the
                                                 !! bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
  type(RealArray_t),  intent(inout) :: intx_dza_a  !< The integral in x of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the x grid spacing
                                                 !! [L2 T-2 ~> m2 s-2]
  type(RealArray_t),  intent(inout) :: inty_dza_a  !< The integral in y of the difference between the
                                                 !! geopotential anomaly at the top and bottom of
                                                 !! the layer divided by the y grid spacing
                                                 !! [L2 T-2 ~> m2 s-2]
  type(RealArray_t),    intent(in)  :: bathyP_a  !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: P_surf_a  !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
  real,                 intent(in)  :: dP_neglect !< A miniscule pressure change with
                                                 !! the same units as p_t [R L2 T-2 ~> Pa]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                                 !! mass weighting to interpolate T/S in integrals
  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxHdza_c
  type(RealArray_C)  :: T_c, S_c, p_c, dza_c, intp_dza_c, intx_dza_c, inty_dza_c, bathyP_c, P_surf_c
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "int_spec_vol_dp_linear"
  mode = getenv_mode("INT_SPEC_VOL_DP_LINEAR_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxHdza", bxHdza)
        call rec%add("_T", T_a)
        call rec%add("_S", S_a)
        call rec%add("_p", p_a)
        call rec%add("_alpha_ref", alpha_ref)
        call rec%add("_Rho_T0_S0", Rho_T0_S0)
        call rec%add("_dRho_dT", dRho_dT)
        call rec%add("_dRho_dS", dRho_dS)
        call rec%add("_dRho_dp", dRho_dp)
        call rec%add("_dza_before", dza_a)
        call rec%add("_intp_dza_before", intp_dza_a)
        call rec%add("_intx_dza_before", intx_dza_a)
        call rec%add("_inty_dza_before", inty_dza_a)
        call rec%add("_bathyP", bathyP_a)
        call rec%add("_P_surf", P_surf_a)
        call rec%add("_dP_neglect", dP_neglect)
        call rec%add("_MassWghtInterp", MassWghtInterp)
      endif

      call int_spec_vol_dp_linear_fortran(bxH0, bxQ0, bxHdza, T_a, S_a, p_a, alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, &
                                          dRho_dp, dza_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, &
                                          dP_neglect, MassWghtInterp)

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
      bxQ0_c = bxQ0%to_c()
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
      call turbotmp_int_spec_vol_dp_linear_bridge(bxH0_c, bxQ0_c, bxHdza_c, T_c, S_c, p_c, alpha_ref, Rho_T0_S0, &
                                                  dRho_dT, dRho_dS, dRho_dp, dza_c, intp_dza_c, intx_dza_c, &
                                                  inty_dza_c, bathyP_c, P_surf_c, dP_neglect, &
                                                  int(MassWghtInterp, c_int))
#endif

    case default
      call int_spec_vol_dp_linear_fortran(bxH0, bxQ0, bxHdza, T_a, S_a, p_a, alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, &
                                          dRho_dp, dza_a, intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, &
                                          dP_neglect, MassWghtInterp)

  end select

end subroutine int_spec_vol_dp_linear

!> Calculate the in-situ density for 1D arraya inputs and outputs.
subroutine calculate_density_array_linear(this, T, S, pressure, rho, start, npts, rho_ref)
  class(linear_EOS),  intent(in)  :: this     !< This EOS
  real, dimension(:), intent(in)  :: T        !< Potential temperature relative to the surface [degC]
  real, dimension(:), intent(in)  :: S        !< Salinity [ppt]
  real, dimension(:), intent(in)  :: pressure !< Pressure [Pa]
  real, dimension(:), intent(out) :: rho      !< In situ density [kg m-3]
  integer,            intent(in)  :: start    !< The starting index for calculations
  integer,            intent(in)  :: npts     !< The number of values to calculate
  real,     optional, intent(in)  :: rho_ref  !< A reference density [kg m-3]

  ! Local variables
  integer :: j

  if (present(rho_ref)) then
    do j = start, start+npts-1
      rho(j) = density_anomaly_elem_linear(this, T(j), S(j), pressure(j), rho_ref)
    enddo
  else
    do j = start, start+npts-1
      rho(j) = density_elem_linear(this, T(j), S(j), pressure(j))
    enddo
  endif

end subroutine calculate_density_array_linear

!> Calculate the in-situ specific volume for 1D array inputs and outputs.
subroutine calculate_spec_vol_array_linear(this, T, S, pressure, specvol, start, npts, spv_ref)
  class(linear_EOS),  intent(in) :: this      !< This EOS
  real, dimension(:), intent(in)  :: T        !< Potential temperature relative to the surface [degC]
  real, dimension(:), intent(in)  :: S        !< Salinity [ppt]
  real, dimension(:), intent(in)  :: pressure !< Pressure [Pa]
  real, dimension(:), intent(out) :: specvol  !< In situ specific volume [m3 kg-1]
  integer,            intent(in)  :: start    !< The starting index for calculations
  integer,            intent(in)  :: npts     !< The number of values to calculate
  real,     optional, intent(in)  :: spv_ref  !< A reference specific volume [m3 kg-1]

  ! Local variables
  integer :: j

  if (present(spv_ref)) then
    do j = start, start+npts-1
      specvol(j) = spec_vol_anomaly_elem_linear(this, T(j), S(j), pressure(j), spv_ref)
    enddo
  else
    do j = start, start+npts-1
      specvol(j) = spec_vol_elem_linear(this, T(j), S(j), pressure(j) )
    enddo
  endif

end subroutine calculate_spec_vol_array_linear

end module MOM_EOS_linear
