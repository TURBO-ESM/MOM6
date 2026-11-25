! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

!> A thin wrapper for Boussinesq/non-Boussinesq forms of the pressure force calculation.
module MOM_PressureForce

use MOM_diag_mediator, only : diag_ctrl, time_type
use MOM_error_handler, only : MOM_error, MOM_mesg, FATAL, WARNING, is_root_pe
use MOM_file_parser, only : get_param, log_version, param_file_type
use MOM_grid, only : ocean_grid_type
use MOM_PressureForce_FV, only : PressureForce_FV_Bouss_a, PressureForce_FV_Bouss_mid, PressureForce_FV_Bouss_b
use MOM_PressureForce_FV, only : PressureForce_FV_nonBouss_a, PressureForce_FV_nonBouss_mid
use MOM_PressureForce_FV, only : PressureForce_FV_nonBouss_b
use MOM_PressureForce_FV, only : PressureForce_FV_init
use MOM_PressureForce_FV, only : PressureForce_FV_CS
use MOM_PressureForce_FV, only : PressureForce_FV_Bouss_pre, PressureForce_FV_Bouss_post
use MOM_PressureForce_FV, only : PressureForce_FV_nonBouss_pre, PressureForce_FV_nonBouss_post
use MOM_PressureForce_Mont, only : PressureForce_Mont_Bouss, PressureForce_Mont_nonBouss_a
use MOM_PressureForce_Mont, only : PressureForce_Mont_nonBouss_mid, PressureForce_Mont_nonBouss_b
use MOM_PressureForce_Mont, only : PressureForce_Mont_init
use MOM_PressureForce_Mont, only : PressureForce_Mont_CS
use MOM_PressureForce_Mont, only : PressureForce_Mont_Bouss_pre, PressureForce_Mont_nonBouss_pre
use MOM_PressureForce_Mont, only : PressureForce_Mont_post
use MOM_self_attr_load, only : SAL_CS
use MOM_tidal_forcing, only : tidal_forcing_CS
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs, accel_diag_ptrs
use MOM_verticalGrid, only : verticalGrid_type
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

  if (CS%Analytic_FV_PGF) then
    if (GV%Boussinesq) then
      call PressureForce_FV_Bouss_pre(h, tv, G, GV, US, CS%PressureForce_FV, ALE_CSp, e_sal, e_tidal_eq, &
                                      e_tidal_sal, e_sal_and_tide, T_t, T_b, S_t, S_b)
    else
      call PressureForce_FV_nonBouss_pre(h, tv, G, GV, US, CS%PressureForce_FV, ALE_CSp, e_tidal_eq, e_tidal_sal, &
                                         T_t, T_b, S_t, S_b)
    endif
  else
    if (GV%Boussinesq) then
      call PressureForce_Mont_Bouss_pre(h, tv, G, GV, US, CS%PressureForce_Mont, e_sal, e_tidal_eq, e_tidal_sal)
    else
      call PressureForce_Mont_nonBouss_pre(tv, G, US, CS%PressureForce_Mont, e_tidal_eq, e_tidal_sal)
    endif
  endif

  call PressureForce_TR(h, tv, PFu, PFv, G, GV, US, CS, ALE_CSp, ADp, p_atm, e_sal, e_tidal_eq, e_tidal_sal, &
                        e_sal_and_tide, e_sal_diag, MassWt_u, MassWt_v, p_stanley, rho_pgf, rho_stanley_pgf, &
                        T_t, T_b, S_t, S_b, pbce, eta)

  if (CS%Analytic_FV_PGF) then
    if (GV%Boussinesq) then
      call PressureForce_FV_Bouss_post(G, GV, CS%PressureForce_FV, ADp, e_sal_diag, e_tidal_eq, e_tidal_sal, &
                                       e_sal_and_tide, MassWt_u, MassWt_v, p_stanley, rho_pgf, rho_stanley_pgf)
    else
      call PressureForce_FV_nonBouss_post(G, GV, CS%PressureForce_FV, ADp, e_sal_diag, e_tidal_eq, e_tidal_sal, &
                                          e_sal_and_tide, MassWt_u, MassWt_v)
    endif
  else
    call PressureForce_Mont_post(G, CS%PressureForce_Mont, e_sal, e_tidal_eq, e_tidal_sal)
  endif

end subroutine PressureForce

!> The implementation of PressureForce (the root of its call tree): calls the finite volume or
!! Montgomery potential form of the pressure force, in its Boussinesq or non-Boussinesq version.
subroutine PressureForce_TR(h, tv, PFu, PFv, G, GV, US, CS, ALE_CSp, ADp, p_atm, e_sal, e_tidal_eq, &
                            e_tidal_sal, e_sal_and_tide, e_sal_diag, MassWt_u, MassWt_v, p_stanley, &
                            rho_pgf, rho_stanley_pgf, T_t, T_b, S_t, S_b, pbce, eta)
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
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(inout) :: e_sal !< The bottom geopotential anomaly due to
                                               !! self-attraction and loading [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(inout) :: e_tidal_eq !< The bottom geopotential anomaly due to tidal
                                               !! forces from astronomical sources [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(inout) :: e_tidal_sal !< The bottom geopotential anomaly due to harmonic
                                               !! self-attraction and loading specific to tides [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(inout) :: e_sal_and_tide !< The summation of self-attraction and loading
                                               !! and tidal forcing [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(out) :: e_sal_diag !< e_sal as the finite volume forms post it, before
                                               !! any later change to it [Z ~> m].
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), &
                           intent(out) :: MassWt_u !< The fractional mass weighting at a u-point [nondim].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), &
                           intent(out) :: MassWt_v !< The fractional mass weighting at a v-point [nondim].
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)), &
                           intent(out) :: p_stanley !< Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
  real, dimension(SZI_(G),SZJ_(G),SZK_(G)), &
                           intent(out) :: rho_pgf, rho_stanley_pgf !< Density [R ~> kg m-3] from EOS with
                                               !! and without SGS T variance in Stanley parameterization.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                           intent(inout) :: S_t, S_b !< Top and bottom edge values for linear reconstructions
                                               !! of salinity within each layer [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                           intent(inout) :: T_t, T_b !< Top and bottom edge values for linear reconstructions
                                               !! of temperature within each layer [C ~> degC].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                 optional, intent(out) :: pbce !< The baroclinic pressure anomaly in each layer
                                               !! due to eta anomalies [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1].
  real, dimension(SZI_(G),SZJ_(G)), &
                 optional, intent(out) :: eta  !< The bottom mass used to calculate PFu and PFv,
                                               !! [H ~> m or kg m-2], with any tidal contributions.
  ! Local variables
  ! The values that pass from the first stage of a form of the pressure force (the _a routine) to the
  ! Fortran-only work between its stages (the _mid routine) and to its second stage (the _b routine).
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1) :: e ! Interface height in depth units [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1) :: &
    pa          ! The pressure anomaly (i.e. pressure + g*RHO_0*e) at the
                ! the interface atop a layer [R L2 T-2 ~> Pa].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)) :: &
    dpa, &      ! The change in pressure anomaly between the top and bottom
                ! of a layer [R L2 T-2 ~> Pa].
    intz_dpa    ! The vertical integral in depth of the pressure anomaly less the
                ! pressure anomaly at the top of the layer [H R L2 T-2 ~> m Pa].
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)) :: &
    intx_dpa    ! The change in intx_pa through a layer [R L2 T-2 ~> Pa].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)) :: &
    inty_dpa    ! The change in inty_pa through a layer [R L2 T-2 ~> Pa].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1) :: p ! Interface pressure [R L2 T-2 ~> Pa].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1) :: &
    za          ! The geopotential anomaly (i.e. g*e + alpha_0*pressure) at the
                ! interfaces [L2 T-2 ~> m2 s-2].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)) :: &
    dza, &      ! The change in geopotential anomaly between the top and bottom
                ! of a layer [L2 T-2 ~> m2 s-2].
    intp_dza    ! The vertical integral in depth of the pressure anomaly less
                ! the pressure anomaly at the top of the layer [R L4 T-4 ~> Pa m2 s-2].
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)) :: &
    intx_dza    ! The change in intx_za through a layer [L2 T-2 ~> m2 s-2].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)) :: &
    inty_dza    ! The change in inty_za through a layer [L2 T-2 ~> m2 s-2].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)) :: &
    T_tmp, &    ! Temporary array of temperatures where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [C ~> degC].
    S_tmp       ! Temporary array of salinities where layers that are lighter
                ! than the mixed layer have the mixed layer's properties [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G))  :: &
    Z_0p, &       ! The height at which the pressure used in the equation of state is 0 [Z ~> m]
    SSH, &      ! Sea surfae height anomaly for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is False [Z ~> m].
    pbot, &     ! Total bottom pressure for self-attraction and loading. Used if
                ! CALCULATE_SAL is True and SAL_USE_BPA is True [R L2 T-2 ~> Pa].
    geopot_bot    !   Bottom geopotential relative to a temporally fixed reference value,
                  ! including any tidal contributions [L2 T-2 ~> m2 s-2].

  if (CS%Analytic_FV_PGF) then
    if (GV%Boussinesq) then
      call PressureForce_FV_Bouss_a(h, tv, G, GV, US, CS%PressureForce_FV, ALE_CSp, p_atm, e_sal, e_tidal_eq, &
                                    e_tidal_sal, e_sal_and_tide, MassWt_u, MassWt_v, T_t, T_b, S_t, S_b, e, &
                                    pa, dpa, intz_dpa, intx_dpa, inty_dpa, Z_0p, T_tmp, S_tmp, SSH, pbot)
      call PressureForce_FV_Bouss_mid(G, US, CS%PressureForce_FV, SSH, pbot, e_sal)
      call PressureForce_FV_Bouss_b(h, tv, PFu, PFv, G, GV, US, CS%PressureForce_FV, ALE_CSp, ADp, p_atm, &
                                    e_sal, e_tidal_eq, e_tidal_sal, e_sal_and_tide, e_sal_diag, p_stanley, &
                                    rho_pgf, rho_stanley_pgf, T_t, T_b, S_t, S_b, e, pa, dpa, intz_dpa, &
                                    intx_dpa, inty_dpa, Z_0p, T_tmp, S_tmp, pbce, eta)
    else
      call PressureForce_FV_nonBouss_a(h, tv, G, GV, US, CS%PressureForce_FV, ALE_CSp, p_atm, MassWt_u, &
                                       MassWt_v, T_t, T_b, S_t, S_b, p, T_tmp, S_tmp, dza, intp_dza, intx_dza, &
                                       inty_dza, za, SSH, pbot)
      call PressureForce_FV_nonBouss_mid(G, GV, US, CS%PressureForce_FV, SSH, pbot, e_sal, e_sal_and_tide, &
                                         e_tidal_eq, e_tidal_sal)
      call PressureForce_FV_nonBouss_b(h, tv, PFu, PFv, G, GV, US, CS%PressureForce_FV, ALE_CSp, ADp, p_atm, &
                                       e_tidal_eq, e_tidal_sal, e_sal_and_tide, e_sal_diag, T_t, T_b, S_t, &
                                       S_b, p, T_tmp, S_tmp, dza, intp_dza, intx_dza, inty_dza, za, e_sal, &
                                       pbce, eta)
    endif
  else
    if (GV%Boussinesq) then
      call PressureForce_Mont_Bouss(h, tv, PFu, PFv, G, GV, US, CS%PressureForce_Mont, &
                                    p_atm, e_sal, e_tidal_eq, e_tidal_sal, pbce, eta)
    else
      call PressureForce_Mont_nonBouss_a(h, tv, G, GV, US, CS%PressureForce_Mont, p_atm, p, SSH, geopot_bot, &
                                         eta)
      call PressureForce_Mont_nonBouss_mid(G, US, CS%PressureForce_Mont, SSH, e_sal)
      call PressureForce_Mont_nonBouss_b(tv, PFu, PFv, G, GV, US, CS%PressureForce_Mont, e_sal, e_tidal_eq, &
                                         e_tidal_sal, p, geopot_bot, pbce)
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
