! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

!> The C-interoperable mirror of the equation of state structure (EOS_type) that the bridges to the
!! C++ kernels pass, with its converter and capture helper, kept beside MOM_EOS.
module MOM_EOS_containers

use iso_c_binding,     only : c_int, c_bool, c_double, c_null_char
use array_mod,         only : RealArray_t, RealArray_C
use box_mod,           only : Box_t, Box_C
use MOM_EOS,           only : EOS_type, analytic_int_density_dz_fortran
use MOM_EOS,           only : analytic_int_specific_vol_dp_fortran
use MOM_EOS_linear,    only : linear_EOS
use MOM_EOS_Wright,    only : buggy_Wright_EOS
use MOM_error_handler, only : is_root_pe
use posix,             only : mkdir_posix
use turbotmp_helperF,  only : io_recorder, getenv_mode, already_recorded, mark_recorded
use turbotmp_helperF,  only : TIMH_runAMREX, TIMH_capture, TIMH_runFORTRAN

implicit none ; private

public EOS_C, EOS_to_c, record_EOS, analytic_int_density_dz, analytic_int_specific_vol_dp

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

!> A C-interoperable mirror of EOS_type: every component but the polymorphic type, with its members
!! in the same order, then the constants of the forms that have them, which EOS_to_c copies from
!! type.
type, bind(C) :: EOS_C
  integer(c_int)  :: form_of_EOS        !< The equation of state to use.
  integer(c_int)  :: form_of_TFreeze    !< The expression for the potential temperature of the
                                        !! freezing point.
  logical(c_bool) :: EOS_quadrature     !< If true, always use the generic (quadrature) code for the
                                        !! integrals of density.
  logical(c_bool) :: Compressible       !< If true, in situ density is a function of pressure.
  real(c_double)  :: Rho_T0_S0          !< The density at T=0, S=0 [kg m-3]
  real(c_double)  :: dRho_dT            !< The partial derivative of density with temperature
                                        !! [kg m-3 degC-1]
  real(c_double)  :: dRho_dS            !< The partial derivative of density with salinity
                                        !! [kg m-3 ppt-1]
  real(c_double)  :: dRho_dp            !< The partial derivative of density with pressure [s2 m-2]
  real(c_double)  :: TFr_S0_P0          !< The freezing potential temperature at S=0, P=0 [degC]
  real(c_double)  :: dTFr_dS            !< The derivative of freezing point with salinity
                                        !! [degC ppt-1]
  real(c_double)  :: dTFr_dp            !< The derivative of freezing point with pressure
                                        !! [degC Pa-1]
  logical(c_bool) :: use_conT_absS      !< True if the model internal temperature is the
                                        !! conservative temperature and the salinity is absolute
                                        !! salinity.
  logical(c_bool) :: TFreeze_S_is_pracS !< True if the freezing point expression is formulated
                                        !! from practical salinity
  logical(c_bool) :: TFreeze_T_is_potT  !< True if the freezing point expression yields a
                                        !! potential temperature
  logical(c_bool) :: use_Wright_2nd_deriv_bug !< If true, use the buggy version of the second
                                        !! derivatives of density with temperature and with
                                        !! temperature and pressure.
  real(c_double)  :: m_to_Z             !< A constant that translates distances in meters to the
                                        !! units of depth [Z m-1 ~> 1]
  real(c_double)  :: kg_m3_to_R         !< A constant that translates kilograms per meter cubed to
                                        !! the units of density [R m3 kg-1 ~> 1]
  real(c_double)  :: R_to_kg_m3         !< A constant that translates the units of density to
                                        !! kilograms per meter cubed [kg m-3 R-1 ~> 1]
  real(c_double)  :: RL2_T2_to_Pa       !< Convert pressures from R L2 T-2 to Pa [Pa T2 R-1 L-2 ~> 1]
  real(c_double)  :: L_T_to_m_s         !< Convert lateral velocities from L T-1 to m s-1
                                        !! [m T s-1 L-1 ~> 1]
  real(c_double)  :: degC_to_C          !< A constant that translates degrees Celsius to the units
                                        !! of temperature [C degC-1 ~> 1]
  real(c_double)  :: C_to_degC          !< A constant that translates the units of temperature to
                                        !! degrees Celsius [degC C-1 ~> 1]
  real(c_double)  :: ppt_to_S           !< A constant that translates parts per thousand to the
                                        !! units of salinity [S ppt-1 ~> 1]
  real(c_double)  :: S_to_ppt           !< A constant that translates the units of salinity to
                                        !! parts per thousand [ppt S-1 ~> 1]
  ! The constants of the forms that have them, from type; 0 when type is another form.
  real(c_double)  :: lin_Rho_T0_S0      !< linear_EOS%Rho_T0_S0, the density at T=0, S=0 and p=0
                                        !! [kg m-3]
  real(c_double)  :: lin_dRho_dT        !< linear_EOS%dRho_dT, the derivative of density with
                                        !! temperature [kg m-3 degC-1]
  real(c_double)  :: lin_dRho_dS        !< linear_EOS%dRho_dS, the derivative of density with
                                        !! salinity [kg m-3 ppt-1]
  real(c_double)  :: lin_dRho_dp        !< linear_EOS%dRho_dp, the derivative of density with
                                        !! pressure [s2 m-2]
  real(c_double)  :: Wright_three       !< buggy_Wright_EOS%three, a constant that can be adjusted
                                        !! to recreate some bugs [nondim]
end type EOS_C

!----------------------------------------
! C interface (bridge to C++)
!----------------------------------------
interface
  !> Bridge for the analytic_int_density_dz subroutine
  subroutine turbotmp_analytic_int_density_dz_bridge(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, EOS, &
                                                     dpa, intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, &
                                                     MassWghtInterp, Z_0p) bind(C)
    use iso_c_binding, only : c_double, c_int
    use array_mod, only : RealArray_C
    use box_mod, only : Box_C
    import :: EOS_C
    implicit none
    type(Box_C), intent(in)           :: bxH0           !< The h-point box of the whole column,
                                                        !! [isc:iec, jsc:jec, 1:nz]
    type(Box_C), intent(in)           :: bxU0           !< The u-point box of the whole column,
                                                        !! [IscB:IecB, jsc:jec, 1:nz]
    type(Box_C), intent(in)           :: bxV0           !< The v-point box of the whole column,
                                                        !! [isc:iec, JscB:JecB, 1:nz]
    type(Box_C), intent(in)           :: bxHface        !< h-points on both sides of the u and v faces,
                                                        !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
    type(RealArray_C), intent(in)     :: T              !< Potential temperature referenced to the surface [C ~> degC]
    type(RealArray_C), intent(in)     :: S              !< Salinity [S ~> ppt]
    type(RealArray_C), intent(in)     :: e              !< Height of interfaces [Z ~> m]
    real(c_double), intent(in), value :: rho_ref        !< A mean density [R ~> kg m-3], that is
                                                        !! subtracted out to reduce the magnitude of each of the
                                                        !! integrals.
    real(c_double), intent(in), value :: rho_0          !< A density [R ~> kg m-3], that is used
                                                        !! to calculate the pressure (as p~=-z*rho_0*G_e)
                                                        !! used in the equation of state.
    real(c_double), intent(in), value :: G_e            !< The Earth's gravitational acceleration
                                                        !! [L2 Z-1 T-2 ~> m s-2]
    type(EOS_C), intent(in)           :: EOS            !< Equation of state structure
    type(RealArray_C), intent(inout)  :: dpa            !< The change in the pressure anomaly
                                                        !! across the layer [R L2 T-2 ~> Pa]
    type(RealArray_C), intent(inout)  :: intz_dpa       !< The integral through the thickness of the
                                                        !! layer of the pressure anomaly relative to the
                                                        !! anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
    type(RealArray_C), intent(inout)  :: intx_dpa       !< The integral in x of the difference between
                                                        !! the pressure anomaly at the top and bottom of the
                                                        !! layer divided by the x grid spacing [R L2 T-2 ~> Pa]
    type(RealArray_C), intent(inout)  :: inty_dpa       !< The integral in y of the difference between
                                                        !! the pressure anomaly at the top and bottom of the
                                                        !! layer divided by the y grid spacing [R L2 T-2 ~> Pa]
    type(RealArray_C), intent(in)     :: bathyT         !< The depth of the bathymetry [Z ~> m]
    type(RealArray_C), intent(in)     :: SSH            !< The sea surface height [Z ~> m]
    real(c_double), intent(in), value :: dz_neglect     !< A miniscule thickness change [Z ~> m]
    integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                        !! mass weighting to interpolate T/S in integrals
    type(RealArray_C), intent(in)     :: Z_0p           !< The height at which the pressure is 0 [Z ~> m]
  end subroutine turbotmp_analytic_int_density_dz_bridge

  !> Bridge for the analytic_int_specific_vol_dp subroutine
  subroutine turbotmp_analytic_int_specific_vol_dp_bridge(bxH0, bxQ0, bxU0, bxV0, bxHdza, T, S, p, alpha_ref, EOS, &
                                                          dza, intp_dza, intx_dza, inty_dza, bathyP, P_surf, &
                                                          dP_tiny, MassWghtInterp) bind(C)
    use iso_c_binding, only : c_double, c_int
    use array_mod, only : RealArray_C
    use box_mod, only : Box_C
    import :: EOS_C
    implicit none
    type(Box_C), intent(in)           :: bxH0           !< The h-point box of the whole column,
                                                        !! [isc:iec, jsc:jec, 1:nz]
    type(Box_C), intent(in)           :: bxQ0           !< The B-grid-index box of the whole column,
                                                        !! [IscB:IecB, JscB:JecB, 1:nz]
    type(Box_C), intent(in)           :: bxU0           !< The u-point box of the whole column,
                                                        !! [IscB:IecB, jsc:jec, 1:nz]
    type(Box_C), intent(in)           :: bxV0           !< The v-point box of the whole column,
                                                        !! [isc:iec, JscB:JecB, 1:nz]
    type(Box_C), intent(in)           :: bxHdza         !< h-points where dza is computed,
                                            !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in i
                                            !! if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is computed
    type(RealArray_C), intent(in)     :: T              !< Potential temperature referenced to the surface [C ~> degC]
    type(RealArray_C), intent(in)     :: S              !< Salinity [S ~> ppt]
    type(RealArray_C), intent(in)     :: p              !< Interface pressures [R L2 T-2 ~> Pa].
    real(c_double), intent(in), value :: alpha_ref      !< A mean specific volume that is subtracted out
                                                  !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1]
                                               !! The calculation is mathematically identical with different values of
                                                        !! alpha_ref, but this reduces the effects of roundoff.
    type(EOS_C), intent(in)           :: EOS            !< Equation of state structure
    type(RealArray_C), intent(inout)  :: dza            !< The change in the geopotential anomaly across
                                                        !! the layer [L2 T-2 ~> m2 s-2]
    type(RealArray_C), intent(inout)  :: intp_dza       !< The integral in pressure through the layer of the
                                                  !! geopotential anomaly relative to the anomaly at the bottom of the
                                                        !! layer [R L4 T-4 ~> Pa m2 s-2]
    type(RealArray_C), intent(inout)  :: intx_dza       !< The integral in x of the difference between the
                                                 !! geopotential anomaly at the top and bottom of the layer divided by
                                                        !! the x grid spacing [L2 T-2 ~> m2 s-2]
    type(RealArray_C), intent(inout)  :: inty_dza       !< The integral in y of the difference between the
                                                 !! geopotential anomaly at the top and bottom of the layer divided by
                                                        !! the y grid spacing [L2 T-2 ~> m2 s-2]
    type(RealArray_C), intent(in)     :: bathyP         !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
    type(RealArray_C), intent(in)     :: P_surf         !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
    real(c_double), intent(in), value :: dP_tiny        !< A miniscule pressure change with
                                                        !! the same units as p_t [R L2 T-2 ~> Pa]
    integer(c_int), intent(in), value :: MassWghtInterp !< A flag indicating whether and how to use
                                                        !! mass weighting to interpolate T/S in integrals
  end subroutine turbotmp_analytic_int_specific_vol_dp_bridge
end interface

contains

!> Converts an EOS_type to its bind(C) mirror, with the constants of the form in use.
function EOS_to_c(EOS) result(cdesc)
  type(EOS_type), intent(in) :: EOS   !< Equation of state structure
  type(EOS_C)                :: cdesc !< bind(C) mirror of EOS

  cdesc%form_of_EOS              = EOS%form_of_EOS
  cdesc%form_of_TFreeze          = EOS%form_of_TFreeze
  cdesc%EOS_quadrature           = EOS%EOS_quadrature
  cdesc%Compressible             = EOS%Compressible
  cdesc%Rho_T0_S0                = EOS%Rho_T0_S0
  cdesc%dRho_dT                  = EOS%dRho_dT
  cdesc%dRho_dS                  = EOS%dRho_dS
  cdesc%dRho_dp                  = EOS%dRho_dp
  cdesc%TFr_S0_P0                = EOS%TFr_S0_P0
  cdesc%dTFr_dS                  = EOS%dTFr_dS
  cdesc%dTFr_dp                  = EOS%dTFr_dp
  cdesc%use_conT_absS            = EOS%use_conT_absS
  cdesc%TFreeze_S_is_pracS       = EOS%TFreeze_S_is_pracS
  cdesc%TFreeze_T_is_potT        = EOS%TFreeze_T_is_potT
  cdesc%use_Wright_2nd_deriv_bug = EOS%use_Wright_2nd_deriv_bug
  cdesc%m_to_Z                   = EOS%m_to_Z
  cdesc%kg_m3_to_R               = EOS%kg_m3_to_R
  cdesc%R_to_kg_m3               = EOS%R_to_kg_m3
  cdesc%RL2_T2_to_Pa             = EOS%RL2_T2_to_Pa
  cdesc%L_T_to_m_s               = EOS%L_T_to_m_s
  cdesc%degC_to_C                = EOS%degC_to_C
  cdesc%C_to_degC                = EOS%C_to_degC
  cdesc%ppt_to_S                 = EOS%ppt_to_S
  cdesc%S_to_ppt                 = EOS%S_to_ppt

  cdesc%lin_Rho_T0_S0 = 0.0
  cdesc%lin_dRho_dT   = 0.0
  cdesc%lin_dRho_dS   = 0.0
  cdesc%lin_dRho_dp   = 0.0
  cdesc%Wright_three  = 0.0
  if (allocated(EOS%type)) then
    select type (t => EOS%type)
      type is (linear_EOS)
        cdesc%lin_Rho_T0_S0 = t%Rho_T0_S0
        cdesc%lin_dRho_dT   = t%dRho_dT
        cdesc%lin_dRho_dS   = t%dRho_dS
        cdesc%lin_dRho_dp   = t%dRho_dp
      type is (buggy_Wright_EOS)
        cdesc%Wright_three  = t%three
    end select
  endif
end function EOS_to_c

!> Records the members of an EOS_type in a capture file, with names starting with prefix: every
!! component but the polymorphic type, then the form constants that EOS_to_c copies from it.
subroutine record_EOS(rec, prefix, EOS)
  type(io_recorder), intent(inout) :: rec    !< The capture file being written
  character(len=*),  intent(in)    :: prefix !< The start of each record name
  type(EOS_type),    intent(in)    :: EOS    !< The equation of state to record
  ! Local variables
  type(EOS_C) :: cdesc ! The bind(C) mirror of EOS, for the form constants

  call rec%add(prefix//"_form_of_EOS", EOS%form_of_EOS)
  call rec%add(prefix//"_form_of_TFreeze", EOS%form_of_TFreeze)
  call rec%add(prefix//"_EOS_quadrature", EOS%EOS_quadrature)
  call rec%add(prefix//"_Compressible", EOS%Compressible)
  call rec%add(prefix//"_Rho_T0_S0", EOS%Rho_T0_S0)
  call rec%add(prefix//"_dRho_dT", EOS%dRho_dT)
  call rec%add(prefix//"_dRho_dS", EOS%dRho_dS)
  call rec%add(prefix//"_dRho_dp", EOS%dRho_dp)
  call rec%add(prefix//"_TFr_S0_P0", EOS%TFr_S0_P0)
  call rec%add(prefix//"_dTFr_dS", EOS%dTFr_dS)
  call rec%add(prefix//"_dTFr_dp", EOS%dTFr_dp)
  call rec%add(prefix//"_use_conT_absS", EOS%use_conT_absS)
  call rec%add(prefix//"_TFreeze_S_is_pracS", EOS%TFreeze_S_is_pracS)
  call rec%add(prefix//"_TFreeze_T_is_potT", EOS%TFreeze_T_is_potT)
  call rec%add(prefix//"_use_Wright_2nd_deriv_bug", EOS%use_Wright_2nd_deriv_bug)
  call rec%add(prefix//"_m_to_Z", EOS%m_to_Z)
  call rec%add(prefix//"_kg_m3_to_R", EOS%kg_m3_to_R)
  call rec%add(prefix//"_R_to_kg_m3", EOS%R_to_kg_m3)
  call rec%add(prefix//"_RL2_T2_to_Pa", EOS%RL2_T2_to_Pa)
  call rec%add(prefix//"_L_T_to_m_s", EOS%L_T_to_m_s)
  call rec%add(prefix//"_degC_to_C", EOS%degC_to_C)
  call rec%add(prefix//"_C_to_degC", EOS%C_to_degC)
  call rec%add(prefix//"_ppt_to_S", EOS%ppt_to_S)
  call rec%add(prefix//"_S_to_ppt", EOS%S_to_ppt)

  cdesc = EOS_to_c(EOS)
  call rec%add(prefix//"_lin_Rho_T0_S0", real(cdesc%lin_Rho_T0_S0))
  call rec%add(prefix//"_lin_dRho_dT", real(cdesc%lin_dRho_dT))
  call rec%add(prefix//"_lin_dRho_dS", real(cdesc%lin_dRho_dS))
  call rec%add(prefix//"_lin_dRho_dp", real(cdesc%lin_dRho_dp))
  call rec%add(prefix//"_Wright_three", real(cdesc%Wright_three))
end subroutine record_EOS

!> Runs analytic_int_density_dz_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the ANALYTIC_INT_DENSITY_DZ_MODE environment variable.
subroutine analytic_int_density_dz(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, EOS, dpa_a, &
                                   intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, MassWghtInterp, &
                                   Z_0p_a)
  type(Box_t),         intent(in)  :: bxH0 !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxU0 !< The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0 !< The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHface !< h-points on both sides of the u and v faces,
                                              !! [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
  type(RealArray_t),    intent(in)  :: T_a !< Potential temperature referenced to the surface [C ~> degC]
  type(RealArray_t),    intent(in)  :: S_a !< Salinity [S ~> ppt]
  type(RealArray_t),    intent(in)  :: e_a !< Height of interfaces [Z ~> m]
  real,                 intent(in)  :: rho_ref !< A mean density [R ~> kg m-3], that is
                                           !! subtracted out to reduce the magnitude of each of the
                                           !! integrals.
  real,                 intent(in)  :: rho_0 !< A density [R ~> kg m-3], that is used
                                           !! to calculate the pressure (as p~=-z*rho_0*G_e)
                                           !! used in the equation of state.
  real,                 intent(in)  :: G_e !< The Earth's gravitational acceleration
                                           !! [L2 Z-1 T-2 ~> m s-2]
  type(EOS_type),       intent(in)  :: EOS !< Equation of state structure
  type(RealArray_t),  intent(inout) :: dpa_a !< The change in the pressure anomaly
                                           !! across the layer [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: intz_dpa_a !< The integral through the thickness of the
                                           !! layer of the pressure anomaly relative to the
                                           !! anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
  type(RealArray_t),  intent(inout) :: intx_dpa_a !< The integral in x of the difference between
                                          !! the pressure anomaly at the top and bottom of the
                                          !! layer divided by the x grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),  intent(inout) :: inty_dpa_a !< The integral in y of the difference between
                                          !! the pressure anomaly at the top and bottom of the
                                          !! layer divided by the y grid spacing [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: bathyT_a !< The depth of the bathymetry [Z ~> m]
  type(RealArray_t),    intent(in)  :: SSH_a !< The sea surface height [Z ~> m]
  real,                 intent(in)  :: dz_neglect !< A miniscule thickness change [Z ~> m]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                                          !! mass weighting to interpolate T/S in integrals
  type(RealArray_t),    intent(in)  :: Z_0p_a !< The height at which the pressure is 0 [Z ~> m]

  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxU0_c, bxV0_c, bxHface_c
  type(RealArray_C)  :: T_c, S_c, e_c, dpa_c, intz_dpa_c, intx_dpa_c, inty_dpa_c, bathyT_c, SSH_c, Z_0p_c
  type(EOS_C)        :: EOS_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "analytic_int_density_dz"
  mode = getenv_mode("ANALYTIC_INT_DENSITY_DZ_MODE", default=TIMH_runFORTRAN)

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
        call record_EOS(rec, "_EOS", EOS)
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

      call analytic_int_density_dz_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, EOS, dpa_a, &
                                           intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, &
                                           MassWghtInterp, Z_0p_a)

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
      EOS_cdesc = EOS_to_c(EOS)
      dpa_c = dpa_a%to_c()
      intz_dpa_c = intz_dpa_a%to_c()
      intx_dpa_c = intx_dpa_a%to_c()
      inty_dpa_c = inty_dpa_a%to_c()
      bathyT_c = bathyT_a%to_c()
      SSH_c = SSH_a%to_c()
      Z_0p_c = Z_0p_a%to_c()
      call turbotmp_analytic_int_density_dz_bridge(bxH0_c, bxU0_c, bxV0_c, bxHface_c, T_c, S_c, e_c, rho_ref, rho_0, &
                                                   G_e, EOS_cdesc, dpa_c, intz_dpa_c, intx_dpa_c, inty_dpa_c, &
                                                   bathyT_c, SSH_c, dz_neglect, int(MassWghtInterp, c_int), Z_0p_c)
#endif

    case default
      call analytic_int_density_dz_fortran(bxH0, bxU0, bxV0, bxHface, T_a, S_a, e_a, rho_ref, rho_0, G_e, EOS, dpa_a, &
                                           intz_dpa_a, intx_dpa_a, inty_dpa_a, bathyT_a, SSH_a, dz_neglect, &
                                           MassWghtInterp, Z_0p_a)

  end select

end subroutine analytic_int_density_dz

!> Runs analytic_int_specific_vol_dp_fortran, a capture of its inputs and outputs, or the C++/AMReX bridge,
!! as selected by the ANALYTIC_INT_SPECIFIC_VOL_DP_MODE environment variable.
subroutine analytic_int_specific_vol_dp(bxH0, bxQ0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, alpha_ref, EOS, dza_a, &
                                        intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_tiny, &
                                        MassWghtInterp)
  type(Box_t),         intent(in)  :: bxH0 !< The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxQ0 !< The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxU0 !< The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
  type(Box_t),         intent(in)  :: bxV0 !< The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
  type(Box_t),         intent(in)  :: bxHdza !< h-points where dza is computed,
                                             !! [is-halo:ie+halo, js-halo:je+halo, ks:ke], extended to [Isq:Ieq+1] in i
                                             !! if intx_dza is computed and to [Jsq:Jeq+1] in j if inty_dza is computed
  type(RealArray_t),    intent(in)  :: T_a !< Potential temperature referenced to the surface [C ~> degC]
  type(RealArray_t),    intent(in)  :: S_a !< Salinity [S ~> ppt]
  type(RealArray_t),    intent(in)  :: p_a !< Interface pressures [R L2 T-2 ~> Pa].
  real,                 intent(in)  :: alpha_ref !< A mean specific volume that is subtracted out
                            !! to reduce the magnitude of each of the integrals [R-1 ~> m3 kg-1]
                            !! The calculation is mathematically identical with different values of
                            !! alpha_ref, but this reduces the effects of roundoff.
  type(EOS_type),       intent(in)  :: EOS !< Equation of state structure
  type(RealArray_t),    intent(inout) :: dza_a !< The change in the geopotential anomaly across
                            !! the layer [L2 T-2 ~> m2 s-2]
  type(RealArray_t),    intent(inout) :: intp_dza_a !< The integral in pressure through the layer of the
                            !! geopotential anomaly relative to the anomaly at the bottom of the
                            !! layer [R L4 T-4 ~> Pa m2 s-2]
  type(RealArray_t),    intent(inout) :: intx_dza_a !< The integral in x of the difference between the
                            !! geopotential anomaly at the top and bottom of the layer divided by
                            !! the x grid spacing [L2 T-2 ~> m2 s-2]
  type(RealArray_t),    intent(inout) :: inty_dza_a !< The integral in y of the difference between the
                            !! geopotential anomaly at the top and bottom of the layer divided by
                            !! the y grid spacing [L2 T-2 ~> m2 s-2]
  type(RealArray_t),    intent(in)  :: bathyP_a  !< The pressure at the bathymetry [R L2 T-2 ~> Pa]
  type(RealArray_t),    intent(in)  :: P_surf_a !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
  real,                 intent(in)  :: dP_tiny !< A miniscule pressure change with
                            !! the same units as p_t [R L2 T-2 ~> Pa]
  integer,              intent(in)  :: MassWghtInterp !< A flag indicating whether and how to use
                            !! mass weighting to interpolate T/S in integrals

  ! Local variables
  integer            :: mode, rc
  type(Box_C)        :: bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHdza_c
  type(RealArray_C)  :: T_c, S_c, p_c, dza_c, intp_dza_c, intx_dza_c, inty_dza_c, bathyP_c, P_surf_c
  type(EOS_C)        :: EOS_cdesc
  type(io_recorder)  :: rec
  logical            :: capture
  character(len=80)  :: kernel
  character(len=100) :: dir
  character(len=256) :: binFile, metaFile

  kernel = "analytic_int_specific_vol_dp"
  mode = getenv_mode("ANALYTIC_INT_SPECIFIC_VOL_DP_MODE", default=TIMH_runFORTRAN)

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
        call rec%add("_bxHdza", bxHdza)
        call rec%add("_T", T_a)
        call rec%add("_S", S_a)
        call rec%add("_p", p_a)
        call rec%add("_alpha_ref", alpha_ref)
        call record_EOS(rec, "_EOS", EOS)
        call rec%add("_dza_before", dza_a)
        call rec%add("_intp_dza_before", intp_dza_a)
        call rec%add("_intx_dza_before", intx_dza_a)
        call rec%add("_inty_dza_before", inty_dza_a)
        call rec%add("_bathyP", bathyP_a)
        call rec%add("_P_surf", P_surf_a)
        call rec%add("_dP_tiny", dP_tiny)
        call rec%add("_MassWghtInterp", MassWghtInterp)
      endif

      call analytic_int_specific_vol_dp_fortran(bxH0, bxQ0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, alpha_ref, EOS, dza_a, &
                                                intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_tiny, &
                                                MassWghtInterp)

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
      bxU0_c = bxU0%to_c()
      bxV0_c = bxV0%to_c()
      bxHdza_c = bxHdza%to_c()
      T_c = T_a%to_c()
      S_c = S_a%to_c()
      p_c = p_a%to_c()
      EOS_cdesc = EOS_to_c(EOS)
      dza_c = dza_a%to_c()
      intp_dza_c = intp_dza_a%to_c()
      intx_dza_c = intx_dza_a%to_c()
      inty_dza_c = inty_dza_a%to_c()
      bathyP_c = bathyP_a%to_c()
      P_surf_c = P_surf_a%to_c()
      call turbotmp_analytic_int_specific_vol_dp_bridge(bxH0_c, bxQ0_c, bxU0_c, bxV0_c, bxHdza_c, T_c, S_c, p_c, &
                                                        alpha_ref, EOS_cdesc, dza_c, intp_dza_c, intx_dza_c, &
                                                        inty_dza_c, bathyP_c, P_surf_c, dP_tiny, &
                                                        int(MassWghtInterp, c_int))
#endif

    case default
      call analytic_int_specific_vol_dp_fortran(bxH0, bxQ0, bxU0, bxV0, bxHdza, T_a, S_a, p_a, alpha_ref, EOS, dza_a, &
                                                intp_dza_a, intx_dza_a, inty_dza_a, bathyP_a, P_surf_a, dP_tiny, &
                                                MassWghtInterp)

  end select

end subroutine analytic_int_specific_vol_dp

end module MOM_EOS_containers
