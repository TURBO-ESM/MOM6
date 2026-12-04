! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
!!SKILLS: 0.4.0

!> The C-interoperable mirror of the equation of state structure (EOS_type) that the bridges to the
!! C++ kernels pass, with its converter and capture helper, kept beside MOM_EOS.
module MOM_EOS_containers

use iso_c_binding,    only : c_int, c_bool, c_double
use MOM_EOS,          only : EOS_type
use MOM_EOS_linear,   only : linear_EOS
use MOM_EOS_Wright,   only : buggy_Wright_EOS
use turbotmp_helperF, only : io_recorder

implicit none ; private

public EOS_C, EOS_to_c, record_EOS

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

end module MOM_EOS_containers
