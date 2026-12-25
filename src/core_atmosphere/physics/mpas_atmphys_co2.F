!=================================================================================================================
 module mpas_atmphys_co2
!=================================================================================================================
 use mpas_kind_types, only: RKIND, StrKIND
 use mpas_derived_types, only: mpas_pool_type
 use mpas_pool_routines, only: mpas_pool_get_config
 use mpas_atmphys_utilities, only: physics_error_fatal
 use mpas_log, only: mpas_log_write
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

 implicit none
 private
 public:: physics_co2_validate, physics_co2_vmr

 integer, parameter:: CO2_YR_MIN  = 1850
 integer, parameter:: CO2_YR_HIST = 2022
 integer, parameter:: CO2_YR_MAX  = 2100

 ! Annual global-mean atmospheric CO2 (ppmv) derived from CoLM MOD_MonthlyinSituCO2MaunaLoa
 ! (ISIMIP3b historical 1850-1957, Mauna Loa 1958-2022, CMIP6 SSPs 2023-2100 column 1).
 real(kind=RKIND), parameter :: co2_hist_ppm(173) = (/ &
     284.73_RKIND,  284.88_RKIND,  285.00_RKIND,  285.13_RKIND,  285.28_RKIND,  285.43_RKIND,  285.58_RKIND,  285.73_RKIND, &
     285.90_RKIND,  286.08_RKIND,  286.23_RKIND,  286.38_RKIND,  286.50_RKIND,  286.63_RKIND,  286.78_RKIND,  286.90_RKIND, &
     287.00_RKIND,  287.10_RKIND,  287.23_RKIND,  287.38_RKIND,  287.53_RKIND,  287.70_RKIND,  287.90_RKIND,  288.13_RKIND, &
     288.40_RKIND,  288.70_RKIND,  289.03_RKIND,  289.40_RKIND,  289.80_RKIND,  290.23_RKIND,  290.70_RKIND,  291.20_RKIND, &
     291.68_RKIND,  292.13_RKIND,  292.58_RKIND,  292.98_RKIND,  293.30_RKIND,  293.58_RKIND,  293.80_RKIND,  294.00_RKIND, &
     294.18_RKIND,  294.33_RKIND,  294.48_RKIND,  294.60_RKIND,  294.70_RKIND,  294.80_RKIND,  294.90_RKIND,  295.03_RKIND, &
     295.23_RKIND,  295.50_RKIND,  295.80_RKIND,  296.13_RKIND,  296.48_RKIND,  296.83_RKIND,  297.20_RKIND,  297.63_RKIND, &
     298.08_RKIND,  298.50_RKIND,  298.90_RKIND,  299.30_RKIND,  299.70_RKIND,  300.08_RKIND,  300.43_RKIND,  300.78_RKIND, &
     301.10_RKIND,  301.40_RKIND,  301.73_RKIND,  302.08_RKIND,  302.40_RKIND,  302.70_RKIND,  303.03_RKIND,  303.40_RKIND, &
     303.78_RKIND,  304.13_RKIND,  304.53_RKIND,  304.98_RKIND,  305.40_RKIND,  305.83_RKIND,  306.30_RKIND,  306.78_RKIND, &
     307.23_RKIND,  307.70_RKIND,  308.18_RKIND,  308.60_RKIND,  309.00_RKIND,  309.40_RKIND,  309.75_RKIND,  310.00_RKIND, &
     310.18_RKIND,  310.30_RKIND,  310.38_RKIND,  310.38_RKIND,  310.30_RKIND,  310.20_RKIND,  310.13_RKIND,  310.10_RKIND, &
     310.13_RKIND,  310.20_RKIND,  310.33_RKIND,  310.50_RKIND,  310.75_RKIND,  311.10_RKIND,  311.50_RKIND,  311.93_RKIND, &
     312.43_RKIND,  313.00_RKIND,  313.60_RKIND,  314.23_RKIND,  315.17_RKIND,  315.98_RKIND,  316.91_RKIND,  317.64_RKIND, &
     318.45_RKIND,  318.99_RKIND,  319.62_RKIND,  320.04_RKIND,  321.37_RKIND,  322.18_RKIND,  323.05_RKIND,  324.62_RKIND, &
     325.68_RKIND,  326.32_RKIND,  327.46_RKIND,  329.68_RKIND,  330.25_RKIND,  331.16_RKIND,  332.16_RKIND,  333.91_RKIND, &
     335.51_RKIND,  336.86_RKIND,  338.70_RKIND,  339.95_RKIND,  341.15_RKIND,  342.80_RKIND,  344.50_RKIND,  345.89_RKIND, &
     347.13_RKIND,  348.86_RKIND,  351.24_RKIND,  352.71_RKIND,  353.99_RKIND,  355.39_RKIND,  356.17_RKIND,  356.85_RKIND, &
     358.71_RKIND,  360.73_RKIND,  362.51_RKIND,  363.65_RKIND,  366.52_RKIND,  368.21_RKIND,  369.38_RKIND,  370.94_RKIND, &
     373.02_RKIND,  375.57_RKIND,  377.31_RKIND,  379.57_RKIND,  381.77_RKIND,  383.56_RKIND,  385.42_RKIND,  387.34_RKIND, &
     389.91_RKIND,  391.69_RKIND,  393.95_RKIND,  396.65_RKIND,  398.71_RKIND,  400.87_RKIND,  404.21_RKIND,  406.52_RKIND, &
     408.53_RKIND,  411.43_RKIND,  413.95_RKIND,  416.11_RKIND,  418.48_RKIND /)

 real(kind=RKIND), parameter :: co2_ssp126_ppm(78) = (/ &
     422.50_RKIND,  425.12_RKIND,  427.67_RKIND,  430.17_RKIND,  432.60_RKIND,  434.97_RKIND,  437.29_RKIND,  439.56_RKIND, &
     441.78_RKIND,  443.93_RKIND,  445.99_RKIND,  447.97_RKIND,  449.87_RKIND,  451.68_RKIND,  453.43_RKIND,  455.09_RKIND, &
     456.68_RKIND,  458.20_RKIND,  459.65_RKIND,  461.02_RKIND,  462.31_RKIND,  463.54_RKIND,  464.68_RKIND,  465.75_RKIND, &
     466.75_RKIND,  467.68_RKIND,  468.53_RKIND,  469.31_RKIND,  470.02_RKIND,  470.66_RKIND,  471.25_RKIND,  471.78_RKIND, &
     472.25_RKIND,  472.66_RKIND,  473.02_RKIND,  473.32_RKIND,  473.56_RKIND,  473.75_RKIND,  473.88_RKIND,  473.96_RKIND, &
     474.00_RKIND,  474.00_RKIND,  473.96_RKIND,  473.87_RKIND,  473.75_RKIND,  473.58_RKIND,  473.36_RKIND,  473.11_RKIND, &
     472.81_RKIND,  472.46_RKIND,  472.04_RKIND,  471.56_RKIND,  471.02_RKIND,  470.41_RKIND,  469.75_RKIND,  469.02_RKIND, &
     468.24_RKIND,  467.39_RKIND,  466.48_RKIND,  465.54_RKIND,  464.56_RKIND,  463.56_RKIND,  462.53_RKIND,  461.47_RKIND, &
     460.38_RKIND,  459.26_RKIND,  458.10_RKIND,  456.92_RKIND,  455.71_RKIND,  454.50_RKIND,  453.32_RKIND,  452.16_RKIND, &
     451.02_RKIND,  449.91_RKIND,  448.81_RKIND,  447.73_RKIND,  446.67_RKIND,  445.62_RKIND /)

 real(kind=RKIND), parameter :: co2_ssp245_ppm(78) = (/ &
     423.12_RKIND,  426.07_RKIND,  429.03_RKIND,  432.01_RKIND,  435.01_RKIND,  438.03_RKIND,  441.08_RKIND,  444.14_RKIND, &
     447.23_RKIND,  450.33_RKIND,  453.43_RKIND,  456.54_RKIND,  459.65_RKIND,  462.77_RKIND,  465.90_RKIND,  469.03_RKIND, &
     472.18_RKIND,  475.34_RKIND,  478.50_RKIND,  481.67_RKIND,  484.84_RKIND,  488.00_RKIND,  491.15_RKIND,  494.30_RKIND, &
     497.45_RKIND,  500.59_RKIND,  503.73_RKIND,  506.87_RKIND,  510.01_RKIND,  513.14_RKIND,  516.23_RKIND,  519.29_RKIND, &
     522.33_RKIND,  525.33_RKIND,  528.31_RKIND,  531.26_RKIND,  534.19_RKIND,  537.08_RKIND,  539.96_RKIND,  542.79_RKIND, &
     545.59_RKIND,  548.33_RKIND,  551.04_RKIND,  553.70_RKIND,  556.32_RKIND,  558.89_RKIND,  561.43_RKIND,  563.92_RKIND, &
     566.38_RKIND,  568.77_RKIND,  571.08_RKIND,  573.31_RKIND,  575.47_RKIND,  577.54_RKIND,  579.54_RKIND,  581.46_RKIND, &
     583.30_RKIND,  585.07_RKIND,  586.77_RKIND,  588.38_RKIND,  589.89_RKIND,  591.30_RKIND,  592.61_RKIND,  593.82_RKIND, &
     594.94_RKIND,  595.97_RKIND,  596.90_RKIND,  597.73_RKIND,  598.48_RKIND,  599.15_RKIND,  599.78_RKIND,  600.35_RKIND, &
     600.89_RKIND,  601.37_RKIND,  601.80_RKIND,  602.18_RKIND,  602.51_RKIND,  602.78_RKIND /)

 real(kind=RKIND), parameter :: co2_ssp370_ppm(78) = (/ &
     425.28_RKIND,  428.78_RKIND,  432.35_RKIND,  435.97_RKIND,  439.67_RKIND,  443.43_RKIND,  447.26_RKIND,  451.16_RKIND, &
     455.14_RKIND,  459.17_RKIND,  463.24_RKIND,  467.36_RKIND,  471.54_RKIND,  475.76_RKIND,  480.04_RKIND,  484.38_RKIND, &
     488.77_RKIND,  493.22_RKIND,  497.73_RKIND,  502.29_RKIND,  506.90_RKIND,  511.56_RKIND,  516.26_RKIND,  521.02_RKIND, &
     525.83_RKIND,  530.69_RKIND,  535.61_RKIND,  540.58_RKIND,  545.61_RKIND,  550.69_RKIND,  555.82_RKIND,  561.00_RKIND, &
     566.24_RKIND,  571.53_RKIND,  576.87_RKIND,  582.27_RKIND,  587.72_RKIND,  593.23_RKIND,  598.80_RKIND,  604.42_RKIND, &
     610.11_RKIND,  615.85_RKIND,  621.65_RKIND,  627.50_RKIND,  633.42_RKIND,  639.40_RKIND,  645.44_RKIND,  651.54_RKIND, &
     657.71_RKIND,  663.93_RKIND,  670.22_RKIND,  676.57_RKIND,  682.98_RKIND,  689.46_RKIND,  696.00_RKIND,  702.61_RKIND, &
     709.27_RKIND,  716.01_RKIND,  722.81_RKIND,  729.68_RKIND,  736.63_RKIND,  743.66_RKIND,  750.76_RKIND,  757.95_RKIND, &
     765.22_RKIND,  772.56_RKIND,  779.98_RKIND,  787.49_RKIND,  795.07_RKIND,  802.74_RKIND,  810.49_RKIND,  818.33_RKIND, &
     826.25_RKIND,  834.27_RKIND,  842.37_RKIND,  850.55_RKIND,  858.83_RKIND,  867.19_RKIND /)

 real(kind=RKIND), parameter :: co2_ssp585_ppm(78) = (/ &
     424.72_RKIND,  428.22_RKIND,  431.83_RKIND,  435.55_RKIND,  439.38_RKIND,  443.31_RKIND,  447.36_RKIND,  451.51_RKIND, &
     455.78_RKIND,  460.16_RKIND,  464.68_RKIND,  469.33_RKIND,  474.11_RKIND,  479.02_RKIND,  484.07_RKIND,  489.25_RKIND, &
     494.57_RKIND,  500.02_RKIND,  505.61_RKIND,  511.34_RKIND,  517.23_RKIND,  523.27_RKIND,  529.46_RKIND,  535.81_RKIND, &
     542.31_RKIND,  548.98_RKIND,  555.80_RKIND,  562.78_RKIND,  569.93_RKIND,  577.26_RKIND,  584.78_RKIND,  592.51_RKIND, &
     600.43_RKIND,  608.55_RKIND,  616.87_RKIND,  625.39_RKIND,  634.11_RKIND,  643.04_RKIND,  652.17_RKIND,  661.51_RKIND, &
     671.04_RKIND,  680.79_RKIND,  690.74_RKIND,  700.90_RKIND,  711.27_RKIND,  721.85_RKIND,  732.65_RKIND,  743.66_RKIND, &
     754.89_RKIND,  766.32_RKIND,  777.93_RKIND,  789.72_RKIND,  801.69_RKIND,  813.85_RKIND,  826.19_RKIND,  838.73_RKIND, &
     851.45_RKIND,  864.37_RKIND,  877.48_RKIND,  890.71_RKIND,  903.98_RKIND,  917.30_RKIND,  930.67_RKIND,  944.09_RKIND, &
     957.57_RKIND,  971.10_RKIND,  984.68_RKIND,  998.32_RKIND, 1012.02_RKIND, 1025.74_RKIND, 1039.45_RKIND, 1053.15_RKIND, &
    1066.85_RKIND, 1080.53_RKIND, 1094.21_RKIND, 1107.89_RKIND, 1121.55_RKIND, 1135.21_RKIND /)

 contains

!=================================================================================================================
 pure subroutine to_lower_str(str_in, str_out)
 character(len=*), intent(in) :: str_in
 character(len=*), intent(out):: str_out
 integer:: i, c

 str_out = ' '
 do i = 1, min(len_trim(str_in), len(str_out))
    c = iachar(str_in(i:i))
    if (c >= iachar('A') .and. c <= iachar('Z')) then
       str_out(i:i) = achar(c + 32)
    else
       str_out(i:i) = str_in(i:i)
    endif
 enddo
 end subroutine to_lower_str

!=================================================================================================================
 pure real(kind=RKIND) function lookup_annual_ppm(scenario, yr) result(ppm)
 character(len=*), intent(in):: scenario
 integer, intent(in):: yr
 integer:: y

 y = max(CO2_YR_MIN, min(CO2_YR_MAX, yr))
 if (y <= CO2_YR_HIST) then
    ppm = co2_hist_ppm(y - CO2_YR_MIN + 1)
    return
 endif

 select case (trim(scenario))
    case ('historical')
       ppm = co2_hist_ppm(CO2_YR_HIST - CO2_YR_MIN + 1)
    case ('ssp126')
       ppm = co2_ssp126_ppm(y - CO2_YR_HIST)
    case ('ssp245')
       ppm = co2_ssp245_ppm(y - CO2_YR_HIST)
    case ('ssp370')
       ppm = co2_ssp370_ppm(y - CO2_YR_HIST)
    case ('ssp585')
       ppm = co2_ssp585_ppm(y - CO2_YR_HIST)
    case default
       ppm = co2_hist_ppm(CO2_YR_HIST - CO2_YR_MIN + 1)
 end select
 end function lookup_annual_ppm

!=================================================================================================================
 subroutine physics_co2_validate(configs)
 type(mpas_pool_type), intent(in):: configs
 character(len=StrKIND), pointer:: co2_scenario
 character(len=StrKIND):: scen
 real(kind=RKIND), pointer:: co2_fixed

 call mpas_pool_get_config(configs, 'config_co2_scenario', co2_scenario)
 call mpas_pool_get_config(configs, 'config_colm_co2', co2_fixed)
 call to_lower_str(adjustl(co2_scenario), scen)

 select case (trim(scen))
    case ('fixed')
       if (.not. ieee_is_finite(co2_fixed) .or. co2_fixed <= 0._RKIND .or. co2_fixed >= 1._RKIND) then
          call physics_error_fatal('config_colm_co2 must be a positive mole fraction below one')
       endif
       call mpas_log_write('Shared atmosphere/land CO2 scenario: fixed ($r ppmv)', &
                           realArgs=(/co2_fixed*1.e6_RKIND/), masterOnly=.true.)
    case ('historical', 'ssp126', 'ssp245', 'ssp370', 'ssp585')
       call mpas_log_write('Shared atmosphere/land CO2 scenario: ' // trim(scen), masterOnly=.true.)
    case default
       call physics_error_fatal('Unknown config_co2_scenario: ' // trim(co2_scenario) // &
          ' (expected fixed, historical, ssp126, ssp245, ssp370, or ssp585)')
 end select
 end subroutine physics_co2_validate

!=================================================================================================================
 subroutine physics_co2_vmr(configs, curr_year, curr_month, co2vmr)
! Thread-safe shared CO2 volume mixing ratio (mol mol^-1) for RRTMG SW/LW and CoLM.
 type(mpas_pool_type), intent(in):: configs
 integer, intent(in):: curr_year, curr_month
 real(kind=RKIND), intent(out):: co2vmr

 character(len=StrKIND), pointer:: co2_scenario
 character(len=StrKIND):: scen
 real(kind=RKIND), pointer:: co2_fixed
 real(kind=RKIND):: ppm, p0, p1, w
 integer:: m, y0, y1

 call mpas_pool_get_config(configs, 'config_co2_scenario', co2_scenario)
 call to_lower_str(adjustl(co2_scenario), scen)

 if (trim(scen) == 'fixed') then
    call mpas_pool_get_config(configs, 'config_colm_co2', co2_fixed)
    co2vmr = co2_fixed
    return
 endif

 m = max(1, min(12, curr_month))
 ! Smooth linear interpolation between mid-year (month 6.5) annual values.
 if (m <= 6) then
    y0 = curr_year - 1
    y1 = curr_year
    w  = (real(m - 1, RKIND) + 6.5_RKIND) / 12._RKIND
 else
    y0 = curr_year
    y1 = curr_year + 1
    w  = (real(m - 7, RKIND) + 0.5_RKIND) / 12._RKIND
 endif
 p0 = lookup_annual_ppm(scen, y0)
 p1 = lookup_annual_ppm(scen, y1)
 ppm = (1._RKIND - w) * p0 + w * p1
 co2vmr = ppm * 1.e-6_RKIND
 end subroutine physics_co2_vmr

!=================================================================================================================
 end module mpas_atmphys_co2
!=================================================================================================================
