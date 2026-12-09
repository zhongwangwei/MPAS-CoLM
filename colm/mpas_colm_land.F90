#include <define.h>

module mpas_colm_land

   use MOD_Precision, only: r8
   use MOD_SPMD_Task, only: spmd_init, spmd_exit, CoLM_stop, p_is_worker, p_np_glb
   use MOD_NetCDFSerial, only: ncio_initialize
   use MOD_Namelist, only: read_namelist, DEF_CASE_NAME, DEF_LC_YEAR, DEF_dir_landdata, &
      DEF_dir_restart, DEF_simulation_time, DEF_use_pft, DEF_use_pc, DEF_urban_run, &
      DEF_use_lulcc, DEF_use_bgc, DEF_use_irrigation, DEF_use_gridriverlakeflow, &
      DEF_use_forcing_downscaling, DEF_use_forcing_downscaling_simple, &
      DEF_use_ozonestress, DEF_use_ozonedata, DEF_use_satelliteemissivity, DEF_aerosol_readin, &
      DEF_use_snicar, DEF_file_snowoptics, DEF_file_snowaging, DEF_lai_monthly, &
      DEF_lai_change_yearly, DEF_forcing, DEF_output_2mwmo, DEF_optimize_baseflow
   use MOD_Opt_Baseflow, only: opt_baseflow_init, opt_baseflow_final
   use MOD_MT_Namelist, only: mt_read_namelist, mt_any_enabled
   use MOD_MT_Runtime, only: mt_runtime_land_init, mt_runtime_land_final, mt_runtime_registry_final
   use MOD_Block, only: gblock
   use MOD_Pixel, only: pixel
   use MOD_Mesh, only: mesh, numelm, mesh_free_mem
   use MOD_Utils, only: areaquad
   use MOD_SrfdataRestart, only: mesh_load_from_file, pixelset_load_from_file
   use MOD_LandElm, only: landelm
   use MOD_LandPatch, only: landpatch, numpatch
   use MOD_LandPFT, only: landpft, numpft, map_patch_to_pft
   use MOD_LandUrban, only: landurban, numurban, map_patch_to_urban
   use MOD_ElmVector, only: elm_vector_init
   use MOD_Const_LC, only: init_lc_const
   use MOD_Const_PFT, only: init_pft_const
   use MOD_Vars_Global, only: init_globalvars
   use MOD_Vars_TimeInvariants, only: allocate_timeinvariants, read_timeinvariants, &
      deallocate_timeinvariants, patchmask, patchclass
   use MOD_Vars_TimeVariables, only: allocate_timevariables, read_timevariables, &
      write_timevariables, deallocate_timevariables
   use MOD_Vars_1DForcing, only: allocate_1d_forcing, deallocate_1d_forcing, forc_aerdep
   use MOD_Vars_1DFluxes, only: allocate_1d_fluxes, deallocate_1d_fluxes
   use MOD_Forcing, only: forcmask_pch
   use MOD_TimeManager, only: initimetype, julian2monthday
   use MOD_LAIReadin, only: lai_readin
   use MOD_Urban_LAIReadin, only: urbanlai_readin
   use MOD_SnowSnicar, only: snowoptics_init, snowage_init
   use MOD_UserSpecifiedForcing, only: HEIGHT_mode

   implicit none
   private

   public :: colm_land_init, colm_land_prepare_step, colm_land_restart, colm_land_finalize
   integer, allocatable, public :: colm_patch_cell(:)
   real(r8), allocatable, public :: colm_patch_area(:) ! km^2
   integer :: previous_date(3)

contains

   subroutine colm_land_init(namelist_path, comm, date)
      character(len=*), intent(in) :: namelist_path
      integer, intent(in) :: comm, date(3)
      integer :: month, mday, patch, element, ipixel, ilat, ilon

      call spmd_init(comm)
#ifndef FLAT_SPMD
      if (p_np_glb < 3) call CoLM_stop('MPAS-CoLM requires at least three ranks for grouped CoLM I/O.')
#else
      if (p_np_glb < 1) call CoLM_stop('MPAS-CoLM requires at least one rank for flat CoLM SPMD.')
#endif
      call ncio_initialize()
      call read_namelist(namelist_path)
      call mt_read_namelist(namelist_path)
      if (.not. DEF_simulation_time%greenwich) call CoLM_stop('MPAS-CoLM requires a UTC calendar.')
      if (DEF_use_lulcc .or. DEF_use_bgc .or. DEF_use_irrigation .or. DEF_use_gridriverlakeflow .or. &
          DEF_use_forcing_downscaling .or. DEF_use_forcing_downscaling_simple .or. mt_any_enabled()) then
         call CoLM_stop('MPAS-CoLM requires LULCC, BGC, irrigation, routing, downscaling and material transport off.')
      end if
      if (DEF_use_ozonestress .or. DEF_use_ozonedata .or. DEF_use_satelliteemissivity .or. DEF_aerosol_readin) then
         call CoLM_stop('MPAS-CoLM requires ozone, satellite emissivity and aerosol deposition inputs off.')
      end if
      if (DEF_output_2mwmo) call CoLM_stop('MPAS-CoLM does not support CoLM virtual WMO patches.')
      if (DEF_optimize_baseflow) call CoLM_stop('MPAS-CoLM requires offline baseflow optimization off.')

      call initimetype(.true.)
      call init_globalvars()
      call init_lc_const()
      call init_pft_const()

      call pixel%load_from_file(DEF_dir_landdata)
      call gblock%load_from_file(DEF_dir_landdata)
      call mesh_load_from_file(DEF_dir_landdata, DEF_LC_YEAR)
      call pixelset_load_from_file(DEF_dir_landdata, 'landelm', landelm, numelm, DEF_LC_YEAR)
      call pixelset_load_from_file(DEF_dir_landdata, 'landpatch', landpatch, numpatch, DEF_LC_YEAR)
      if (DEF_use_pft .or. DEF_use_pc) then
         call pixelset_load_from_file(DEF_dir_landdata, 'landpft', landpft, numpft, DEF_LC_YEAR)
         call map_patch_to_pft()
      end if
      if (DEF_urban_run) then
         call pixelset_load_from_file(DEF_dir_landdata, 'landurban', landurban, numurban, DEF_LC_YEAR)
         call map_patch_to_urban()
      end if
#ifdef UNSTRUCTURED
      call elm_vector_init()
#endif
      if (.not. p_is_worker) numpatch = 0

      call allocate_timeinvariants()
      call read_timeinvariants(DEF_LC_YEAR, DEF_CASE_NAME, DEF_dir_restart)
      call allocate_timevariables()
      call read_timevariables(date, DEF_LC_YEAR, DEF_CASE_NAME, DEF_dir_restart)
      call opt_baseflow_init()
      call julian2monthday(date(1), date(2), month, mday)
      call mt_runtime_land_init(month, DEF_LC_YEAR, date, DEF_CASE_NAME, DEF_dir_restart, DEF_dir_landdata)
      if (DEF_use_snicar) then
         call snowoptics_init(DEF_file_snowoptics)
         call snowage_init(DEF_file_snowaging)
      end if

      DEF_forcing%has_missing_value = .true.
      HEIGHT_mode = 'absolute'
      call allocate_1d_forcing()
      call allocate_1d_fluxes()
      if (allocated(forc_aerdep)) forc_aerdep = 0._r8
      allocate(forcmask_pch(numpatch), source=.false.)
      allocate(colm_patch_cell(numpatch), source=0)
      allocate(colm_patch_area(numpatch), source=0._r8)

      do patch = 1, numpatch
         if (.not. patchmask(patch) .or. patchclass(patch) == 0 .or. landpatch%ipxstt(patch) < 1) cycle
         if (landpatch%eindex(patch) < 1 .or. landpatch%eindex(patch) > huge(0)) &
            call CoLM_stop('CoLM element index is outside the range of MPAS cell IDs.')
         colm_patch_cell(patch) = int(landpatch%eindex(patch))
         element = landpatch%ielm(patch)
         do ipixel = landpatch%ipxstt(patch), landpatch%ipxend(patch)
            ilat = mesh(element)%ilat(ipixel)
            ilon = mesh(element)%ilon(ipixel)
            colm_patch_area(patch) = colm_patch_area(patch) + &
               areaquad(pixel%lat_s(ilat), pixel%lat_n(ilat), pixel%lon_w(ilon), pixel%lon_e(ilon))
         end do
         if (landpatch%has_shared) colm_patch_area(patch) = colm_patch_area(patch) * landpatch%pctshared(patch)
         if (colm_patch_area(patch) <= 0._r8) call CoLM_stop('CoLM patch has no positive area.')
      end do
      previous_date = date
   end subroutine colm_land_init

   subroutine colm_land_prepare_step(date, update_lai)
      integer, intent(in) :: date(3)
      logical, intent(out) :: update_lai
#ifndef DYN_PHENOLOGY
      integer :: period, previous_period, mday, lai_year, previous_lai_year
#endif

      update_lai = any(date(1:2) /= previous_date(1:2))
#ifndef DYN_PHENOLOGY
      lai_year = DEF_LC_YEAR
      previous_lai_year = DEF_LC_YEAR
      if (DEF_lai_change_yearly) then
         lai_year = date(1)
         previous_lai_year = previous_date(1)
      end if
      if (DEF_lai_monthly) then
         call julian2monthday(date(1), date(2), period, mday)
         call julian2monthday(previous_date(1), previous_date(2), previous_period, mday)
      else
         period = ((date(2) - 1) / 8) * 8 + 1
         previous_period = ((previous_date(2) - 1) / 8) * 8 + 1
         lai_year = date(1)
         previous_lai_year = previous_date(1)
      end if
      update_lai = period /= previous_period .or. lai_year /= previous_lai_year
      if (update_lai) then
         call lai_readin(lai_year, period, DEF_dir_landdata)
         if (DEF_urban_run .and. DEF_lai_monthly) call urbanlai_readin(lai_year, period, DEF_dir_landdata)
      end if
#endif
      previous_date = date
   end subroutine colm_land_prepare_step

   subroutine colm_land_restart(date)
      integer, intent(in) :: date(3)
#ifndef DYN_PHENOLOGY
      logical :: update_lai

      ! At a period boundary, save the satellite vegetation data used on resume.
      call colm_land_prepare_step(date, update_lai)
#endif
      call write_timevariables(date, DEF_LC_YEAR, DEF_CASE_NAME, DEF_dir_restart)
   end subroutine colm_land_restart

   subroutine colm_land_finalize()
      call mt_runtime_land_final()
      call deallocate_timeinvariants()
      call deallocate_timevariables()
      call deallocate_1d_forcing()
      call deallocate_1d_fluxes()
      call mesh_free_mem()
      call opt_baseflow_final()
      call mt_runtime_registry_final()
      deallocate(forcmask_pch, colm_patch_cell, colm_patch_area)
      call spmd_exit()
   end subroutine colm_land_finalize

end module mpas_colm_land
