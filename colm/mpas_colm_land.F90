#include <define.h>

module mpas_colm_land

   use mpi
   use MOD_Precision, only: r8
   use MOD_SPMD_Task, only: spmd_init, spmd_exit, CoLM_stop, p_is_worker, p_np_glb, p_comm_glb
   use MOD_NetCDFSerial, only: ncio_initialize
   use MOD_Namelist, only: read_namelist, DEF_CASE_NAME, DEF_LC_YEAR, DEF_dir_landdata, &
      DEF_dir_restart, DEF_dir_history, DEF_simulation_time, DEF_use_pft, DEF_use_pc, DEF_urban_run, &
      DEF_use_lulcc, DEF_use_bgc, DEF_use_irrigation, DEF_use_gridriverlakeflow, DEF_Reservoir_Method, &
      DEF_HIST_FREQ, DEF_HIST_groupby, &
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
   use MOD_TimeManager, only: initimetype, julian2monthday, isendofhour, isendofday, isendofmonth, isendofyear
   use MOD_LAIReadin, only: lai_readin
   use MOD_Urban_LAIReadin, only: urbanlai_readin
   use MOD_SnowSnicar, only: snowoptics_init, snowage_init
   use MOD_Aerosol, only: AerosolDepInit, AerosolDepReadin
   use MOD_UserSpecifiedForcing, only: HEIGHT_mode
#ifdef GridRiverLakeFlow
   use MOD_Grid_RiverLakeNetwork, only: build_riverlake_network
   use MOD_Grid_Reservoir, only: reservoir_init
   use MOD_Grid_RiverLakeHist, only: hist_grid_riverlake_init, hist_grid_riverlake_out, &
      hist_grid_riverlake_final, flush_acc_fluxes_riverlake
   use MOD_Grid_RiverLakeHistState, only: acctime_ucat
   use MOD_HistAccRestart, only: read_river_hist_acc_restart, write_river_hist_acc_restart
   use MOD_Grid_RiverLakeFlow, only: grid_riverlake_flow_init, allocate_flood_patch, &
      grid_riverlake_flow_final, flood_depth_patch, flood_fraction_patch, &
      flood_evap_patch, flood_infil_patch
#endif
   use mpas_colm_map, only: colm_map_init, colm_map_forward, colm_map_finalize, &
      colm_n_ucell, colm_patch_ucell

   implicit none
   private

   public :: colm_land_init, colm_land_prepare_step, colm_land_river_history, &
      colm_land_restart, colm_land_finalize
   integer, allocatable, public :: colm_patch_cell(:)
   real(r8), allocatable, public :: colm_patch_area(:) ! km^2
   integer :: previous_date(3)
   character(len=256) :: river_hist_file_last = ''

contains

   subroutine colm_land_init(namelist_path, comm, date, ids, land)
      character(len=*), intent(in) :: namelist_path
      integer, intent(in) :: comm, date(3), ids(:)
      logical, intent(in) :: land(:)
      integer :: month, mday, patch, element, ipixel, ilat, ilon, i, u
      real(r8), allocatable :: land_flag(:,:), u_land(:,:)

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
      if (DEF_use_lulcc .or. DEF_use_bgc .or. DEF_use_irrigation .or. &
          DEF_use_forcing_downscaling .or. DEF_use_forcing_downscaling_simple .or. mt_any_enabled()) then
         call CoLM_stop('MPAS-CoLM requires LULCC, BGC, irrigation, downscaling and material transport off.')
      end if
#ifndef GridRiverLakeFlow
      if (DEF_use_gridriverlakeflow) &
         call CoLM_stop('MPAS-CoLM: DEF_USE_GridRiverLakeFlow = .true. requires #define GridRiverLakeFlow.')
#endif
      if (DEF_use_ozonestress .or. DEF_use_ozonedata .or. DEF_use_satelliteemissivity) then
         call CoLM_stop('MPAS-CoLM requires ozone and satellite emissivity inputs off.')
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
#ifdef GridRiverLakeFlow
      if (DEF_use_gridriverlakeflow) then
         call build_riverlake_network()
         if (DEF_Reservoir_Method > 0) call reservoir_init()
      end if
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
      ! Coupled MPAS level-1 height (~25 m) is above the canopy displacement plane;
      ! 'absolute' causes tall trees (htop 17-35 m) to pierce level 1 (zldis -> 11 m,
      ! inflating ustar^2 5-10x and collapsing rah 8-15x).
      HEIGHT_mode = 'relative'
      call allocate_1d_forcing()
      call allocate_1d_fluxes()
      if (allocated(forc_aerdep)) forc_aerdep = 0._r8
      if (DEF_aerosol_readin) then
         call AerosolDepInit()
         call AerosolDepReadin(date)
      end if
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

      if (size(land) /= size(ids) .or. any(ids <= 0)) call CoLM_stop('MPAS-CoLM: invalid owned cell IDs')
      call colm_map_init(ids, colm_patch_cell)
      allocate(land_flag(1, size(ids)), u_land(1, colm_n_ucell))
      do i = 1, size(ids)
         if (land(i)) then
            land_flag(1, i) = 1._r8
         else
            land_flag(1, i) = 0._r8
         end if
      end do
      call colm_map_forward(1, land_flag, u_land)
      forcmask_pch = .false.
      do patch = 1, numpatch
         u = colm_patch_ucell(patch)
         if (u > 0) then
            if (u_land(1, u) > 0.5_r8) forcmask_pch(patch) = .true.
         end if
      end do
      deallocate(land_flag, u_land)

#ifdef GridRiverLakeFlow
      if (DEF_use_gridriverlakeflow) then
         call hist_grid_riverlake_init('UnitCat')
         call grid_riverlake_flow_init(date(1), .false.)
         call read_river_hist_acc_restart(date)
         river_hist_file_last = ''
      else
         call allocate_flood_patch()
      end if
#endif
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
      if (DEF_aerosol_readin) then
         call AerosolDepReadin(date)
      end if
      previous_date = date
   end subroutine colm_land_prepare_step

   subroutine colm_land_river_history(driver_date, dt)
      integer, intent(in) :: driver_date(3)
      real(r8), intent(in) :: dt
#ifdef GridRiverLakeFlow
      character(len=32) :: freq_upper, groupby_upper
      character(len=16) :: cdate
      character(len=256) :: file_hist
      integer :: month, mday, ierr
      logical :: lwrite, is_first, has_acc

      if (.not. DEF_use_gridriverlakeflow) return

      freq_upper = to_upper(trim(adjustl(DEF_HIST_FREQ)))
      select case (trim(freq_upper))
      case ('', 'NONE')
         call flush_acc_fluxes_riverlake()
         return
      case ('TIMESTEP')
         has_acc = .false.
         if (p_is_worker .and. allocated(acctime_ucat)) then
            has_acc = any(acctime_ucat > 0._r8)
         end if
         call MPI_Allreduce(MPI_IN_PLACE, has_acc, 1, MPI_LOGICAL, MPI_LOR, p_comm_glb, ierr)
         lwrite = has_acc
      case ('HOURLY')
         lwrite = isendofhour(driver_date, dt)
      case ('DAILY')
         lwrite = isendofday(driver_date, dt)
      case ('MONTHLY')
         lwrite = isendofmonth(driver_date, dt)
      case ('YEARLY')
         lwrite = isendofyear(driver_date, dt)
      case default
         call CoLM_stop('MPAS-CoLM: unsupported DEF_HIST_FREQ for GridRiverLakeFlow: ' // trim(DEF_HIST_FREQ))
      end select

      if (.not. lwrite) return

      call julian2monthday(driver_date(1), driver_date(2), month, mday)
      groupby_upper = to_upper(trim(adjustl(DEF_HIST_groupby)))
      select case (trim(groupby_upper))
      case ('YEAR')
         write(cdate, '(i4.4)') driver_date(1)
      case ('DAY')
         write(cdate, '(i4.4,"-",i2.2,"-",i2.2)') driver_date(1), month, mday
      case ('MONTH')
         write(cdate, '(i4.4,"-",i2.2)') driver_date(1), month
      case default
         call CoLM_stop('MPAS-CoLM: unsupported DEF_HIST_groupby for GridRiverLakeFlow: ' // trim(DEF_HIST_groupby))
      end select

      file_hist = trim(DEF_dir_history) // '/' // trim(DEF_CASE_NAME) // '_hist_' // trim(cdate) // '.nc'
      is_first = (trim(file_hist) /= trim(river_hist_file_last))
      call hist_grid_riverlake_out(file_hist, 'UnitCat', driver_date, 1, is_first)
      river_hist_file_last = file_hist
#endif
   end subroutine colm_land_river_history

   pure function to_upper(str) result(out)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: out
      integer :: i, code

      out = str
      do i = 1, len(str)
         code = iachar(str(i:i))
         if (code >= iachar('a') .and. code <= iachar('z')) then
            out(i:i) = achar(code - 32)
         end if
      end do
   end function to_upper

   subroutine colm_land_restart(date)
      integer, intent(in) :: date(3)
#ifndef DYN_PHENOLOGY
      logical :: update_lai

      ! At a period boundary, save the satellite vegetation data used on resume.
      call colm_land_prepare_step(date, update_lai)
#endif
      call write_timevariables(date, DEF_LC_YEAR, DEF_CASE_NAME, DEF_dir_restart)
#ifdef GridRiverLakeFlow
      if (DEF_use_gridriverlakeflow) then
         call write_river_hist_acc_restart(date)
      end if
#endif
   end subroutine colm_land_restart

   subroutine colm_land_finalize()
      call mt_runtime_land_final()
#ifdef GridRiverLakeFlow
      if (DEF_use_gridriverlakeflow) then
         call hist_grid_riverlake_final()
         call grid_riverlake_flow_final()
      else if (allocated(flood_depth_patch)) then
         deallocate(flood_depth_patch, flood_fraction_patch, flood_evap_patch, flood_infil_patch)
      end if
#endif
      call deallocate_timeinvariants()
      call deallocate_timevariables()
      call deallocate_1d_forcing()
      call deallocate_1d_fluxes()
      call mesh_free_mem()
      call opt_baseflow_final()
      call mt_runtime_registry_final()
      call colm_map_finalize()
      deallocate(forcmask_pch, colm_patch_cell, colm_patch_area)
      call spmd_exit()
   end subroutine colm_land_finalize

end module mpas_colm_land
