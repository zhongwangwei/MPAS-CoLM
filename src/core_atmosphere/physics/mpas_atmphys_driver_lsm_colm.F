! MPAS atmosphere coupling to the CoLM land-patch driver.
module mpas_atmphys_driver_lsm_colm
   use mpas_kind_types, only: RKIND, R8KIND, StrKIND
   use mpas_derived_types, only: dm_info, mpas_pool_type, MPAS_Clock_type, MPAS_Time_type, MPAS_TimeInterval_type
   use mpas_pool_routines, only: mpas_pool_get_array, mpas_pool_get_config, mpas_pool_get_dimension
   use mpas_timekeeping, only: mpas_get_clock_time, mpas_get_clock_timestep, mpas_get_time, MPAS_NOW, operator(+)
   use mpas_atmphys_constants, only: R_v, R_d
   use mpas_atmphys_co2, only: physics_co2_vmr, physics_co2_validate
   use mpas_atmphys_utilities, only: physics_error_fatal, physics_message
   use mpas_atmphys_vars, only: dt_dyn, dt_pbl, xice_threshold
   use mpas_colm_land, only: colm_land_init
   use mpas_colm_exchange, only: colm_initial_surface, colm_sync_mpas_init, colm_step, colm_soil_profile
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: init_lsm_colm, driver_lsm_colm, colm_clock_date

contains

   subroutine colm_clock_date(time, date)
      type(MPAS_Time_type), intent(in) :: time
      integer, intent(out) :: date(3)
      integer :: hour, minute, second, numerator, denominator, ierr

      call mpas_get_time(time, YYYY=date(1), DoY=date(2), H=hour, M=minute, S=second, &
                         S_n=numerator, S_d=denominator, ierr=ierr)
      if (ierr /= 0) call physics_error_fatal('Could not convert the MPAS time for CoLM')
      if (numerator /= 0) call physics_error_fatal('CoLM requires whole-second MPAS timestamps')
      date(3) = 3600*hour + 60*minute + second
   end subroutine colm_clock_date

   subroutine init_lsm_colm(dminfo, configs, mesh, clock, diag_physics, sfc_input)
      type(dm_info), intent(in) :: dminfo
      type(mpas_pool_type), intent(in) :: configs, mesh
      type(MPAS_Clock_type), intent(in) :: clock
      type(mpas_pool_type), intent(inout) :: diag_physics, sfc_input
      type(MPAS_Time_type) :: current, next
      type(MPAS_TimeInterval_type) :: step
      character(len=StrKIND), pointer :: namelist_path, calendar, surface_layer
      integer, pointer :: nblocks, nCellsSolve, ids(:)
      logical, pointer :: explicit_decomp, do_restart, colm_init_from_mpas
      real(kind=RKIND), pointer :: xland(:), xice(:), tsk(:), snow(:), snowh(:), snowc(:)
      real(kind=RKIND), pointer :: albedo(:), albbck(:), emiss(:), znt(:), z0(:)
      real(kind=RKIND), pointer :: dzs(:,:), tslb(:,:), smois(:,:), sh2o(:,:)
      real(kind=R8KIND), allocatable :: surface(:,:), dzs_r8(:,:), tslb_r8(:,:), smois_r8(:,:), sh2o_r8(:,:)
      logical, allocatable :: land(:)
      integer :: current_date(3), next_date(3), ierr, comm, i, k, n, nsoil

      call mpas_pool_get_config(configs,'config_colm_namelist',namelist_path)
      call mpas_pool_get_config(configs,'config_colm_init_from_mpas',colm_init_from_mpas)
      call mpas_pool_get_config(configs,'config_calendar_type',calendar)
      call mpas_pool_get_config(configs,'config_sfclayer_scheme',surface_layer)
      call mpas_pool_get_config(configs,'config_number_of_blocks',nblocks)
      call mpas_pool_get_config(configs,'config_explicit_proc_decomp',explicit_decomp)
      call mpas_pool_get_config(configs,'config_do_restart',do_restart)
      if (calendar /= 'gregorian') call physics_error_fatal('CoLM requires config_calendar_type = gregorian')
      if (surface_layer == 'off') call physics_error_fatal('CoLM requires an active MPAS surface-layer scheme')
      if (explicit_decomp .or. (nblocks /= 0 .and. nblocks /= dminfo%nprocs)) &
         call physics_error_fatal('CoLM requires one MPAS block per MPI rank using the default process decomposition')
      call physics_co2_validate(configs)
      if (dt_pbl /= dt_dyn) call physics_error_fatal('CoLM requires the PBL and dynamics to use the same time step')

      current = mpas_get_clock_time(clock,MPAS_NOW,ierr)
      if (ierr /= 0) call physics_error_fatal('Could not read the MPAS clock for CoLM initialization')
      step = mpas_get_clock_timestep(clock,ierr)
      if (ierr /= 0) call physics_error_fatal('Could not read the MPAS time step for CoLM initialization')
      next = current + step
      call colm_clock_date(current,current_date)
      call colm_clock_date(next,next_date)
#ifdef MPAS_USE_MPI_F08
      comm = dminfo%comm%MPI_VAL
#else
      comm = dminfo%comm
#endif
      call mpas_pool_get_dimension(mesh,'nCellsSolve',nCellsSolve)
      call mpas_pool_get_array(mesh,'indexToCellID',ids)
      call mpas_pool_get_array(sfc_input,'xland',xland)
      call mpas_pool_get_array(sfc_input,'xice',xice)
      call mpas_pool_get_array(sfc_input,'sfc_albbck',albbck)
      call mpas_pool_get_array(diag_physics,'sfc_albedo',albedo)
      n = nCellsSolve
      allocate(land(n))
      land = xland(1:n) <= 1.5_RKIND .and. xice(1:n) < xice_threshold
      call colm_land_init(trim(namelist_path),comm,current_date,ids(1:n),land)
      if (.not. do_restart) then
         call mpas_pool_get_array(sfc_input,'skintemp',tsk)
         call mpas_pool_get_array(sfc_input,'snow',snow)
         call mpas_pool_get_array(sfc_input,'snowh',snowh)
         call mpas_pool_get_array(sfc_input,'snowc',snowc)
         call mpas_pool_get_array(diag_physics,'sfc_emiss',emiss)
         call mpas_pool_get_array(diag_physics,'znt',znt)
         call mpas_pool_get_array(diag_physics,'z0',z0)
         call mpas_pool_get_array(sfc_input,'dzs',dzs)
         call mpas_pool_get_array(sfc_input,'tslb',tslb)
         call mpas_pool_get_array(sfc_input,'smois',smois)
         call mpas_pool_get_array(sfc_input,'sh2o',sh2o)
         nsoil = size(dzs,1)
         allocate(dzs_r8(nsoil,n),tslb_r8(nsoil,n),smois_r8(nsoil,n),sh2o_r8(nsoil,n))
         dzs_r8 = real(dzs(:,1:n),R8KIND)

         if (colm_init_from_mpas) then
            call physics_message('CoLM: synchronizing initial snowpack and 0-2 m soil state from MPAS init')
            call colm_sync_mpas_init(ids(1:n), land, &
               real(tsk(1:n),R8KIND), real(snow(1:n),R8KIND), real(snowh(1:n),R8KIND), &
               dzs_r8, real(tslb(:,1:n),R8KIND), real(smois(:,1:n),R8KIND))
         end if

         allocate(surface(20,n))
         call colm_initial_surface(ids(1:n),land,surface)
         do i = 1, n
            if (.not. land(i)) cycle
            if (surface(4,i) > 0._R8KIND) tsk(i) = surface(4,i)
            if (surface(5,i) > 0._R8KIND .and. surface(5,i) < 1._R8KIND - 1.e-6_R8KIND) then
               albedo(i) = surface(5,i)
            else if (albedo(i) <= 0._RKIND .or. albedo(i) >= 1._RKIND - 1.e-6_RKIND) then
               if (albbck(i) > 0._RKIND .and. albbck(i) < 1._RKIND - 1.e-6_RKIND) then
                  albedo(i) = albbck(i)
               else
                  albedo(i) = 0.2_RKIND
               end if
            end if
            if (surface(6,i) > 0._R8KIND .and. surface(6,i) <= 1._R8KIND) emiss(i) = surface(6,i)
            if (surface(7,i) > 0._R8KIND) then
               znt(i) = surface(7,i)
               z0(i) = znt(i)
            end if
            if (surface(12,i) >= 0._R8KIND) snow(i) = surface(12,i)
            if (surface(13,i) >= 0._R8KIND) snowh(i) = surface(13,i)
            if (surface(16,i) >= 0._R8KIND) snowc(i) = surface(16,i)
         end do
         call colm_soil_profile(ids(1:n),land,dzs_r8,tslb_r8,smois_r8,sh2o_r8)
         do i = 1, n
            if (.not. land(i)) cycle
            do k = 1, nsoil
               if (tslb_r8(k,i) > 0._R8KIND) tslb(k,i) = tslb_r8(k,i)
               if (smois_r8(k,i) >= 0._R8KIND) smois(k,i) = smois_r8(k,i)
               if (sh2o_r8(k,i) >= 0._R8KIND) sh2o(k,i) = sh2o_r8(k,i)
            end do
         end do
      else
         do i = 1, n
            if (.not. land(i)) cycle
            if (albedo(i) <= 0._RKIND .or. albedo(i) >= 1._RKIND - 1.e-6_RKIND) then
               if (albbck(i) > 0._RKIND .and. albbck(i) < 1._RKIND - 1.e-6_RKIND) then
                  albedo(i) = albbck(i)
               else
                  albedo(i) = 0.2_RKIND
               end if
            end if
         end do
      end if
      call physics_message('CoLM land-surface model initialized')
   end subroutine init_lsm_colm

   subroutine driver_lsm_colm(configs, mesh, clock, state, time_lev, diag, diag_physics, sfc_input)
      type(mpas_pool_type), intent(in) :: configs, mesh, state, diag
      type(mpas_pool_type), intent(inout) :: diag_physics, sfc_input
      type(MPAS_Clock_type), intent(in) :: clock
      integer, intent(in) :: time_lev
      type(MPAS_Time_type) :: current, next
      type(MPAS_TimeInterval_type) :: step
      integer, pointer :: nCellsSolve, index_qv, ids(:)
      real(kind=RKIND), pointer :: zgrid(:,:), u(:,:), v(:,:), theta_m(:,:), scalars(:,:,:)
      real(kind=RKIND), pointer :: exner(:,:), pressure_b(:,:), pressure_p(:,:)
      real(kind=RKIND), pointer :: psfc(:), swdown(:), swddir(:), swddif(:), lwdown(:), coszen(:), hpbl(:)
      real(kind=RKIND), pointer :: conv_precip(:), resolved_precip(:)
      real(kind=RKIND) :: co2_vmr
      real(kind=RKIND), pointer :: xland(:), xice(:), tsk(:), snow(:), snowh(:), snowc(:), albbck(:)
      real(kind=RKIND), pointer :: hfx(:), qfx(:), lh(:), albedo(:), emiss(:), znt(:), z0(:)
      real(kind=RKIND), pointer :: t2(:), q2(:), qsfc(:), grdflx(:), ust(:), sfcrunoff(:), udrunoff(:)
      real(kind=RKIND), pointer :: acsnow(:), acsnom(:), dzs(:,:), tslb(:,:), smois(:,:), sh2o(:,:)
      character(len=StrKIND), pointer :: convection, microphysics, surface_layer, radt_sw_scheme
      real(kind=R8KIND), allocatable :: forcing(:,:), surface(:,:), dzs_r8(:,:), tslb_r8(:,:), smois_r8(:,:), sh2o_r8(:,:)
      logical, allocatable :: land(:)
      real(kind=R8KIND) :: height, qv, temperature
      integer :: start_date(3), end_date(3), curr_year, curr_month, i, k, n, nsoil, ierr

      call mpas_pool_get_dimension(mesh,'nCellsSolve',nCellsSolve)
      call mpas_pool_get_dimension(state,'index_qv',index_qv)
      call mpas_pool_get_array(mesh,'indexToCellID',ids)
      call mpas_pool_get_array(mesh,'zgrid',zgrid)

      call mpas_pool_get_array(diag,'uReconstructZonal',u)
      call mpas_pool_get_array(diag,'uReconstructMeridional',v)
      call mpas_pool_get_array(diag,'surface_pressure',psfc)
      call mpas_pool_get_array(diag,'exner',exner)
      call mpas_pool_get_array(diag,'pressure_base',pressure_b)
      call mpas_pool_get_array(diag,'pressure_p',pressure_p)
      call mpas_pool_get_array(state,'theta_m',theta_m,time_lev)
      call mpas_pool_get_array(state,'scalars',scalars,time_lev)

      call mpas_pool_get_array(diag_physics,'swdnb',swdown)
      call mpas_pool_get_array(diag_physics,'glw',lwdown)
      call mpas_pool_get_array(diag_physics,'coszr',coszen)
      call mpas_pool_get_array(diag_physics,'hpbl',hpbl)
      call mpas_pool_get_config(configs,'config_convection_scheme',convection)
      call mpas_pool_get_config(configs,'config_microp_scheme',microphysics)
      call mpas_pool_get_config(configs,'config_sfclayer_scheme',surface_layer)
      call mpas_pool_get_config(configs,'config_radt_sw_scheme',radt_sw_scheme)
      if (trim(radt_sw_scheme) == 'rrtmg_sw') then
         call mpas_pool_get_array(diag_physics,'swddir',swddir)
         call mpas_pool_get_array(diag_physics,'swddif',swddif)
      end if
      if (convection /= 'off') call mpas_pool_get_array(diag_physics,'cuprec',conv_precip)
      if (microphysics /= 'off') call mpas_pool_get_array(diag_physics,'rainncv',resolved_precip)

      call mpas_pool_get_array(sfc_input,'xland',xland)
      call mpas_pool_get_array(sfc_input,'xice',xice)
      call mpas_pool_get_array(sfc_input,'sfc_albbck',albbck)
      call mpas_pool_get_array(sfc_input,'skintemp',tsk)
      call mpas_pool_get_array(sfc_input,'snow',snow)
      call mpas_pool_get_array(sfc_input,'snowh',snowh)
      call mpas_pool_get_array(sfc_input,'snowc',snowc)
      call mpas_pool_get_array(diag_physics,'hfx',hfx)
      call mpas_pool_get_array(diag_physics,'qfx',qfx)
      call mpas_pool_get_array(diag_physics,'lh',lh)
      call mpas_pool_get_array(diag_physics,'sfc_albedo',albedo)
      call mpas_pool_get_array(diag_physics,'sfc_emiss',emiss)
      call mpas_pool_get_array(diag_physics,'znt',znt)
      call mpas_pool_get_array(diag_physics,'z0',z0)
      call mpas_pool_get_array(diag_physics,'t2m',t2)
      call mpas_pool_get_array(diag_physics,'q2',q2)
      call mpas_pool_get_array(diag_physics,'qsfc',qsfc)
      call mpas_pool_get_array(diag_physics,'grdflx',grdflx)
      call mpas_pool_get_array(diag_physics,'ust',ust)
      call mpas_pool_get_array(diag_physics,'sfcrunoff',sfcrunoff)
      call mpas_pool_get_array(diag_physics,'udrunoff',udrunoff)
      call mpas_pool_get_array(diag_physics,'acsnow',acsnow)
      call mpas_pool_get_array(diag_physics,'acsnom',acsnom)
      call mpas_pool_get_array(sfc_input,'dzs',dzs)
      call mpas_pool_get_array(sfc_input,'tslb',tslb)
      call mpas_pool_get_array(sfc_input,'smois',smois)
      call mpas_pool_get_array(sfc_input,'sh2o',sh2o)

      current = mpas_get_clock_time(clock,MPAS_NOW,ierr)
      if (ierr /= 0) call physics_error_fatal('Could not read the MPAS clock for the CoLM step')
      step = mpas_get_clock_timestep(clock,ierr)
      if (ierr /= 0) call physics_error_fatal('Could not read the MPAS time step for CoLM')
      next = current + step
      call colm_clock_date(current,start_date)
      call colm_clock_date(next,end_date)
      call mpas_get_time(current,YYYY=curr_year,MM=curr_month,ierr=ierr)
      if (ierr /= 0) call physics_error_fatal('Could not read year/month for shared CO2 lookup')
      call physics_co2_vmr(configs,curr_year,curr_month,co2_vmr)

      n = nCellsSolve
      allocate(land(n),forcing(18,n),surface(20,n))
      land = xland(1:n) <= 1.5_RKIND .and. xice(1:n) < xice_threshold
      forcing = 0._R8KIND
      surface = 0._R8KIND
      do i = 1, n
         if (.not. land(i)) cycle
         qv = real(scalars(index_qv,1,i),R8KIND)
         if (qv < 0._R8KIND) qv = 0._R8KIND
         temperature = real(theta_m(1,i),R8KIND)/(1._R8KIND + (R_v/R_d)*qv)*exner(1,i)
         height = 0.5_R8KIND*(zgrid(2,i)-zgrid(1,i))
         forcing(1:4,i) = [real(u(1,i),R8KIND),real(v(1,i),R8KIND),temperature,qv/(1._R8KIND+qv)]
         if (convection /= 'off') forcing(5,i) = conv_precip(i)
         if (microphysics /= 'off') forcing(6,i) = resolved_precip(i)/dt_dyn
         forcing(7:10,i) = real([psfc(i),pressure_b(1,i)+pressure_p(1,i),swdown(i),lwdown(i)],R8KIND)
         forcing(11:13,i) = height
         forcing(14:16,i) = real([coszen(i),co2_vmr,hpbl(i)],R8KIND)
         if (trim(radt_sw_scheme) == 'rrtmg_sw') then
            forcing(17:18,i) = real([swddir(i),swddif(i)],R8KIND)
         else
            forcing(17:18,i) = -1._R8KIND
         end if
      end do

      call colm_step(start_date,end_date,real(dt_dyn,R8KIND),ids(1:n),land,forcing,surface)

      do i = 1, n
         if (.not. land(i)) cycle
         hfx(i) = surface(1,i)
         qfx(i) = surface(2,i)
         lh(i) = surface(3,i)
         tsk(i) = surface(4,i)
         if (surface(5,i) > 0._R8KIND .and. surface(5,i) < 1._R8KIND - 1.e-6_R8KIND) then
            albedo(i) = surface(5,i)
         else if (albedo(i) <= 0._RKIND .or. albedo(i) >= 1._RKIND - 1.e-6_RKIND) then
            if (albbck(i) > 0._RKIND .and. albbck(i) < 1._RKIND - 1.e-6_RKIND) then
               albedo(i) = albbck(i)
            else
               albedo(i) = 0.2_RKIND
            end if
         end if
         emiss(i) = surface(6,i)
         znt(i) = surface(7,i)
         z0(i) = znt(i)
         t2(i) = surface(8,i)
         q2(i) = min(max(surface(9,i), 0._R8KIND), 0.99_R8KIND)
         q2(i) = q2(i)/(1._R8KIND - q2(i))
         if (trim(surface_layer) == 'sf_mynn') then
            qsfc(i) = surface(10,i)
         else
            qsfc(i) = min(max(surface(10,i), 0._R8KIND), 0.99_R8KIND)
            qsfc(i) = qsfc(i)/(1._R8KIND - qsfc(i))
         end if
         snow(i) = surface(12,i)
         snowh(i) = surface(13,i)
         grdflx(i) = surface(14,i)
         ust(i) = surface(15,i)
         snowc(i) = surface(16,i)
         sfcrunoff(i) = sfcrunoff(i) + surface(17,i)*dt_dyn
         udrunoff(i) = udrunoff(i) + surface(18,i)*dt_dyn
         if (surface(19,i) >= 0._R8KIND) acsnow(i) = acsnow(i) + surface(19,i)*dt_dyn
         if (surface(20,i) >= 0._R8KIND) acsnom(i) = acsnom(i) + surface(20,i)*dt_dyn
      end do
      nsoil = size(dzs,1)
      allocate(dzs_r8(nsoil,n),tslb_r8(nsoil,n),smois_r8(nsoil,n),sh2o_r8(nsoil,n))
      dzs_r8 = real(dzs(:,1:n),R8KIND)
      call colm_soil_profile(ids(1:n),land,dzs_r8,tslb_r8,smois_r8,sh2o_r8)
      do i = 1, n
         if (.not. land(i)) cycle
         do k = 1, nsoil
            if (tslb_r8(k,i) > 0._R8KIND) tslb(k,i) = tslb_r8(k,i)
            if (smois_r8(k,i) >= 0._R8KIND) smois(k,i) = smois_r8(k,i)
            if (sh2o_r8(k,i) >= 0._R8KIND) sh2o(k,i) = sh2o_r8(k,i)
         end do
      end do
   end subroutine driver_lsm_colm

end module mpas_atmphys_driver_lsm_colm
