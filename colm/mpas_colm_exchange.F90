#include <define.h>

module mpas_colm_exchange
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use MOD_Precision, only: r8
   use MOD_Const_Physical, only: rgas, stefnc, vonkar, denh2o, denice, tfrz, hfus, grav
   use MOD_Const_LC, only: URBAN, chil, rho, tau, z0mr
   use MOD_Namelist, only: DEF_URBAN_RUN, DEF_USE_PFT, DEF_USE_PC, DEF_SPLIT_SOILSNOW, &
                           DEF_USE_Dynamic_Lake, DEF_USE_GridRiverLakeFlow, DEF_aerosol_readin, &
                           DEF_simulation_time, DEF_USE_SUPERCOOL_WATER, DEF_USE_Campbell_SOIL_MODEL, &
                           DEF_USE_LAIFEEDBACK
   use MOD_Vars_Global, only: spval, maxsnl, nl_soil, z_soi, dz_soi, zi_soi
   use MOD_Vars_TimeInvariants, only: patchclass, patchtype, porsl, psi0, bsw, theta_r, &
                                      alpha_vgm, L_vgm, n_vgm, sc_vgm, fc_vgm, hksati, &
                                      soil_s_v_alb, soil_d_v_alb, soil_s_n_alb, soil_d_n_alb, &
                                      htop, htop_p, zlnd
   use MOD_LandPFT, only: patch_pft_s, patch_pft_e
   use MOD_Vars_PFTimeInvariants, only: pftfrac
   use MOD_SPMD_Task, only: p_comm_glb, p_is_worker, CoLM_stop
   use MOD_Forcing, only: forcmask_pch
   use MOD_Qsadv, only: qsadv
   use MOD_Hydro_SoilFunction, only: soil_vliq_from_psi, soil_psi_from_vliq, soil_hk_from_psi
   use MOD_SnowFraction, only: snowfraction, snowfraction_pftwrap
   use MOD_IniTimeVariable, only: snow_ini
   use MOD_Albedo, only: albland
   use MOD_Vars_1DForcing
   use MOD_Vars_1DFluxes, only: fsena, fevpa, lfevpa, fgrnd, rsur, rsub, oroflag, qsm
   use MOD_Vars_TimeVariables, only: coszen, alb, ssun, ssha, ssoi, ssno, ssno_lyr, &
                                     extkb, extkd, trad, emis, z0m, tref, qref, scv, snowdp, &
                                     sag, ustar, fsno, fq, sigf, fveg, green, tlai, tsai, lai, sai, &
                                     thermk, fwet_snow, t_grnd, tleaf, z_sno, dz_sno, &
                                     t_soisno, wliq_soisno, wice_soisno, smp, hk, wdsrf, zwt, &
                                     snw_rds, mss_bcpho, mss_bcphi, mss_ocpho, mss_ocphi, &
                                     mss_dst1, mss_dst2, mss_dst3, mss_dst4
   use MOD_Vars_PFTimeVariables, only: thermk_p, tleaf_p, tref_p, z0m_p, sigf_p, &
                                       tlai_p, lai_p, tsai_p, sai_p, fwet_snow_p
   use MOD_TimeManager, only: adj2end
   use MOD_MT_Vars, only: mt_reset_rnof_step
#ifdef GridRiverLakeFlow
   use MOD_Grid_RiverLakeFlow, only: grid_riverlake_flow
#endif
   use mpas_colm_land, only: colm_patch_cell, colm_patch_area, colm_land_prepare_step, &
                             colm_land_river_history
   use mpas_colm_map, only: colm_map_check_ids, colm_map_forward, colm_map_reverse_sum, &
                            colm_n_ucell, colm_patch_ucell
   implicit none
   private
   public :: colm_initial_surface, colm_sync_mpas_init, colm_step, colm_soil_profile

   interface
      subroutine CoLMDRIVER(idate, deltim, dolai, doalb, dosst, oro, istep_in)
         use MOD_Precision, only: r8
         use MOD_LandPatch, only: numpatch
         integer, intent(in) :: idate(3)
         real(r8), intent(in) :: deltim
         logical, intent(in) :: dolai, doalb, dosst
         real(r8), intent(inout) :: oro(numpatch)
         integer, intent(in), optional :: istep_in
      end subroutine CoLMDRIVER
   end interface

contains

   subroutine colm_initial_surface(ids, land, surface)
      integer, intent(in) :: ids(:)
      logical, intent(in) :: land(:)
      real(r8), intent(out) :: surface(20,size(ids))

      integer :: i, u, patch, p, ps, pe, j, snl, lb
      logical :: is_dry_lake
      real(r8) :: area, area_alb, area_z0, broadband, emg, emissivity, tk, tg4, tl, emit_t4, wsum, psum, fsno_c
      real(r8), allocatable :: land_flag(:,:), u_land(:,:), init_u(:,:), init_mpas(:,:)

      if (size(land) /= size(ids) .or. any(ids <= 0)) call CoLM_stop('MPAS-CoLM: invalid owned cell IDs')
      call colm_map_check_ids(ids)
      surface = -1._r8
      allocate(land_flag(1,size(ids)), u_land(1,colm_n_ucell))
      allocate(init_u(11,colm_n_ucell), init_mpas(11,size(ids)))
      do i = 1, size(ids)
         if (land(i)) then
            land_flag(1,i) = 1._r8
         else
            land_flag(1,i) = 0._r8
         end if
      end do
      call colm_map_forward(1, land_flag, u_land)

      init_u = 0._r8
      do patch = 1, size(colm_patch_cell)
         u = colm_patch_ucell(patch)
         if (u <= 0) cycle
         if (u_land(1,u) == 0._r8) cycle
         area = colm_patch_area(patch)
         if (area <= 0._r8) cycle

         if (coszen(patch) > 0.05_r8) then
            broadband = sum(alb(:,:,patch))/4._r8
         else
            ! Avoid twilight/nighttime direct-beam grazing-angle distortion (czen = 0.001).
            broadband = 0.5_r8 * (alb(1,2,patch) + alb(2,2,patch))
         end if
         if (ieee_is_finite(broadband) .and. broadband > 0._r8 .and. broadband < 1._r8 - 1.e-6_r8) then
            init_u(2,u) = init_u(2,u) + area * broadband
            init_u(10,u) = init_u(10,u) + area
         end if

         is_dry_lake = .false.
         if (DEF_USE_Dynamic_Lake .and. patchtype(patch) == 4) then
            if (allocated(wdsrf)) then
               if (ieee_is_finite(wdsrf(patch)) .and. wdsrf(patch) /= spval .and. wdsrf(patch) < 100._r8) is_dry_lake = .true.
            end if
            if (.not. is_dry_lake .and. allocated(zwt)) then
               if (ieee_is_finite(zwt(patch)) .and. zwt(patch) /= spval .and. zwt(patch) > 0._r8) is_dry_lake = .true.
            end if
         end if

         emg = 0.96_r8
         if (DEF_URBAN_RUN .and. patchclass(patch) == URBAN) then
            emissivity = 1._r8
         else if (patchtype(patch) == 3 .or. (patchtype(patch) == 4 .and. .not. is_dry_lake)) then
            emissivity = 0.97_r8
         else
            if (ieee_is_finite(scv(patch)) .and. scv(patch) /= spval .and. scv(patch) > 0._r8) emg = 0.97_r8
            if (patchtype(patch) == 0 .and. (DEF_USE_PFT .or. DEF_USE_PC)) then
               ps = patch_pft_s(patch)
               pe = patch_pft_e(patch)
               if (pe >= ps .and. sum(pftfrac(ps:pe)) > 0._r8) then
                  emissivity = 1._r8 - (1._r8 - emg) * &
                     sum(min(max(thermk_p(ps:pe), 0._r8), 1._r8)**2 * pftfrac(ps:pe)) / sum(pftfrac(ps:pe))
               else
                  emissivity = emg
               end if
            else
               if (ieee_is_finite(lai(patch)) .and. ieee_is_finite(sai(patch)) .and. &
                   lai(patch) /= spval .and. sai(patch) /= spval .and. lai(patch)+sai(patch) > 1.e-6_r8 .and. &
                   ieee_is_finite(thermk(patch)) .and. thermk(patch) /= spval) then
                  emissivity = 1._r8 - (1._r8 - emg) * min(max(thermk(patch), 0._r8), 1._r8)**2
               else
                  emissivity = emg
               end if
            end if
         end if
         emissivity = min(1._r8, max(emissivity, 0.5_r8))
         init_u(3,u) = init_u(3,u) + area * emissivity

         ! Compute emitted longwave / stefnc without reflected downwelling LW
         ! so integrated CoLM checkpoints remain consistent with colm_step.
         emit_t4 = -1._r8
         if (DEF_URBAN_RUN .and. patchclass(patch) == URBAN) then
            if (ieee_is_finite(trad(patch)) .and. trad(patch) /= spval .and. trad(patch) > 0._r8) then
               emit_t4 = trad(patch)**4
            else if (ieee_is_finite(t_grnd(patch)) .and. t_grnd(patch) /= spval .and. t_grnd(patch) > 0._r8) then
               emit_t4 = t_grnd(patch)**4
            end if
         else
            tg4 = -1._r8
            if (.not. (patchtype(patch) == 3 .or. (patchtype(patch) == 4 .and. .not. is_dry_lake))) then
               if (DEF_SPLIT_SOILSNOW .and. allocated(t_soisno) .and. &
                   allocated(wliq_soisno) .and. allocated(wice_soisno)) then
                  if (ieee_is_finite(fsno(patch)) .and. fsno(patch) /= spval) then
                     snl = 0
                     do j = maxsnl+1, 0
                        if (ieee_is_finite(wliq_soisno(j,patch)) .and. ieee_is_finite(wice_soisno(j,patch)) .and. &
                            wliq_soisno(j,patch) /= spval .and. wice_soisno(j,patch) /= spval) then
                           if (wliq_soisno(j,patch) + wice_soisno(j,patch) > 0._r8) snl = snl - 1
                        end if
                     end do
                     lb = snl + 1
                     if (ieee_is_finite(t_soisno(1,patch)) .and. ieee_is_finite(t_soisno(lb,patch)) .and. &
                         t_soisno(1,patch) /= spval .and. t_soisno(lb,patch) /= spval) then
                        if (t_soisno(1,patch) > 0._r8 .and. t_soisno(lb,patch) > 0._r8) then
                           fsno_c = min(1._r8, max(0._r8, fsno(patch)))
                           tg4 = (1._r8 - fsno_c) * t_soisno(1,patch)**4 + fsno_c * t_soisno(lb,patch)**4
                        end if
                     end if
                  end if
               end if
            end if
            if (tg4 <= 0._r8 .and. ieee_is_finite(t_grnd(patch)) .and. t_grnd(patch) /= spval) then
               if (t_grnd(patch) > 0._r8) tg4 = t_grnd(patch)**4
            end if

            if (tg4 > 0._r8) then
               if (patchtype(patch) == 3 .or. (patchtype(patch) == 4 .and. .not. is_dry_lake)) then
                  emit_t4 = emissivity * tg4
               else if (patchtype(patch) == 0 .and. (DEF_USE_PFT .or. DEF_USE_PC)) then
                  ps = patch_pft_s(patch)
                  pe = patch_pft_e(patch)
                  wsum = 0._r8
                  psum = 0._r8
                  do p = ps, pe
                     if (pftfrac(p) <= 0._r8) cycle
                     tk = 1._r8
                     if (ieee_is_finite(thermk_p(p)) .and. thermk_p(p) /= spval) &
                        tk = min(max(thermk_p(p), 0._r8), 1._r8)
                     if (tk < 1._r8 .and. ieee_is_finite(tleaf_p(p)) .and. &
                         tleaf_p(p) /= spval .and. tleaf_p(p) > 0._r8) then
                        tl = tleaf_p(p)
                        psum = psum + pftfrac(p) * &
                           ((1._r8 - tk)*(1._r8 + (1._r8 - emg)*tk)*tl**4 + tk*emg*tg4)
                     else
                        psum = psum + pftfrac(p) * (1._r8 - (1._r8 - emg)*tk**2)*tg4
                     end if
                     wsum = wsum + pftfrac(p)
                  end do
                  if (wsum > 0._r8) then
                     emit_t4 = psum / wsum
                  else
                     emit_t4 = emissivity * tg4
                  end if
               else if (ieee_is_finite(lai(patch)) .and. ieee_is_finite(sai(patch)) .and. &
                        lai(patch) /= spval .and. sai(patch) /= spval .and. lai(patch)+sai(patch) > 1.e-6_r8 .and. &
                        ieee_is_finite(thermk(patch)) .and. thermk(patch) /= spval .and. &
                        ieee_is_finite(tleaf(patch)) .and. tleaf(patch) /= spval .and. tleaf(patch) > 0._r8) then
                  tk = min(max(thermk(patch), 0._r8), 1._r8)
                  tl = tleaf(patch)
                  emit_t4 = (1._r8 - tk)*(1._r8 + (1._r8 - emg)*tk)*tl**4 + tk*emg*tg4
               else
                  emit_t4 = emissivity * tg4
               end if
            else if (ieee_is_finite(trad(patch)) .and. trad(patch) /= spval .and. trad(patch) > 0._r8) then
               emit_t4 = emissivity * trad(patch)**4
            end if
         end if
         if (emit_t4 > 0._r8) then
            init_u(1,u) = init_u(1,u) + area * emit_t4
            init_u(9,u) = init_u(9,u) + area * emissivity
         end if

         if (ieee_is_finite(z0m(patch)) .and. z0m(patch) /= spval .and. z0m(patch) > 0._r8) then
            init_u(4,u) = init_u(4,u) + area * z0m(patch)
            init_u(11,u) = init_u(11,u) + area
         end if

         if (ieee_is_finite(scv(patch)) .and. scv(patch) /= spval) &
            init_u(5,u) = init_u(5,u) + area * max(0._r8, scv(patch))
         if (ieee_is_finite(snowdp(patch)) .and. snowdp(patch) /= spval) &
            init_u(6,u) = init_u(6,u) + area * max(0._r8, snowdp(patch))
         if (ieee_is_finite(fsno(patch)) .and. fsno(patch) /= spval) &
            init_u(7,u) = init_u(7,u) + area * min(1._r8, max(0._r8, fsno(patch)))
         init_u(8,u) = init_u(8,u) + area
      end do
      call colm_map_reverse_sum(11, init_u, init_mpas)

      do i = 1, size(ids)
         if (.not. land(i)) cycle
         area = init_mpas(8,i)
         if (area <= 0._r8) then
            write(*,*) 'MPAS-CoLM: missing land patches for owned MPAS cell ', ids(i)
            call CoLM_stop('MPAS-CoLM: land surface dataset does not cover the MPAS land mask')
         end if
         area_alb = init_mpas(10,i)
         area_z0 = init_mpas(11,i)
         if (init_mpas(1,i) > 0._r8 .and. init_mpas(9,i) > 0._r8) &
            surface(4,i) = (init_mpas(1,i)/init_mpas(9,i))**0.25_r8
         if (area_alb > 0._r8) surface(5,i) = init_mpas(2,i)/area_alb
         surface(6,i) = init_mpas(3,i)/area
         if (area_z0 > 0._r8) surface(7,i) = init_mpas(4,i)/area_z0
         surface(12,i) = init_mpas(5,i)/area
         surface(13,i) = init_mpas(6,i)/area
         surface(16,i) = init_mpas(7,i)/area
      end do
      deallocate(land_flag, u_land, init_u, init_mpas)
   end subroutine colm_initial_surface

   ! Synchronize CoLM cold-start snowpack and upper 0-2 m soil state from MPAS init arrays
   ! (e.g., ERA5), keeping deep soil layers below sum(dzs) from soilstate.nc untouched.
   ! Soil moisture is transferred directly as volumetric water content bounded by [0, porsl]
   ! because CoLM VGM theta(-10 kPa) and porsl already align with ERA5/HTESSEL across China.
   subroutine colm_sync_mpas_init(ids, land, tsk_in, snow_in, snowh_in, dzs_in, tslb_in, smois_in)
      integer, intent(in) :: ids(:)
      logical, intent(in) :: land(:)
      real(r8), intent(in) :: tsk_in(:), snow_in(:), snowh_in(:)
      real(r8), intent(in) :: dzs_in(:,:), tslb_in(:,:), smois_in(:,:)

      integer, parameter :: nprms = 5
      integer :: nsoil, i, k, j, u, patch, lc, ps, pe, p, snl, lb, n_soil_sync, n_snow_sync
      real(r8) :: z_max, dz_v, z_top, val, wet_raw, wet_j, psi, vliq, vl_r, prms(nprms)
      real(r8) :: snow_v, snowh_v, scv_new, snowdp_new, rhosno, wt, fsno_c, z0m_eff
      real(r8) :: coszen_eff, ssw, pg_snow, snofrz(maxsnl+1:0)
      real(r8) :: z_sno_l(maxsnl+1:0), dz_sno_l(maxsnl+1:0)
      real(r8) :: t_loc(maxsnl+1:1), dz_loc(maxsnl+1:1)
      real(r8) :: z_mid(size(dzs_in,1)), tslb_v(size(dzs_in,1)), smois_v(size(dzs_in,1))
      real(r8), allocatable :: mpas_in(:,:), u_in(:,:)
      logical :: valid_vgm, valid_pft_z0

      nsoil = size(dzs_in, 1)
      if (nsoil <= 0) return
      if (size(land) /= size(ids) .or. &
          size(tsk_in) /= size(ids) .or. &
          size(snow_in) /= size(ids) .or. size(snowh_in) /= size(ids) .or. &
          size(dzs_in, 2) /= size(ids) .or. size(tslb_in, 1) /= nsoil .or. &
          size(tslb_in, 2) /= size(ids) .or. size(smois_in, 1) /= nsoil .or. &
          size(smois_in, 2) /= size(ids) .or. any(ids <= 0)) then
         call CoLM_stop('MPAS-CoLM: invalid colm_sync_mpas_init arguments')
      end if
      call colm_map_check_ids(ids)

      allocate(mpas_in(3*nsoil + 4, size(ids)), u_in(3*nsoil + 4, colm_n_ucell))
      mpas_in = 0._r8
      do i = 1, size(ids)
         if (.not. land(i)) cycle
         mpas_in(1, i) = tsk_in(i)
         mpas_in(2, i) = snow_in(i)
         mpas_in(3, i) = snowh_in(i)
         mpas_in(4:3+nsoil, i) = dzs_in(:, i)
         mpas_in(4+nsoil:3+2*nsoil, i) = tslb_in(:, i)
         mpas_in(4+2*nsoil:3+3*nsoil, i) = smois_in(:, i)
         mpas_in(4+3*nsoil, i) = 1._r8
      end do
      call colm_map_forward(3*nsoil + 4, mpas_in, u_in)

      n_soil_sync = 0
      n_snow_sync = 0
      pg_snow = 0._r8
      snofrz(:) = 0._r8

      if (p_is_worker .and. allocated(t_soisno) .and. allocated(wliq_soisno) .and. &
          allocated(wice_soisno) .and. allocated(z_sno) .and. allocated(dz_sno)) then
         do patch = 1, size(colm_patch_cell)
            if (.not. forcmask_pch(patch)) cycle
            if (patchtype(patch) > 3) cycle ! skip lake and ocean
            u = colm_patch_ucell(patch)
            if (u <= 0) cycle
            if (u_in(4+3*nsoil, u) == 0._r8) cycle

            lc = patchclass(patch)
            z_top = 0._r8
            do k = 1, nsoil
               dz_v = u_in(3+k, u)
               if (.not. ieee_is_finite(dz_v) .or. dz_v <= 0._r8) exit
               z_mid(k) = z_top + 0.5_r8 * dz_v
               z_top = z_top + dz_v
               tslb_v(k) = u_in(3+nsoil+k, u)
               smois_v(k) = u_in(3+2*nsoil+k, u)
            end do
            z_max = z_top
            if (k <= nsoil .or. z_max <= 0._r8) cycle

            ! (1) Sync upper soil temperature (patchtype <= 3) and moisture (patchtype <= 1)
            !     down to z_max (2 m); preserve deeper layers from soilstate.nc.
            if (all(ieee_is_finite(tslb_v)) .and. all(tslb_v > 150._r8) .and. all(tslb_v < 350._r8)) then
               do j = 1, nl_soil
                  if (z_soi(j) > z_max) cycle
                  if (z_soi(j) <= z_mid(1)) then
                     val = tslb_v(1)
                  else if (z_soi(j) >= z_mid(nsoil)) then
                     val = tslb_v(nsoil)
                  else
                     val = tslb_v(1)
                     do k = 1, nsoil - 1
                        if (z_soi(j) >= z_mid(k) .and. z_soi(j) <= z_mid(k+1)) then
                           val = tslb_v(k) + (tslb_v(k+1) - tslb_v(k)) * &
                                 (z_soi(j) - z_mid(k)) / (z_mid(k+1) - z_mid(k))
                           exit
                        end if
                     end do
                  end if
                  t_soisno(j, patch) = val

                  if (patchtype(patch) <= 1 .and. all(ieee_is_finite(smois_v)) .and. all(smois_v >= 0._r8)) then
                     if (z_soi(j) <= z_mid(1)) then
                        wet_raw = smois_v(1)
                     else if (z_soi(j) >= z_mid(nsoil)) then
                        wet_raw = smois_v(nsoil)
                     else
                        wet_raw = smois_v(1)
                        do k = 1, nsoil - 1
                           if (z_soi(j) >= z_mid(k) .and. z_soi(j) <= z_mid(k+1)) then
                              wet_raw = smois_v(k) + (smois_v(k+1) - smois_v(k)) * &
                                        (z_soi(j) - z_mid(k)) / (z_mid(k+1) - z_mid(k))
                              exit
                           end if
                        end do
                     end if

                     prms = 0._r8
                     valid_vgm = .true.
                     if (DEF_USE_Campbell_SOIL_MODEL) then
                        prms(1) = bsw(j, patch)
                        if (prms(1) <= 0._r8) valid_vgm = .false.
                     else
                        prms(1) = alpha_vgm(j, patch)
                        prms(2) = n_vgm(j, patch)
                        prms(3) = L_vgm(j, patch)
                        prms(4) = sc_vgm(j, patch)
                        prms(5) = fc_vgm(j, patch)
                        if (prms(1) <= 0._r8 .or. prms(2) <= 1._r8 .or. &
                            prms(4) <= 0._r8 .or. prms(5) <= 0._r8) valid_vgm = .false.
                     end if

                     wet_j = min(max(wet_raw, 0._r8), max(porsl(j, patch), 0._r8))

                     if (t_soisno(j, patch) >= tfrz) then
                        wliq_soisno(j, patch) = wet_j * dz_soi(j) * denh2o
                        wice_soisno(j, patch) = 0._r8
                     else
                        if (DEF_USE_SUPERCOOL_WATER .and. porsl(j, patch) > 0._r8 .and. valid_vgm) then
                           ! Option A: vl_r = 0 for frozen supercooled soil water curve
                           psi = hfus * (t_soisno(j, patch) - tfrz) / (grav * t_soisno(j, patch)) * 1000._r8
                           if (DEF_USE_Campbell_SOIL_MODEL) then
                              vliq = soil_vliq_from_psi(psi, porsl(j, patch), 0._r8, psi0(j, patch), nprms, prms)
                           else
                              vliq = soil_vliq_from_psi(psi, porsl(j, patch), 0._r8, -10.0_r8, nprms, prms)
                           end if
                           vliq = min(max(vliq, 0._r8), wet_j)
                           wliq_soisno(j, patch) = vliq * dz_soi(j) * denh2o
                           wice_soisno(j, patch) = (wet_j - vliq) * dz_soi(j) * denice
                        else
                           wliq_soisno(j, patch) = 0._r8
                           wice_soisno(j, patch) = wet_j * dz_soi(j) * denice
                        end if
                     end if

                     ! Recompute soil matrix potential and hydraulic conductivity
                     if (t_soisno(j, patch) < tfrz .or. porsl(j, patch) <= 0._r8 .or. .not. valid_vgm) then
                        smp(j, patch) = 1.e3_r8 * hfus / grav * (t_soisno(j, patch) - tfrz) / t_soisno(j, patch)
                        hk(j, patch) = 0._r8
                     else
                        vliq = wliq_soisno(j, patch) / (dz_soi(j) * 1000._r8)
                        vl_r = max(theta_r(j, patch), 0._r8)
                        smp(j, patch) = soil_psi_from_vliq(vliq, porsl(j, patch), vl_r, psi0(j, patch), nprms, prms)
                        hk(j, patch) = soil_hk_from_psi(smp(j, patch), psi0(j, patch), hksati(j, patch), nprms, prms)
                     end if
                  else if (patchtype(patch) == 2 .or. patchtype(patch) == 3) then
                     if (t_soisno(j, patch) < tfrz) then
                        smp(j, patch) = 1.e3_r8 * hfus / grav * (t_soisno(j, patch) - tfrz) / t_soisno(j, patch)
                        hk(j, patch) = 0._r8
                     end if
                  end if
               end do
               n_soil_sync = n_soil_sync + 1
            end if

            ! (2) Sync snowpack on non-water, non-urban patches (cap SWE at 2000 mm like Noah-MP).
            if (DEF_URBAN_RUN .and. lc == URBAN) cycle
            snow_v = u_in(2, u)
            snowh_v = u_in(3, u)
            if (.not. ieee_is_finite(snow_v)) cycle
            scv_new = min(max(snow_v, 0._r8), 2000._r8)
            if (scv_new > 0._r8) then
               if (ieee_is_finite(snowh_v) .and. snowh_v > 0._r8) then
                  rhosno = min(max(scv_new / snowh_v, 100._r8), 400._r8)
               else
                  rhosno = 250._r8
               end if
               snowdp_new = scv_new / rhosno
            else
               scv_new = 0._r8
               snowdp_new = 0._r8
               rhosno = 250._r8
            end if

            scv(patch) = scv_new
            snowdp(patch) = snowdp_new
            sag(patch) = 0._r8
            fwet_snow(patch) = 0._r8

            call snow_ini(patchtype(patch), maxsnl, snowdp_new, snl, z_sno_l, dz_sno_l)
            z_sno(:, patch) = z_sno_l(:)
            dz_sno(:, patch) = dz_sno_l(:)

            t_soisno(maxsnl+1:0, patch) = -999._r8
            wliq_soisno(maxsnl+1:0, patch) = 0._r8
            wice_soisno(maxsnl+1:0, patch) = 0._r8
            if (snl < 0) then
               do j = snl + 1, 0
                  t_soisno(j, patch) = min(tfrz - 1._r8, t_soisno(1, patch))
                  wliq_soisno(j, patch) = 0._r8
                  wice_soisno(j, patch) = dz_sno(j, patch) * rhosno
               end do
            end if

            ! Reset SNICAR snow grain and aerosol state for freshly synced snowpack.
            snw_rds(:, patch) = 54.526_r8
            mss_bcpho(:, patch) = 0._r8
            mss_bcphi(:, patch) = 0._r8
            mss_ocpho(:, patch) = 0._r8
            mss_ocphi(:, patch) = 0._r8
            mss_dst1(:, patch) = 0._r8
            mss_dst2(:, patch) = 0._r8
            mss_dst3(:, patch) = 0._r8
            mss_dst4(:, patch) = 0._r8

            z0m_eff = z0m(patch)
            if (.not. ieee_is_finite(z0m_eff) .or. z0m_eff == spval .or. z0m_eff <= 0._r8) &
               z0m_eff = max(htop(patch) * z0mr(lc), zlnd)
            call snowfraction(tlai(patch), tsai(patch), z0m_eff, zlnd, scv_new, snowdp_new, &
                              wt, sigf(patch), fsno(patch))
            lai(patch) = tlai(patch)
            sai(patch) = tsai(patch) * sigf(patch)

            if (patchtype(patch) == 0 .and. (DEF_USE_PFT .or. DEF_USE_PC)) then
               ps = patch_pft_s(patch)
               pe = patch_pft_e(patch)
               if (ps > 0 .and. pe >= ps) then
                  fwet_snow_p(ps:pe) = 0._r8
                  valid_pft_z0 = .true.
                  do p = ps, pe
                     if (.not. ieee_is_finite(z0m_p(p)) .or. z0m_p(p) == spval .or. z0m_p(p) <= 0._r8) then
                        if (htop_p(p) * z0mr(lc) > 0._r8) then
                           z0m_p(p) = htop_p(p) * z0mr(lc)
                        else
                           valid_pft_z0 = .false.
                        end if
                     end if
                  end do
                  if (valid_pft_z0) then
                     call snowfraction_pftwrap(patch, zlnd, scv_new, snowdp_new, wt, sigf(patch), fsno(patch))
                  end if
                  if (DEF_USE_LAIFEEDBACK) then
                     lai(patch) = sum(lai_p(ps:pe) * pftfrac(ps:pe))
                  else
                     lai_p(ps:pe) = tlai_p(ps:pe)
                     lai(patch) = tlai(patch)
                  end if
                  sai_p(ps:pe) = tsai_p(ps:pe) * sigf_p(ps:pe)
                  sai(patch) = sum(sai_p(ps:pe) * pftfrac(ps:pe))
               end if
            end if

            lb = snl + 1
            fsno_c = min(1._r8, max(0._r8, fsno(patch)))
            if (snl < 0 .and. fsno_c > 0._r8) then
               if (DEF_SPLIT_SOILSNOW) then
                  t_grnd(patch) = (1._r8 - fsno_c) * t_soisno(1, patch) + fsno_c * t_soisno(lb, patch)
               else
                  t_grnd(patch) = t_soisno(lb, patch)
               end if
            else
               t_grnd(patch) = t_soisno(1, patch)
            end if
            trad(patch) = t_grnd(patch)
            tref(patch) = t_grnd(patch)
            tleaf(patch) = t_soisno(1, patch)
            if (patchtype(patch) == 0 .and. (DEF_USE_PFT .or. DEF_USE_PC)) then
               ps = patch_pft_s(patch)
               pe = patch_pft_e(patch)
               if (ps > 0 .and. pe >= ps) then
                  tleaf_p(ps:pe) = t_soisno(1, patch)
                  tref_p(ps:pe) = t_grnd(patch)
               end if
            end if

            if (ieee_is_finite(coszen(patch)) .and. coszen(patch) /= spval) then
               coszen_eff = max(0.001_r8, coszen(patch))
            else
               coszen_eff = 0.001_r8
            end if
            ssw = min(1._r8, max(0._r8, 1.e-3_r8 * wliq_soisno(1, patch) / dz_soi(1)))
            t_loc(maxsnl+1:0) = t_soisno(maxsnl+1:0, patch)
            t_loc(1) = t_soisno(1, patch)
            dz_loc(maxsnl+1:0) = dz_sno(maxsnl+1:0, patch)
            dz_loc(1) = dz_soi(1)

            call albland(patch, patchtype(patch), 1800._r8, &
               soil_s_v_alb(patch), soil_d_v_alb(patch), soil_s_n_alb(patch), soil_d_n_alb(patch), &
               chil(lc), rho(:,:,lc), tau(:,:,lc), fveg(patch), green(patch), &
               lai(patch), sai(patch), fwet_snow(patch), coszen_eff, &
               wt, fsno(patch), scv(patch), scv(patch), sag(patch), ssw, pg_snow, &
               273.15_r8, t_grnd(patch), t_loc, dz_loc, &
               snl, wliq_soisno(maxsnl+1:0, patch), wice_soisno(maxsnl+1:0, patch), &
               snw_rds(:, patch), snofrz, &
               mss_bcpho(:, patch), mss_bcphi(:, patch), mss_ocpho(:, patch), mss_ocphi(:, patch), &
               mss_dst1(:, patch), mss_dst2(:, patch), mss_dst3(:, patch), mss_dst4(:, patch), &
               alb(:,:,patch), ssun(:,:,patch), ssha(:,:,patch), ssoi(:,:,patch), &
               ssno(:,:,patch), ssno_lyr(:,:,:,patch), thermk(patch), extkb(patch), extkd(patch))
            n_snow_sync = n_snow_sync + 1
         end do
      end if

      deallocate(mpas_in, u_in)
   end subroutine colm_sync_mpas_init

   ! Atmospheric fields in MPAS cell order, surface fluxes in SI (snow and runoff in mm).
   subroutine colm_step(start_date, end_date, dt, ids, land, forcing, surface)
      integer, intent(in) :: start_date(3), end_date(3), ids(:)
      logical, intent(in) :: land(:)
      real(r8), intent(in) :: dt, forcing(18,size(ids))
      real(r8), intent(inout) :: surface(20,size(ids))

      integer :: i, u, patch, driver_date(3)
      logical :: update_lai
      real(r8) :: beam(2,2), incoming, zenith, cloud, diffuse, visible, broadband, area, emissivity
      real(r8) :: sw_dir, sw_dif, q_sfc, q_2m, esat, desat, qsat, dqsat
      real(r8), allocatable :: mpas_atmo(:,:), atmo_u(:,:), flux_u(:,:), flux_mpas(:,:)

      if (size(land) /= size(ids) .or. any(ids <= 0)) call CoLM_stop('MPAS-CoLM: invalid owned cell IDs')
      if (.not. ieee_is_finite(dt) .or. dt <= 0._r8) &
         call CoLM_stop('MPAS-CoLM: invalid dynamics time step')
      if (abs(dt - DEF_simulation_time%timestep) > 1.e-6_r8 * max(1._r8, abs(dt))) &
         call CoLM_stop('MPAS-CoLM: MPAS config_dt does not match CoLM DEF_simulation_time%timestep')
      call colm_map_check_ids(ids)

      allocate(mpas_atmo(19,size(ids)), atmo_u(19,colm_n_ucell))
      allocate(flux_u(22,colm_n_ucell), flux_mpas(22,size(ids)))
      mpas_atmo = 0._r8
      do i = 1, size(ids)
         if (.not. land(i)) cycle
         mpas_atmo(1:18,i) = forcing(:,i)
         mpas_atmo(19,i) = 1._r8
      end do
      call colm_map_forward(19, mpas_atmo, atmo_u)

      call colm_land_prepare_step(start_date, update_lai)
      forcmask_pch = .false.
      do patch = 1, size(colm_patch_cell)
         u = colm_patch_ucell(patch)
         if (u <= 0) cycle
         if (atmo_u(19,u) == 0._r8) cycle
         forcmask_pch(patch) = .true.
         if (.not. all(ieee_is_finite(atmo_u(:,u)))) call CoLM_stop('MPAS-CoLM: nonfinite forcing')
         associate(a => atmo_u(:,u))
            if (a(7) <= 0 .or. a(8) <= 0 .or. a(3) <= 0 .or. any(a(11:13) <= 0)) &
               call CoLM_stop('MPAS-CoLM: invalid forcing temperature, pressure or height')
            forc_us(patch) = a(1)
            forc_vs(patch) = a(2)
            forc_t(patch) = a(3)
            forc_q(patch) = a(4)
            forc_prc(patch) = max(a(5), 0._r8)
            forc_prl(patch) = max(a(6), 0._r8)
            forc_psrf(patch) = a(7)
            forc_pbot(patch) = a(8)
            forc_frl(patch) = a(10)
            forc_hgt_u(patch) = a(11)
            forc_hgt_t(patch) = a(12)
            forc_hgt_q(patch) = a(13)
            coszen(patch) = a(14)
            forc_pco2m(patch) = a(15)*a(8)
            forc_po2m(patch) = 0.209_r8*a(8)
            forc_rhoair(patch) = a(8)/(rgas*a(3)*(1._r8 + 0.608_r8*a(4)))
            forc_hpbl(patch) = a(16)
            if (.not. DEF_aerosol_readin) forc_aerdep(:,patch) = 0._r8
            incoming = max(a(9), 0._r8)
         end associate

         ! Prefer MPAS RRTMG direct/diffuse components; keep offline fallback otherwise.
         zenith = coszen(patch)
         cloud = 1._r8
         if (zenith > 0._r8) cloud = (1160._r8*zenith-incoming)/(963._r8*zenith)
         if (atmo_u(17,u) >= 0._r8 .and. atmo_u(18,u) >= 0._r8) then
            sw_dir = max(atmo_u(17,u), 0._r8)
            sw_dif = max(atmo_u(18,u), 0._r8)
            if (sw_dir + sw_dif > 0._r8) then
               diffuse = min(1._r8, max(0._r8, sw_dif / (sw_dir + sw_dif)))
               cloud = max(0._r8, min(cloud, 1._r8))
               visible = (580._r8-464._r8*cloud)/(1160._r8-963._r8*cloud)
            else
               diffuse = 1._r8
               visible = 0.5_r8
            end if
         else
            cloud = max(0.58_r8, min(cloud, 1._r8))
            diffuse = 0._r8
            if (zenith > 0.0223_r8) diffuse = min(1._r8, 0.0604_r8/(zenith-0.0223_r8)+0.0683_r8)
            diffuse = cloud + (1._r8-cloud)*diffuse
            visible = (580._r8-464._r8*cloud)/(1160._r8-963._r8*cloud)
         end if
         forc_swrad(patch) = incoming
         forc_sols(patch) = incoming*(1._r8-diffuse)*visible
         forc_soll(patch) = incoming*(1._r8-diffuse)*(1._r8-visible)
         forc_solsd(patch) = incoming*diffuse*visible
         forc_solld(patch) = incoming*diffuse*(1._r8-visible)
      end do

      driver_date = end_date
      call adj2end(driver_date)
      if (p_is_worker .and. size(colm_patch_cell) > 0) then
         call mt_reset_rnof_step()
         if (allocated(qsm)) qsm = 0._r8
         oroflag = 1._r8
         call CoLMDRIVER(driver_date, dt, update_lai, .true., .false., oroflag)
      end if
#ifdef GridRiverLakeFlow
      if (DEF_USE_GridRiverLakeFlow) then
         call grid_riverlake_flow(driver_date(1), dt)
         call colm_land_river_history(driver_date, dt)
      end if
#endif

      flux_u = 0._r8
      do patch = 1, size(colm_patch_cell)
         if (.not. forcmask_pch(patch)) cycle
         u = colm_patch_ucell(patch)
         area = colm_patch_area(patch)
         if (rsur(patch) == spval .or. rsub(patch) == spval) then
            write(*,*) 'MPAS-CoLM: missing runoff at cell ', colm_patch_cell(patch), ' with patch class ', patchclass(patch)
            call CoLM_stop('MPAS-CoLM: missing runoff from active land patch')
         end if
         beam(:,1) = [forc_sols(patch), forc_soll(patch)]
         beam(:,2) = [forc_solsd(patch), forc_solld(patch)]
         incoming = sum(beam)
         ! Update surface albedo only for valid daytime sun angles; otherwise hold last daytime value
         ! so twilight/nighttime czen = 0.001 grazing-angle albedos never overwrite MPAS sfc_albedo.
         if (incoming > 0._r8 .and. coszen(patch) > 0.05_r8) then
            broadband = sum(beam*alb(:,:,patch))/incoming
            if (ieee_is_finite(broadband) .and. broadband > 0._r8 .and. broadband < 1._r8 - 1.e-6_r8) then
               flux_u(5,u) = flux_u(5,u) + area * broadband
               flux_u(20,u) = flux_u(20,u) + area
            end if
         end if
         emissivity = emis(patch)
         ! The detailed urban scheme provides outgoing longwave but no bulk emissivity.
         if (DEF_URBAN_RUN .and. patchclass(patch) == URBAN) emissivity = 1._r8
         if (.not. ieee_is_finite(emissivity) .or. emissivity == spval .or. emissivity <= 0._r8) emissivity = 1._r8
         emissivity = min(1._r8, max(emissivity, 0.5_r8))

         call qsadv(trad(patch), forc_psrf(patch), esat, desat, qsat, dqsat)
         if (ustar(patch) > 0._r8 .and. fq(patch) > 0._r8 .and. forc_rhoair(patch) > 0._r8) then
            q_sfc = forc_q(patch) + fevpa(patch)*fq(patch)/(forc_rhoair(patch)*vonkar*ustar(patch))
         else
            q_sfc = forc_q(patch)
         end if
         q_sfc = min(max(q_sfc, 0._r8), max(qsat, forc_q(patch)))
         if (DEF_URBAN_RUN .and. patchclass(patch) == URBAN) then
            ! CoLMMAIN_Urban overwrites urban qref with relative humidity (q/qsatl).
            call qsadv(tref(patch), forc_psrf(patch), esat, desat, qsat, dqsat)
            q_2m = qref(patch) * qsat
         else
            q_2m = qref(patch)
         end if
         q_2m = min(max(q_2m, 0._r8), 0.99_r8)

         flux_u(1:4,u) = flux_u(1:4,u) + area * &
            [fsena(patch), fevpa(patch), lfevpa(patch), &
             trad(patch)**4 - (1._r8-emissivity)*forc_frl(patch)/stefnc]
         flux_u(6:10,u) = flux_u(6:10,u) + area * &
            [emissivity, z0m(patch), tref(patch), q_2m, q_sfc]
         flux_u(12:19,u) = flux_u(12:19,u) + area * &
            [scv(patch), snowdp(patch), -fgrnd(patch), ustar(patch)**2, fsno(patch), rsur(patch), rsub(patch), 1._r8]
         if (ieee_is_finite(forc_snow(patch)) .and. forc_snow(patch) /= spval) &
            flux_u(21,u) = flux_u(21,u) + area * max(forc_snow(patch), 0._r8)
         if (allocated(qsm)) then
            if (ieee_is_finite(qsm(patch)) .and. qsm(patch) /= spval) &
               flux_u(22,u) = flux_u(22,u) + area * max(qsm(patch), 0._r8)
         end if
      end do
      call colm_map_reverse_sum(22, flux_u, flux_mpas)

      do i = 1, size(ids)
         if (.not. land(i)) cycle
         area = flux_mpas(19,i)
         if (area <= 0._r8) then
            write(*,*) 'MPAS-CoLM: missing land patches for owned MPAS cell ', ids(i)
            call CoLM_stop('MPAS-CoLM: land surface dataset does not cover the MPAS land mask')
         end if
         if (.not. all(ieee_is_finite(flux_mpas(:,i)))) call CoLM_stop('MPAS-CoLM: nonfinite surface flux')
         if (flux_mpas(4,i) <= 0._r8 .or. flux_mpas(6,i) <= 0._r8) &
            call CoLM_stop('MPAS-CoLM: invalid emitted longwave or emissivity')
         surface(1:10,i) = flux_mpas(1:10,i)/area
         ! MPAS applies emissivity and reflects downwelling longwave separately.
         surface(4,i) = (flux_mpas(4,i)/flux_mpas(6,i))**0.25_r8
         if (flux_mpas(20,i) >= 0.5_r8 * area) then
            surface(5,i) = flux_mpas(5,i)/flux_mpas(20,i)
         else
            surface(5,i) = -1._r8
         end if
         surface(12:18,i) = flux_mpas(12:18,i)/area
         ! Aggregate momentum flux ustar**2 to stay consistent with PBL surface stress.
         surface(15,i) = sqrt(max(surface(15,i), 0._r8))
         ! Accumulated snowfall and snowmelt rates [kg m-2 s-1].
         surface(19,i) = flux_mpas(21,i)/area
         surface(20,i) = flux_mpas(22,i)/area
      end do
      deallocate(mpas_atmo, atmo_u, flux_u, flux_mpas)
   end subroutine colm_step

   ! Map CoLM 10-layer soil temperature and moisture onto MPAS soil layers via
   ! exact vertical thickness-overlap weighting (skipping lakes and ocean).
   subroutine colm_soil_profile(ids, land, dzs, tslb, smois, sh2o)
      integer, intent(in) :: ids(:)
      logical, intent(in) :: land(:)
      real(r8), intent(in) :: dzs(:,:)
      real(r8), intent(out) :: tslb(size(dzs,1),size(ids)), smois(size(dzs,1),size(ids)), sh2o(size(dzs,1),size(ids))

      integer :: nsoil, i, k, j, u, patch, base
      real(r8) :: area, z_m_top, z_m_bot, z_c_top, z_c_bot, ov
      real(r8) :: w_t, s_t, w_m, s_smois, s_sh2o, wliq, wice, theta_l, theta_t
      real(r8), allocatable :: mpas_dzs(:,:), dzs_u(:,:), soil_u(:,:), soil_mpas(:,:)

      tslb = -1._r8
      smois = -1._r8
      sh2o = -1._r8
      nsoil = size(dzs, 1)
      if (nsoil <= 0) return
      if (size(dzs, 2) /= size(ids) .or. size(land) /= size(ids) .or. any(ids <= 0)) &
         call CoLM_stop('MPAS-CoLM: invalid soil profile arguments')
      call colm_map_check_ids(ids)

      allocate(mpas_dzs(nsoil+1,size(ids)), dzs_u(nsoil+1,colm_n_ucell))
      allocate(soil_u(4*nsoil,colm_n_ucell), soil_mpas(4*nsoil,size(ids)))
      mpas_dzs = 0._r8
      soil_u = 0._r8
      do i = 1, size(ids)
         if (.not. land(i)) cycle
         mpas_dzs(1:nsoil,i) = dzs(:,i)
         mpas_dzs(nsoil+1,i) = 1._r8
      end do
      call colm_map_forward(nsoil+1, mpas_dzs, dzs_u)

      if (p_is_worker .and. allocated(t_soisno) .and. allocated(wliq_soisno) .and. allocated(wice_soisno)) then
         do patch = 1, size(colm_patch_cell)
            if (.not. forcmask_pch(patch)) cycle
            if (patchtype(patch) >= 4) cycle ! skip lake and ocean
            u = colm_patch_ucell(patch)
            if (u <= 0) cycle
            if (dzs_u(nsoil+1,u) == 0._r8) cycle
            area = colm_patch_area(patch)
            if (area <= 0._r8) cycle

            z_m_top = 0._r8
            do k = 1, nsoil
               if (dzs_u(k,u) <= 0._r8) exit
               z_m_bot = z_m_top + dzs_u(k,u)
               w_t = 0._r8; s_t = 0._r8
               w_m = 0._r8; s_smois = 0._r8; s_sh2o = 0._r8

               do j = 1, nl_soil
                  if (j == 1) then
                     z_c_top = 0._r8
                  else
                     z_c_top = zi_soi(j-1)
                  end if
                  z_c_bot = zi_soi(j)
                  ov = max(0._r8, min(z_m_bot, z_c_bot) - max(z_m_top, z_c_top))
                  if (ov <= 0._r8 .or. dz_soi(j) <= 0._r8) cycle

                  if (ieee_is_finite(t_soisno(j,patch)) .and. t_soisno(j,patch) /= spval .and. &
                      t_soisno(j,patch) > 0._r8) then
                     s_t = s_t + ov * t_soisno(j,patch)
                     w_t = w_t + ov
                  end if
                  if (ieee_is_finite(wliq_soisno(j,patch)) .and. wliq_soisno(j,patch) /= spval .and. &
                      ieee_is_finite(wice_soisno(j,patch)) .and. wice_soisno(j,patch) /= spval) then
                     wliq = max(wliq_soisno(j,patch), 0._r8)
                     wice = max(wice_soisno(j,patch), 0._r8)
                     theta_l = wliq / (denh2o * dz_soi(j))
                     theta_t = (wliq + wice) / (denh2o * dz_soi(j))
                     s_sh2o = s_sh2o + ov * theta_l
                     s_smois = s_smois + ov * theta_t
                     w_m = w_m + ov
                  end if
               end do

               if (w_t > 0._r8 .and. w_m > 0._r8) then
                  base = 4 * (k - 1)
                  soil_u(base+1,u) = soil_u(base+1,u) + area * (s_t / w_t)
                  soil_u(base+2,u) = soil_u(base+2,u) + area * (s_smois / w_m)
                  soil_u(base+3,u) = soil_u(base+3,u) + area * min(s_sh2o / w_m, s_smois / w_m)
                  soil_u(base+4,u) = soil_u(base+4,u) + area
               end if
               z_m_top = z_m_bot
            end do
         end do
      end if

      call colm_map_reverse_sum(4*nsoil, soil_u, soil_mpas)
      do i = 1, size(ids)
         if (.not. land(i)) cycle
         do k = 1, nsoil
            base = 4 * (k - 1)
            area = soil_mpas(base+4,i)
            if (area <= 0._r8) cycle
            if (all(ieee_is_finite(soil_mpas(base+1:base+3,i)))) then
               tslb(k,i) = soil_mpas(base+1,i) / area
               smois(k,i) = soil_mpas(base+2,i) / area
               sh2o(k,i) = min(soil_mpas(base+3,i) / area, smois(k,i))
            end if
         end do
      end do
      deallocate(mpas_dzs, dzs_u, soil_u, soil_mpas)
   end subroutine colm_soil_profile
end module mpas_colm_exchange
