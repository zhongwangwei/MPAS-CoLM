module mpas_colm_exchange
   use mpi
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use MOD_Precision, only: r8
   use MOD_Const_Physical, only: rgas, stefnc
   use MOD_Const_LC, only: URBAN
   use MOD_Namelist, only: DEF_URBAN_RUN
   use MOD_Vars_Global, only: spval
   use MOD_Vars_TimeInvariants, only: patchclass
   use MOD_SPMD_Task, only: p_comm_glb, p_is_worker, CoLM_stop
   use MOD_Forcing, only: forcmask_pch
   use MOD_Vars_1DForcing
   use MOD_Vars_1DFluxes, only: fsena, fevpa, lfevpa, fgrnd, rsur, rsub, oroflag
   use MOD_Vars_TimeVariables, only: coszen, alb, trad, emis, z0m, tref, qref, scv, snowdp, ustar, fsno
   use MOD_TimeManager, only: adj2end
   use MOD_MT_Vars, only: mt_reset_rnof_step
   use mpas_colm_land, only: colm_patch_cell, colm_patch_area, colm_land_prepare_step
   implicit none
   private
   public :: colm_step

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

   ! Atmospheric fields in MPAS cell order, surface fluxes in SI (snow and runoff in mm).
   subroutine colm_step(start_date, end_date, dt, ids, land, forcing, surface)
      integer, intent(in) :: start_date(3), end_date(3), ids(:)
      logical, intent(in) :: land(:)
      real(r8), intent(in) :: dt, forcing(16,size(ids))
      real(r8), intent(inout) :: surface(18,size(ids))

      integer :: n, i, cell, patch, ierr, driver_date(3)
      logical :: update_lai
      real(r8) :: beam(2,2), incoming, zenith, cloud, diffuse, visible, broadband, area, emissivity
      real(r8), allocatable :: atmosphere(:,:), flux(:,:)

      ! shortcut: replicated cell buffers, replace with a sparse exchange for large meshes.
      if (size(land) /= size(ids) .or. any(ids <= 0)) call CoLM_stop('MPAS-CoLM: invalid owned cell IDs')
      n = max(0, maxval(ids))
      call MPI_Allreduce(MPI_IN_PLACE, n, 1, MPI_INTEGER, MPI_MAX, p_comm_glb, ierr)
      allocate(atmosphere(17,n), flux(19,n))
      atmosphere = 0._r8
      do i = 1, size(ids)
         if (.not. land(i)) cycle
         atmosphere(1:16,ids(i)) = forcing(:,i)
         atmosphere(17,ids(i)) = 1._r8
      end do
      call MPI_Allreduce(MPI_IN_PLACE, atmosphere, size(atmosphere), MPI_DOUBLE_PRECISION, MPI_SUM, p_comm_glb, ierr)
      if (any(atmosphere(17,:) > 1._r8)) call CoLM_stop('MPAS-CoLM: duplicate owned land cell ID')

      call colm_land_prepare_step(start_date, update_lai)
      forcmask_pch = .false.
      do patch = 1, size(colm_patch_cell)
         cell = colm_patch_cell(patch)
         if (cell <= 0) cycle
         if (cell > n) call CoLM_stop('MPAS-CoLM: patch cell ID exceeds MPAS mesh')
         if (atmosphere(17,cell) == 0._r8) cycle
         forcmask_pch(patch) = .true.
         if (.not. all(ieee_is_finite(atmosphere(:,cell)))) call CoLM_stop('MPAS-CoLM: nonfinite forcing')
         associate(a => atmosphere(:,cell))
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
            forc_aerdep(:,patch) = 0._r8
            incoming = max(a(9), 0._r8)
         end associate

         ! Match the broadband-to-spectral partition used by CoLM offline forcing.
         zenith = coszen(patch)
         cloud = 1._r8
         if (zenith > 0._r8) cloud = (1160._r8*zenith-incoming)/(963._r8*zenith)
         cloud = max(0.58_r8, min(cloud, 1._r8))
         diffuse = 0._r8
         if (zenith > 0.0223_r8) diffuse = min(1._r8, 0.0604_r8/(zenith-0.0223_r8)+0.0683_r8)
         diffuse = cloud + (1._r8-cloud)*diffuse
         visible = (580._r8-464._r8*cloud)/(1160._r8-963._r8*cloud)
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
         oroflag = 1._r8
         call CoLMDRIVER(driver_date, dt, update_lai, .true., .false., oroflag)
      end if

      flux = 0._r8
      do patch = 1, size(colm_patch_cell)
         if (.not. forcmask_pch(patch)) cycle
         cell = colm_patch_cell(patch)
         area = colm_patch_area(patch)
         if (rsur(patch) == spval .or. rsub(patch) == spval) then
            write(*,*) 'MPAS-CoLM: missing runoff at cell ', cell, ' with patch class ', patchclass(patch)
            call CoLM_stop('MPAS-CoLM: missing runoff from active land patch')
         end if
         beam(:,1) = [forc_sols(patch), forc_soll(patch)]
         beam(:,2) = [forc_solsd(patch), forc_solld(patch)]
         incoming = sum(beam)
         broadband = sum(alb(:,:,patch))/4._r8
         if (incoming > 0._r8) broadband = sum(beam*alb(:,:,patch))/incoming
         emissivity = emis(patch)
         ! The detailed urban scheme provides outgoing longwave but no bulk emissivity.
         if (DEF_URBAN_RUN .and. patchclass(patch) == URBAN) emissivity = 1._r8
         flux(1:9,cell) = flux(1:9,cell) + area * &
            [fsena(patch), fevpa(patch), lfevpa(patch), &
             trad(patch)**4 - (1._r8-emissivity)*forc_frl(patch)/stefnc, broadband, &
             emissivity, z0m(patch), tref(patch), qref(patch)]
         flux(12:19,cell) = flux(12:19,cell) + area * &
            [scv(patch), snowdp(patch), -fgrnd(patch), ustar(patch), fsno(patch), rsur(patch), rsub(patch), 1._r8]
      end do
      call MPI_Allreduce(MPI_IN_PLACE, flux, size(flux), MPI_DOUBLE_PRECISION, MPI_SUM, p_comm_glb, ierr)

      do i = 1, size(ids)
         if (.not. land(i)) cycle
         cell = ids(i)
         area = flux(19,cell)
         if (area <= 0._r8) then
            write(*,*) 'MPAS-CoLM: missing land patches for owned MPAS cell ', cell
            call CoLM_stop('MPAS-CoLM: land surface dataset does not cover the MPAS land mask')
         end if
         if (.not. all(ieee_is_finite(flux(:,cell)))) call CoLM_stop('MPAS-CoLM: nonfinite surface flux')
         if (flux(4,cell) <= 0._r8 .or. flux(6,cell) <= 0._r8) &
            call CoLM_stop('MPAS-CoLM: invalid emitted longwave or emissivity')
         surface(1:9,i) = flux(1:9,cell)/area
         ! MPAS applies emissivity and reflects downwelling longwave separately.
         surface(4,i) = (flux(4,cell)/flux(6,cell))**0.25_r8
         surface(12:18,i) = flux(12:18,cell)/area
      end do
   end subroutine colm_step
end module mpas_colm_exchange
