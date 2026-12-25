#include <define.h>

module mpas_colm_map
   use mpi
   use MOD_Precision, only: r8
   use MOD_SPMD_Task, only: p_comm_glb, p_iam_glb, p_np_glb, p_is_worker, CoLM_stop
   implicit none
   private

   public :: colm_map_init, colm_map_check_ids, colm_map_forward, &
             colm_map_reverse_sum, colm_map_finalize
   public :: colm_n_ucell, colm_patch_ucell

   integer, save :: colm_n_ucell = 0
   integer, allocatable, save :: colm_patch_ucell(:)

   integer, save :: n_mpas_saved = 0
   integer, allocatable, save :: saved_mpas_ids(:)

   ! MPAS-owned side: which unique (peer, cell_id) entries to send forward / receive back
   integer, save :: n_send_peers = 0
   integer, save :: n_send_total = 0
   integer, allocatable, save :: send_peers(:), send_off(:), send_cnt(:)
   integer, allocatable, save :: send_local_idx(:)

   ! CoLM-worker side: unique active (owned) cell IDs grouped by owning MPAS rank
   integer, save :: n_recv_peers = 0
   integer, allocatable, save :: recv_peers(:), recv_off(:), recv_cnt(:)

   logical, save :: map_initialized = .false.

contains

   ! Iterative stable mergesort for integer keys with an accompanying index permutation.
   subroutine sort_int_perm(keys, perm)
      integer, intent(inout) :: keys(:)
      integer, intent(inout) :: perm(:)
      integer :: n, width, left, mid, right, i, j, k
      integer, allocatable :: ktmp(:), ptmp(:)

      n = size(keys)
      if (n <= 1) return
      allocate(ktmp(n), ptmp(n))
      width = 1
      do while (width < n)
         left = 1
         do while (left <= n)
            mid = min(left + width - 1, n)
            right = min(left + 2 * width - 1, n)
            i = left
            j = mid + 1
            k = left
            do while (i <= mid .and. j <= right)
               if (keys(i) <= keys(j)) then
                  ktmp(k) = keys(i)
                  ptmp(k) = perm(i)
                  i = i + 1
               else
                  ktmp(k) = keys(j)
                  ptmp(k) = perm(j)
                  j = j + 1
               end if
               k = k + 1
            end do
            do while (i <= mid)
               ktmp(k) = keys(i)
               ptmp(k) = perm(i)
               i = i + 1
               k = k + 1
            end do
            do while (j <= right)
               ktmp(k) = keys(j)
               ptmp(k) = perm(j)
               j = j + 1
               k = k + 1
            end do
            left = right + 1
         end do
         keys = ktmp
         perm = ptmp
         width = width * 2
      end do
      deallocate(ktmp, ptmp)
   end subroutine sort_int_perm

   ! Iterative mergesort of (primary, secondary) integer pairs with index permutation.
   subroutine sort_pair_perm(key1, key2, perm)
      integer, intent(inout) :: key1(:), key2(:), perm(:)
      integer :: n, width, left, mid, right, i, j, k
      integer, allocatable :: k1tmp(:), k2tmp(:), ptmp(:)

      n = size(key1)
      if (n <= 1) return
      allocate(k1tmp(n), k2tmp(n), ptmp(n))
      width = 1
      do while (width < n)
         left = 1
         do while (left <= n)
            mid = min(left + width - 1, n)
            right = min(left + 2 * width - 1, n)
            i = left
            j = mid + 1
            k = left
            do while (i <= mid .and. j <= right)
               if (key1(i) < key1(j) .or. (key1(i) == key1(j) .and. key2(i) <= key2(j))) then
                  k1tmp(k) = key1(i)
                  k2tmp(k) = key2(i)
                  ptmp(k) = perm(i)
                  i = i + 1
               else
                  k1tmp(k) = key1(j)
                  k2tmp(k) = key2(j)
                  ptmp(k) = perm(j)
                  j = j + 1
               end if
               k = k + 1
            end do
            do while (i <= mid)
               k1tmp(k) = key1(i)
               k2tmp(k) = key2(i)
               ptmp(k) = perm(i)
               i = i + 1
               k = k + 1
            end do
            do while (j <= right)
               k1tmp(k) = key1(j)
               k2tmp(k) = key2(j)
               ptmp(k) = perm(j)
               j = j + 1
               k = k + 1
            end do
            left = right + 1
         end do
         key1 = k1tmp
         key2 = k2tmp
         perm = ptmp
         width = width * 2
      end do
      deallocate(k1tmp, k2tmp, ptmp)
   end subroutine sort_pair_perm

   pure integer function bsearch_int(arr, val) result(pos)
      integer, intent(in) :: arr(:), val
      integer :: lo, hi, mid

      lo = 1
      hi = size(arr)
      pos = 0
      do while (lo <= hi)
         mid = lo + (hi - lo) / 2
         if (arr(mid) == val) then
            pos = mid
            return
         else if (arr(mid) < val) then
            lo = mid + 1
         else
            hi = mid - 1
         end if
      end do
   end function bsearch_int

   subroutine prefix_displs(counts, displs, total)
      integer, intent(in) :: counts(:)
      integer, intent(out) :: displs(size(counts)), total
      integer :: r

      total = 0
      do r = 1, size(counts)
         displs(r) = total
         total = total + counts(r)
      end do
   end subroutine prefix_displs

   subroutine colm_map_init(ids, patch_cell)
      integer, intent(in) :: ids(:)
      integer, intent(in) :: patch_cell(:)

      integer :: n_mpas, n_patch, nprocs, myrank, ierr
      integer :: n_max_id, local_max_id, i, r, d, p, k, pos, prev_peer
      integer :: n_reg_send, n_reg_recv, n_u, n_q_send, n_q_recv
      integer :: n_req_send, n_req_recv, n_dup, global_dup

      integer, allocatable :: scnt(:), rcnt(:), sdis(:), rdis(:), cursor(:)
      integer, allocatable :: reg_s_id(:), reg_r_id(:), reg_r_owner(:), dir_perm(:)
      integer, allocatable :: mpas_sorted_id(:), mpas_sorted_idx(:)
      integer, allocatable :: pc_sorted(:), pc_perm(:), u_cells(:), u_owner(:)
      integer, allocatable :: u_to_recv(:), u_rank_key(:), u_cell_key(:), u_perm(:)
      integer, allocatable :: q_s_id(:), q_r_id(:), q_r_owner(:), q_s_owner(:), q_pos(:)
      integer, allocatable :: own_owner(:), own_cell(:), req_s_id(:), req_r_id(:)
      integer, allocatable :: colm_cells(:)

      if (map_initialized) call colm_map_finalize()

      nprocs = p_np_glb
      myrank = p_iam_glb
      n_mpas = size(ids)
      n_patch = size(patch_cell)

      if (n_mpas > 0) then
         if (any(ids <= 0)) call CoLM_stop('MPAS-CoLM: invalid owned cell ID')
      end if

      local_max_id = 0
      if (n_mpas > 0) local_max_id = maxval(ids)
      call MPI_Allreduce(local_max_id, n_max_id, 1, MPI_INTEGER, MPI_MAX, p_comm_glb, ierr)

      if (p_is_worker .and. n_patch > 0) then
         if (any(patch_cell > n_max_id)) call CoLM_stop('MPAS-CoLM: patch cell ID exceeds MPAS mesh')
      end if

      ! Save local MPAS IDs for per-step validation and build sorted lookup table.
      n_mpas_saved = n_mpas
      allocate(saved_mpas_ids(n_mpas), mpas_sorted_id(n_mpas), mpas_sorted_idx(n_mpas))
      if (n_mpas > 0) then
         saved_mpas_ids = ids
         mpas_sorted_id = ids
         do i = 1, n_mpas
            mpas_sorted_idx(i) = i
         end do
         call sort_int_perm(mpas_sorted_id, mpas_sorted_idx)
      end if

      ! Step 1: Distributed hash rendezvous directory: dir_rank = modulo(cell_id - 1, nprocs).
      allocate(scnt(nprocs), rcnt(nprocs), sdis(nprocs), rdis(nprocs), cursor(nprocs))
      scnt = 0
      do i = 1, n_mpas
         d = modulo(ids(i) - 1, nprocs) + 1
         scnt(d) = scnt(d) + 1
      end do
      call MPI_Alltoall(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, p_comm_glb, ierr)
      call prefix_displs(scnt, sdis, n_reg_send)
      call prefix_displs(rcnt, rdis, n_reg_recv)

      allocate(reg_s_id(max(1, n_reg_send)), reg_r_id(max(1, n_reg_recv)), reg_r_owner(max(1, n_reg_recv)))
      cursor = sdis
      do i = 1, n_mpas
         d = modulo(ids(i) - 1, nprocs) + 1
         cursor(d) = cursor(d) + 1
         reg_s_id(cursor(d)) = ids(i)
      end do
      call MPI_Alltoallv(reg_s_id, scnt, sdis, MPI_INTEGER, &
                         reg_r_id, rcnt, rdis, MPI_INTEGER, p_comm_glb, ierr)
      deallocate(reg_s_id)

      k = 0
      do r = 1, nprocs
         do i = 1, rcnt(r)
            k = k + 1
            reg_r_owner(k) = r - 1
         end do
      end do

      n_dup = 0
      if (n_reg_recv > 1) then
         allocate(dir_perm(n_reg_recv))
         do i = 1, n_reg_recv
            dir_perm(i) = reg_r_owner(i)
         end do
         call sort_int_perm(reg_r_id(1:n_reg_recv), dir_perm)
         reg_r_owner(1:n_reg_recv) = dir_perm
         deallocate(dir_perm)
         do i = 2, n_reg_recv
            if (reg_r_id(i) == reg_r_id(i - 1)) n_dup = n_dup + 1
         end do
      end if
      call MPI_Allreduce(n_dup, global_dup, 1, MPI_INTEGER, MPI_SUM, p_comm_glb, ierr)
      if (global_dup > 0) call CoLM_stop('MPAS-CoLM: duplicate owned cell ID')

      ! Step 2: Deduplicate positive patch cell IDs on worker ranks.
      allocate(colm_patch_ucell(n_patch))
      colm_patch_ucell = 0

      n_u = 0
      if (p_is_worker .and. n_patch > 0) then
         do p = 1, n_patch
            if (patch_cell(p) > 0) n_u = n_u + 1
         end do
      end if
      allocate(pc_sorted(max(1, n_u)), pc_perm(max(1, n_u)))
      if (n_u > 0) then
         k = 0
         do p = 1, n_patch
            if (patch_cell(p) > 0) then
               k = k + 1
               pc_sorted(k) = patch_cell(p)
               pc_perm(k) = p
            end if
         end do
         call sort_int_perm(pc_sorted(1:n_u), pc_perm(1:n_u))
      end if

      ! Count unique positive cell IDs.
      k = 0
      do i = 1, n_u
         if (i == 1) then
            k = k + 1
         else if (pc_sorted(i) /= pc_sorted(i - 1)) then
            k = k + 1
         end if
      end do
      allocate(u_cells(max(1, k)), u_owner(max(1, k)), u_to_recv(max(1, k)))
      u_owner = -1
      u_to_recv = 0
      if (n_u > 0) then
         k = 0
         do i = 1, n_u
            if (i == 1) then
               k = k + 1
               u_cells(k) = pc_sorted(i)
            else if (pc_sorted(i) /= pc_sorted(i - 1)) then
               k = k + 1
               u_cells(k) = pc_sorted(i)
            end if
            ! Temporarily store index into u_cells inside colm_patch_ucell
            colm_patch_ucell(pc_perm(i)) = k
         end do
      end if
      n_u = k
      deallocate(pc_sorted, pc_perm)

      ! Step 3: Query rendezvous directory for owning MPAS rank of each unique patch cell ID.
      scnt = 0
      do i = 1, n_u
         d = modulo(u_cells(i) - 1, nprocs) + 1
         scnt(d) = scnt(d) + 1
      end do
      call MPI_Alltoall(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, p_comm_glb, ierr)
      call prefix_displs(scnt, sdis, n_q_send)
      call prefix_displs(rcnt, rdis, n_q_recv)

      allocate(q_s_id(max(1, n_q_send)), q_pos(max(1, n_q_send)))
      allocate(q_r_id(max(1, n_q_recv)), q_r_owner(max(1, n_q_recv)), q_s_owner(max(1, n_q_send)))
      cursor = sdis
      do i = 1, n_u
         d = modulo(u_cells(i) - 1, nprocs) + 1
         cursor(d) = cursor(d) + 1
         q_s_id(cursor(d)) = u_cells(i)
         q_pos(cursor(d)) = i
      end do
      call MPI_Alltoallv(q_s_id, scnt, sdis, MPI_INTEGER, &
                         q_r_id, rcnt, rdis, MPI_INTEGER, p_comm_glb, ierr)
      deallocate(q_s_id)

      do i = 1, n_q_recv
         if (n_reg_recv > 0) then
            pos = bsearch_int(reg_r_id(1:n_reg_recv), q_r_id(i))
            if (pos > 0) then
               q_r_owner(i) = reg_r_owner(pos)
            else
               q_r_owner(i) = -1
            end if
         else
            q_r_owner(i) = -1
         end if
      end do
      deallocate(reg_r_id, reg_r_owner, q_r_id)

      ! Return owners back to requesting ranks (reverse counts/displs).
      call MPI_Alltoallv(q_r_owner, rcnt, rdis, MPI_INTEGER, &
                         q_s_owner, scnt, sdis, MPI_INTEGER, p_comm_glb, ierr)
      deallocate(q_r_owner)

      do i = 1, n_q_send
         u_owner(q_pos(i)) = q_s_owner(i)
      end do
      deallocate(q_pos, q_s_owner)

      ! Step 4: Keep only owned unique cells, sorted by (owner_rank, cell_id).
      colm_n_ucell = 0
      do i = 1, n_u
         if (u_owner(i) >= 0) colm_n_ucell = colm_n_ucell + 1
      end do

      allocate(u_rank_key(max(1, colm_n_ucell)), u_cell_key(max(1, colm_n_ucell)), u_perm(max(1, colm_n_ucell)))
      if (colm_n_ucell > 0) then
         k = 0
         do i = 1, n_u
            if (u_owner(i) >= 0) then
               k = k + 1
               u_rank_key(k) = u_owner(i)
               u_cell_key(k) = u_cells(i)
               u_perm(k) = i
            end if
         end do
         call sort_pair_perm(u_rank_key(1:colm_n_ucell), u_cell_key(1:colm_n_ucell), u_perm(1:colm_n_ucell))
         do i = 1, colm_n_ucell
            u_to_recv(u_perm(i)) = i
         end do
      end if

      ! Remap colm_patch_ucell from temporary u_cells index to compact owned unique-cell index.
      do p = 1, n_patch
         if (colm_patch_ucell(p) > 0) then
            colm_patch_ucell(p) = u_to_recv(colm_patch_ucell(p))
         end if
      end do
      deallocate(u_cells, u_owner, u_to_recv, u_perm)

      allocate(own_owner(max(1, colm_n_ucell)), own_cell(max(1, colm_n_ucell)), colm_cells(max(1, colm_n_ucell)))
      if (colm_n_ucell > 0) then
         own_owner(1:colm_n_ucell) = u_rank_key(1:colm_n_ucell)
         own_cell(1:colm_n_ucell) = u_cell_key(1:colm_n_ucell)
         colm_cells(1:colm_n_ucell) = own_cell(1:colm_n_ucell)
      end if
      deallocate(u_rank_key, u_cell_key)

      ! Build compact recv peer list (sorted by peer rank).
      n_recv_peers = 0
      prev_peer = -1
      do i = 1, colm_n_ucell
         if (own_owner(i) /= prev_peer) then
            n_recv_peers = n_recv_peers + 1
            prev_peer = own_owner(i)
         end if
      end do
      allocate(recv_peers(n_recv_peers), recv_off(n_recv_peers), recv_cnt(n_recv_peers))
      if (n_recv_peers > 0) then
         k = 0
         prev_peer = -1
         do i = 1, colm_n_ucell
            if (own_owner(i) /= prev_peer) then
               k = k + 1
               recv_peers(k) = own_owner(i)
               recv_off(k) = i - 1
               recv_cnt(k) = 1
               prev_peer = own_owner(i)
            else
               recv_cnt(k) = recv_cnt(k) + 1
            end if
         end do
      end if

      ! Step 5: Send requested cell IDs directly to their owning MPAS ranks (init only).
      scnt = 0
      do k = 1, n_recv_peers
         scnt(recv_peers(k) + 1) = recv_cnt(k)
      end do
      call MPI_Alltoall(scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, p_comm_glb, ierr)
      call prefix_displs(scnt, sdis, n_req_send)
      call prefix_displs(rcnt, rdis, n_req_recv)

      allocate(req_s_id(max(1, n_req_send)), req_r_id(max(1, n_req_recv)))
      if (n_req_send > 0) req_s_id(1:n_req_send) = colm_cells(1:n_req_send)
      call MPI_Alltoallv(req_s_id, scnt, sdis, MPI_INTEGER, &
                         req_r_id, rcnt, rdis, MPI_INTEGER, p_comm_glb, ierr)
      deallocate(req_s_id, own_owner, own_cell, colm_cells)

      ! Build compact send peer list and local MPAS cell index map.
      n_send_peers = 0
      do r = 1, nprocs
         if (rcnt(r) > 0) n_send_peers = n_send_peers + 1
      end do
      n_send_total = n_req_recv
      allocate(send_peers(n_send_peers), send_off(n_send_peers), send_cnt(n_send_peers))
      allocate(send_local_idx(n_send_total))
      k = 0
      do r = 1, nprocs
         if (rcnt(r) > 0) then
            k = k + 1
            send_peers(k) = r - 1
            send_off(k) = rdis(r)
            send_cnt(k) = rcnt(r)
         end if
      end do
      do i = 1, n_send_total
         pos = 0
         if (n_mpas > 0) pos = bsearch_int(mpas_sorted_id, req_r_id(i))
         if (pos <= 0) call CoLM_stop('MPAS-CoLM: sparse map consistency error')
         send_local_idx(i) = mpas_sorted_idx(pos)
      end do

      deallocate(req_r_id, mpas_sorted_id, mpas_sorted_idx, scnt, rcnt, sdis, rdis, cursor)
      map_initialized = .true.
   end subroutine colm_map_init

   subroutine colm_map_check_ids(ids)
      integer, intent(in) :: ids(:)

      if (.not. map_initialized) call CoLM_stop('MPAS-CoLM: sparse map not initialized')
      if (size(ids) /= n_mpas_saved) call CoLM_stop('MPAS-CoLM: owned cell count changed after init')
      if (n_mpas_saved > 0) then
         if (any(ids /= saved_mpas_ids)) call CoLM_stop('MPAS-CoLM: owned cell IDs changed after init')
      end if
   end subroutine colm_map_check_ids

   subroutine colm_map_forward(nvars, mpas_in, colm_out)
      integer, intent(in) :: nvars
      real(r8), intent(in) :: mpas_in(nvars, n_mpas_saved)
      real(r8), intent(out) :: colm_out(nvars, colm_n_ucell)

      integer :: k, i, peer, cnt, off, nreq, ierr, self_s, self_r
      integer, allocatable :: reqs(:)
      real(r8), allocatable :: send_buf(:,:)

      if (.not. map_initialized) call CoLM_stop('MPAS-CoLM: sparse map not initialized')
      if (nvars <= 0) return

      allocate(send_buf(nvars, max(1, n_send_total)))
      allocate(reqs(n_send_peers + n_recv_peers))

      nreq = 0
      self_r = 0
      do k = 1, n_recv_peers
         peer = recv_peers(k)
         cnt = recv_cnt(k)
         if (cnt <= 0) cycle
         if (peer == p_iam_glb) then
            self_r = k
         else
            off = recv_off(k)
            nreq = nreq + 1
            call MPI_Irecv(colm_out(1, off + 1), nvars * cnt, MPI_DOUBLE_PRECISION, &
                           peer, 2101, p_comm_glb, reqs(nreq), ierr)
         end if
      end do

      do i = 1, n_send_total
         send_buf(:, i) = mpas_in(:, send_local_idx(i))
      end do

      self_s = 0
      do k = 1, n_send_peers
         peer = send_peers(k)
         cnt = send_cnt(k)
         if (cnt <= 0) cycle
         if (peer == p_iam_glb) then
            self_s = k
         else
            off = send_off(k)
            nreq = nreq + 1
            call MPI_Isend(send_buf(1, off + 1), nvars * cnt, MPI_DOUBLE_PRECISION, &
                           peer, 2101, p_comm_glb, reqs(nreq), ierr)
         end if
      end do

      if (self_s > 0 .and. self_r > 0) then
         cnt = send_cnt(self_s)
         colm_out(:, recv_off(self_r) + 1 : recv_off(self_r) + cnt) = &
            send_buf(:, send_off(self_s) + 1 : send_off(self_s) + cnt)
      end if

      if (nreq > 0) call MPI_Waitall(nreq, reqs(1:nreq), MPI_STATUSES_IGNORE, ierr)
      deallocate(reqs, send_buf)
   end subroutine colm_map_forward

   subroutine colm_map_reverse_sum(nvars, colm_in, mpas_out)
      integer, intent(in) :: nvars
      real(r8), intent(in) :: colm_in(nvars, colm_n_ucell)
      real(r8), intent(out) :: mpas_out(nvars, n_mpas_saved)

      integer :: k, i, peer, cnt, off, nreq, ierr, self_s, self_r
      integer, allocatable :: reqs(:)
      real(r8), allocatable :: recv_buf(:,:)

      if (.not. map_initialized) call CoLM_stop('MPAS-CoLM: sparse map not initialized')
      mpas_out = 0._r8
      if (nvars <= 0) return

      allocate(recv_buf(nvars, max(1, n_send_total)))
      allocate(reqs(n_send_peers + n_recv_peers))

      nreq = 0
      self_r = 0
      do k = 1, n_send_peers
         peer = send_peers(k)
         cnt = send_cnt(k)
         if (cnt <= 0) cycle
         if (peer == p_iam_glb) then
            self_r = k
         else
            off = send_off(k)
            nreq = nreq + 1
            call MPI_Irecv(recv_buf(1, off + 1), nvars * cnt, MPI_DOUBLE_PRECISION, &
                           peer, 2102, p_comm_glb, reqs(nreq), ierr)
         end if
      end do

      self_s = 0
      do k = 1, n_recv_peers
         peer = recv_peers(k)
         cnt = recv_cnt(k)
         if (cnt <= 0) cycle
         if (peer == p_iam_glb) then
            self_s = k
         else
            off = recv_off(k)
            nreq = nreq + 1
            call MPI_Isend(colm_in(1, off + 1), nvars * cnt, MPI_DOUBLE_PRECISION, &
                           peer, 2102, p_comm_glb, reqs(nreq), ierr)
         end if
      end do

      if (self_s > 0 .and. self_r > 0) then
         cnt = recv_cnt(self_s)
         recv_buf(:, send_off(self_r) + 1 : send_off(self_r) + cnt) = &
            colm_in(:, recv_off(self_s) + 1 : recv_off(self_s) + cnt)
      end if

      if (nreq > 0) call MPI_Waitall(nreq, reqs(1:nreq), MPI_STATUSES_IGNORE, ierr)

      do i = 1, n_send_total
         mpas_out(:, send_local_idx(i)) = mpas_out(:, send_local_idx(i)) + recv_buf(:, i)
      end do
      deallocate(reqs, recv_buf)
   end subroutine colm_map_reverse_sum

   subroutine colm_map_finalize()
      if (allocated(colm_patch_ucell)) deallocate(colm_patch_ucell)
      if (allocated(saved_mpas_ids)) deallocate(saved_mpas_ids)
      if (allocated(send_peers)) deallocate(send_peers)
      if (allocated(send_off)) deallocate(send_off)
      if (allocated(send_cnt)) deallocate(send_cnt)
      if (allocated(send_local_idx)) deallocate(send_local_idx)
      if (allocated(recv_peers)) deallocate(recv_peers)
      if (allocated(recv_off)) deallocate(recv_off)
      if (allocated(recv_cnt)) deallocate(recv_cnt)
      colm_n_ucell = 0
      n_mpas_saved = 0
      n_send_peers = 0
      n_send_total = 0
      n_recv_peers = 0
      map_initialized = .false.
   end subroutine colm_map_finalize

end module mpas_colm_map
