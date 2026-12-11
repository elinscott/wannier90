!-*- mode: F90 -*-!
!------------------------------------------------------------!
! Copyright (C) 2026 Wannier Developer Group                 !
!                                                            !
! This library is free software; you can redistribute it     !
! and/or modify it under the terms of the GNU Lesser General !
! Public License as published by the Free Software           !
! Foundation; either version 2.1 of the License, or (at your !
! option) any later version.                                 !
!                                                            !
! This library is distributed in the hope that it will be    !
! useful,but WITHOUT ANY WARRANTY; without even the implied  !
! warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR    !
! PURPOSE.  See the GNU Lesser General Public License for    !
! more details.                                              !
!                                                            !
! You should have received a copy of the GNU Lesser General  !
! Public License along with this library; if not, see        !
! <https://www.gnu.org/licenses/>.                           !
!                                                            !
! The webpage of the Wannier90 code is                       !
! <https://www.wannier.org>.                                 !
!                                                            !
! The Wannier90 code is hosted on GitHub                     !
! <https://github.com/wannier-developers/wannier90>          !
!------------------------------------------------------------!

program dlwf_getters
  ! Checks the library getters for dually localised WFs (dlwf_gamma > 0); see README.md

  use mpi
  use w90_library
  use w90_library_extra, only: overlaps

  implicit none

  real(8), parameter :: gamma = 0.47714d0, win_max = 24.d0
  complex(8), allocatable :: m_matrix(:, :, :, :), u_matrix(:, :, :), u_matrix_opt(:, :, :)
  integer, allocatable :: nnkp(:, :)
  real(8), allocatable :: eval(:, :), kpt(:, :), spreads(:), ecentres(:), espreads(:)
  real(8) :: uccart(3, 3), spatial, ftot, a
  integer :: ierr, iu, stdout, stderr, i, ib, ik, ika, ikb, ikc, nkabc(3), nb, nk, nn, nw
  type(lib_common_type) :: w90main

  nb = 12
  nw = 8
  nkabc = (/4, 4, 4/)
  nk = product(nkabc)
  a = 2.8258062938705995d0
  uccart = reshape((/-a, 0d0, a, 0d0, a, a, -a, a, 0d0/), (/3, 3/))

  allocate (eval(nb, nk))
  open (newunit=iu, file='gaas.eig', status='old')
  do ik = 1, nk
    do ib = 1, nb
      read (iu, *) i, i, eval(ib, ik)
    end do
  end do
  close (iu)

  allocate (kpt(3, nk))
  i = 0
  do ika = 0, nkabc(1) - 1
    do ikb = 0, nkabc(2) - 1
      do ikc = 0, nkabc(3) - 1
        i = i + 1
        kpt(:, i) = (/dble(ika)/nkabc(1), dble(ikb)/nkabc(2), dble(ikc)/nkabc(3)/)
      end do
    end do
  end do

  call mpi_init(ierr)
  call w90_get_fortran_stdout(stdout)
  call w90_get_fortran_stderr(stderr)

  call w90_set_option(w90main, 'kpoints', kpt)
  call w90_set_option(w90main, 'mp_grid', nkabc)
  call w90_set_option(w90main, 'num_bands', nb)
  call w90_set_option(w90main, 'num_wann', nw)
  call w90_set_option(w90main, 'unit_cell_cart', uccart)
  call w90_set_option(w90main, 'dis_froz_max', 14.0d0)
  call w90_set_option(w90main, 'dis_num_iter', 200)
  call w90_set_option(w90main, 'dis_win_max', win_max)
  call w90_set_option(w90main, 'exclude_bands', '1-5')
  call w90_set_option(w90main, 'iprint', 0)
  call w90_set_option(w90main, 'num_iter', 50)
  call w90_set_option(w90main, 'dlwf_gamma', gamma)
  call w90_set_comm(w90main, mpi_comm_world)
  call w90_input_setopt(w90main, 'gaas', stdout, stderr, ierr)
  call check(ierr == 0, 'w90_input_setopt')

  call w90_get_nn(w90main, nn, stdout, stderr, ierr)
  allocate (nnkp(nk, nn), m_matrix(nb, nb, nn, nk), u_matrix_opt(nb, nw, nk), u_matrix(nw, nw, nk))
  call w90_get_nnkp(w90main, nnkp, stdout, stderr, ierr)
  call w90_set_m_local(w90main, m_matrix)
  call w90_set_u_opt(w90main, u_matrix_opt)
  call overlaps(w90main, stdout, stderr, ierr)
  call check(ierr == 0, 'overlaps')
  call w90_set_eigval(w90main, eval)
  call w90_set_u_matrix(w90main, u_matrix)

  call w90_disentangle(w90main, stdout, stderr, ierr)
  call check(ierr == 0, 'w90_disentangle')
  call w90_wannierise(w90main, stdout, stderr, ierr)
  call check(ierr == 0, 'w90_wannierise')

  allocate (spreads(nw), ecentres(nw), espreads(nw))
  call w90_get_spreads(w90main, spreads)
  call w90_get_spatial_spread(w90main, spatial)
  call w90_get_energy_centres(w90main, ecentres)
  call w90_get_energy_spreads(w90main, espreads)
  ftot = w90main%omega%total

  write (stdout, '(a,3f18.10)') ' spatial, sum(energy spreads), omega%total:', spatial, sum(espreads), ftot
  call check(abs(spatial - sum(spreads)) < 1.d-8*spatial, 'spatial spread = sum of WF spreads')
  call check(abs(ftot - ((1 - gamma)*spatial + gamma*sum(espreads))) < 1.d-8*ftot, &
             'omega%total = (1-gamma)*spatial + gamma*sum(energy spreads)')
  call check(all(espreads >= 0.d0) .and. sum(espreads) > 0.d0, 'energy spreads non-negative')
  call check(all(ecentres >= minval(eval) .and. ecentres <= win_max), 'energy centres inside window')

  call mpi_finalize(ierr)

contains

  subroutine check(cond, what)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: what
    if (.not. cond) then
      write (stderr, *) 'FAILED: ', what
      error stop 1
    end if
    write (stdout, *) 'ok: ', what
  end subroutine check

end program dlwf_getters
