program main
   use atom_mod
   use element_mod
   use lattice_mod
   use units_mod
   use precision_mod, only: rp
   use test_helpers
   implicit none

   type(units), target :: u
   type(element), target :: e
   type(lattice), target :: l_r, l_k
   type(atom), target :: obj

   call setup()

   call test_spin()
   call test_read_txt()
   call test_neighbours()
   call test_phase_factors()

   call test_report()

contains

   subroutine setup()
      u%energy = 'hau'
      u%length = 'hau'
      u%time = 'hau'
      u%mass = 'hau'

      e = element(u)
      allocate (e%symbol(1))
      e%symbol(1) = 'C'
      e%no_max = 1
      allocate (e%no(1))
      e%no(1) = 1
      allocate (e%o(1, 1))
      e%o(1, 1) = 1
      e%o2l = (/1, 2, 2, 2, 3, 3, 3, 3, 3/)
      allocate (e%os(1))
      e%os(1) = 's'
      allocate (e%q(1), e%q_s(1), e%q_p(1), e%q_d(1))
      e%q = 4.0_rp
      e%q_s = 4.0_rp
      e%q_p = 0.0_rp
      e%q_d = 0.0_rp

      l_r = lattice(u)
      l_k = lattice(u)
      l_r%v = reshape([1.0_rp, 0.0_rp, 0.0_rp, &
                       0.0_rp, 1.0_rp, 0.0_rp, &
                       0.0_rp, 0.0_rp, 1.0_rp], [3, 3])
      l_k%v = l_r%v
      l_r%vi = l_r%v
      l_r%vrec = l_r%v
      l_k%vi = l_k%v
      l_k%vrec = l_k%v

      obj = atom(e, l_r, l_k)
   end subroutine setup

   subroutine test_spin()
      obj%ns = 1
      call obj%calculate_spin()
      call check_int(obj%nsl, 1, 'ns=1: nsl')
      call check_int(obj%nsp, 1, 'ns=1: nsp')
      call check_int(obj%g_s, 2, 'ns=1: g_s')

      obj%ns = 2
      call obj%calculate_spin()
      call check_int(obj%nsl, 2, 'ns=2: nsl')
      call check_int(obj%nsp, 2, 'ns=2: nsp')
      call check_int(obj%g_s, 1, 'ns=2: g_s')

      obj%ns = 4
      call obj%calculate_spin()
      call check_int(obj%nsl, 1, 'ns=4: nsl')
      call check_int(obj%nsp, 2, 'ns=4: nsp')
      call check_int(obj%g_s, 1, 'ns=4: g_s')
   end subroutine test_spin

   subroutine test_read_txt()
      call obj%read_txt()

      call check_int(obj%ns, 2, 'read_txt: ns')
      call check_int(obj%na, 2, 'read_txt: na')
      call check_int(obj%ntag, 2, 'read_txt: ntag')
      call check_str(obj%tag(1), 'C 1', 'read_txt: tag(1)')
      call check_str(obj%tag(2), 'C 2', 'read_txt: tag(2)')
      call check_int(obj%pbc(1), 5, 'read_txt: default pbc')
      call check_real(obj%r(1, 1), 0.0_rp, 'read_txt: r(1,1)')
      call check_real(obj%r(2, 1), 0.5_rp, 'read_txt: r(2,1)')
      call check_real(obj%m(1, 1), 1.0_rp, 'read_txt: m(1,1)')
      call check_str(obj%m_coord, 'spherical', 'read_txt: internal m_coord')
      call check_real(obj%nel, 8.0_rp, 'read_txt: nel')
   end subroutine test_read_txt

   subroutine test_neighbours()
      real(rp) :: r_max
      character(len=3) :: neighbour_type

      r_max = 1.5_rp
      neighbour_type = 'nrl'
      call obj%calculate_neighbours(r_max, neighbour_type)

      call check_int(size(obj%nn), obj%na, 'neighbours: nn size')
      call check_true(obj%nn_max > 0, 'neighbours: nn_max > 0')
      call check_true(all(obj%nn > 0), 'neighbours: every atom has a neighbour')
   end subroutine test_neighbours

   subroutine test_phase_factors()
      complex(rp), allocatable :: c_k(:, :, :), dk_c_k(:, :, :, :)
      real(rp) :: k(3)

      k = (/0.1_rp, 0.2_rp, 0.3_rp/)
      c_k = obj%build_c_k(k)
      call check_int(size(c_k, 1), obj%na, 'c_k: atom dimension')
      call check_int(size(c_k, 2), obj%nn_max, 'c_k: neighbour dimension')
      call check_int(size(c_k, 3), obj%nsp, 'c_k: spin dimension')
      call check_real(maxval(abs(abs(c_k) - 1.0_rp)), 0.0_rp, 'c_k: unit modulus')

      dk_c_k = obj%build_dk_c_k(k)
      call check_int(size(dk_c_k, 1), 3, 'dk_c_k: cartesian dimension')
      call check_int(size(dk_c_k, 2), obj%na, 'dk_c_k: atom dimension')
      call check_int(size(dk_c_k, 4), obj%nsp, 'dk_c_k: spin dimension')
   end subroutine test_phase_factors
end program main
