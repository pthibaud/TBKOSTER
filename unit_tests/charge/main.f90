program main
   use charge_mod
   use atom_mod, only: atom
   use element_mod, only: element
   use lattice_mod, only: lattice
   use units_mod, only: units
   use precision_mod, only: rp
   use test_helpers
   implicit none

   type(units), target :: u
   type(element), target :: e
   type(lattice), target :: l_r, l_k
   type(atom), target :: a
   type(charge), target :: c
   integer :: ns

   call setup()

   do ns = 1, 4
      if (ns == 3) cycle
      a%ns = ns
      call a%calculate_spin()
      c%a => a
      c%e => a%e
      call c%initialize()
      print *, 'ns =', ns
      call test_charge_in(ns)
      call test_delta_and_updates()
   end do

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
      e%no_max = 3
      allocate (e%no(1))
      e%no(1) = 3
      allocate (e%o(1, 3))
      e%o(1, :) = (/1, 2, 5/)
      e%o2l = (/1, 2, 2, 2, 3, 3, 3, 3, 3/)
      allocate (e%os(1))
      e%os(1) = 'spd'
      allocate (e%q(1), e%q_s(1), e%q_p(1), e%q_d(1))
      e%q = 18.0_rp
      e%q_s = 2.0_rp
      e%q_p = 6.0_rp
      e%q_d = 10.0_rp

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

      a = atom(e, l_r, l_k)
      a%na = 1
      a%ntag = 1
      allocate (a%stag(1))
      a%stag = 1
      allocate (a%tag(1))
      a%tag = 'C 1'
      allocate (a%ia2ie(1))
      a%ia2ie = 1
      a%pbc = (/1, 1, 1/)
      a%k_spiral = 0.0_rp
      a%r_coord = 'cartesian'
      a%m_coord = 'spherical'
      allocate (a%r(1, 3), a%p(1, 3), a%m(1, 3))
      a%r = 0.0_rp
      a%p = 0.0_rp
      a%m(1, :) = (/0.8_rp, 0.4_rp, 0.1_rp/)
      allocate (a%m_pen(1, 3))
      a%m_pen = a%m
      allocate (a%lambda_pen(1))
      a%lambda_pen = 0.1_rp
      allocate (a%b_pen(1, 3))
      a%b_pen = 0.0_rp
      a%nn_max = 1
      allocate (a%nn(1), a%ian2ia(1, 1), a%rn(1, 1, 3))
      a%nn = 1
      a%ian2ia = 1
      a%rn = 0.0_rp
      a%nel = 18.0_rp
   end subroutine setup

   subroutine test_charge_in(ns)
      integer, intent(in) :: ns
      integer :: io

      call c%calculate_charge_in()

      select case (ns)
      case (1)
         call check_real(c%q_mul_in(1, 1, 0), 2.0_rp, 'ns=1: q_mul s')
         call check_real(c%q_mul_in(1, 2, 0), 6.0_rp, 'ns=1: q_mul p')
         call check_real(c%q_mul_in(1, 3, 0), 10.0_rp, 'ns=1: q_mul d')
         call check_real(real(c%rho_net_in(1, 1, 1, 1)), 2.0_rp, 'ns=1: rho_net s')
         call check_real(real(c%rho_net_in(1, 2, 2, 1)), 2.0_rp, 'ns=1: rho_net p')
         call check_real(real(c%rho_net_in(1, 3, 3, 1)), 2.0_rp, 'ns=1: rho_net d')
      case (2)
         call check_real(c%q_mul_in(1, 1, 0), 1.04_rp, 'ns=2: q_mul s up')
         call check_real(c%q_mul_in(1, 1, 1), 0.96_rp, 'ns=2: q_mul s down')
         call check_real(c%q_mul_in(1, 3, 0), 5.4_rp, 'ns=2: q_mul d up')
         call check_real(c%q_mul_in(1, 3, 1), 4.6_rp, 'ns=2: q_mul d down')
         call check_real(real(c%rho_net_in(1, 1, 1, 1)), 1.04_rp, 'ns=2: rho_net s up')
         call check_real(real(c%rho_net_in(1, 1, 1, 2)), 0.96_rp, 'ns=2: rho_net s down')
         call check_real(real(c%rho_net_in(1, 3, 3, 1)), 1.08_rp, 'ns=2: rho_net d up')
         call check_real(real(c%rho_net_in(1, 3, 3, 2)), 0.92_rp, 'ns=2: rho_net d down')
      case (4)
         call check_real(c%q_mul_in(1, 1, 0), 2.0_rp, 'ns=4: q_mul s')
         call check_real(c%q_mul_in(1, 2, 0), 6.0_rp, 'ns=4: q_mul p')
         call check_real(c%q_mul_in(1, 3, 0), 10.0_rp, 'ns=4: q_mul d')
         call check_real(norm2(c%q_mul_in(1, 1, 1:3)), 0.08_rp, 'ns=4: |m_s|')
         call check_real(norm2(c%q_mul_in(1, 2, 1:3)), 0.08_rp, 'ns=4: |m_p|')
         call check_real(norm2(c%q_mul_in(1, 3, 1:3)), 0.8_rp, 'ns=4: |m_d|')
         do io = 1, e%no_max
            call check_real(real(c%rho_net_in(1, io, io, 1) &
                                  + c%rho_net_in(1, io, io, 2)), 2.0_rp, &
                            'ns=4: rho_net trace')
            call check_real(abs(c%rho_net_in(1, io, io, 3) &
                                - conjg(c%rho_net_in(1, io, io, 4))), 0.0_rp, &
                            'ns=4: rho_net Hermitian')
         end do
      end select
   end subroutine test_charge_in

   subroutine test_delta_and_updates()
      c%q_mul_out = c%q_mul_in + 1.0_rp
      c%rho_net_out = c%rho_net_in + cmplx(1.0_rp, 0.0_rp, rp)

      call c%calculate_delta_q()
      call check_real(c%delta_q_mul, 1.0_rp, 'delta_q_mul')
      call check_real(c%delta_rho_net, 1.0_rp, 'delta_rho_net')
      call check_logical(c%is_converged(1.5_rp), .true., 'is_converged above')
      call check_logical(c%is_converged(0.5_rp), .false., 'is_converged below')

      call c%set_q_in_to_q_out()
      call check_real(maxval(abs(c%q_mul_in - c%q_mul_out)), 0.0_rp, 'set_q_in_to_q_out')

      call c%nullify_charge_out()
      call check_real(maxval(abs(c%q_mul_out)), 0.0_rp, 'nullify q_mul_out')
      call check_real(maxval(abs(c%rho_net_out)), 0.0_rp, 'nullify rho_net_out')

      call c%nullify_orbital_moment()
      call check_real(maxval(abs(c%om)), 0.0_rp, 'nullify om')
   end subroutine test_delta_and_updates
end program main
