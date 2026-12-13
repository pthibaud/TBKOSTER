program main
   use mixing_mod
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
   type(mixing) :: mx

   call setup()

   a%ns = 1
   call a%calculate_spin()
   c%a => a
   c%e => a%e
   call c%initialize()

   mx%e => c%e
   mx%a => c%a
   mx%q => c
   mx%alpha = 0.5_rp
   mx%n_init = 1
   mx%n_hist = 3

   call test_linear_mixing()
   call test_broyden_first_step()
   call test_vector_sizes()
   call test_namelist_io()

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
      a%m = 0.0_rp
      allocate (a%m_pen(1, 3))
      a%m_pen = 0.0_rp
      allocate (a%lambda_pen(1))
      a%lambda_pen = 0.0_rp
      allocate (a%b_pen(1, 3))
      a%b_pen = 0.0_rp
      a%nn_max = 1
      allocate (a%nn(1), a%ian2ia(1, 1), a%rn(1, 1, 3))
      a%nn = 1
      a%ian2ia = 1
      a%rn = 0.0_rp
      a%nel = 18.0_rp
   end subroutine setup

   subroutine reset_charges()
      call c%initialize()
      c%q_mul_in = 4.0_rp
      c%q_mul_out = 2.0_rp
      c%rho_net_in = cmplx(4.0_rp, 0.0_rp, rp)
      c%rho_net_out = cmplx(2.0_rp, 0.0_rp, rp)
   end subroutine reset_charges

   subroutine test_linear_mixing()
      mx%type = 'linear'
      mx%broyden_diagonal = .false.
      call mx%initialize_broyden()
      call reset_charges()

      call mx%mix(1)

      call check_real(c%q_mul_out(1, 1, 0), 3.0_rp, 'linear: q_mul')
      call check_real(real(c%rho_net_out(1, 1, 1, 1)), 3.0_rp, 'linear: rho_net')
   end subroutine test_linear_mixing

   subroutine test_broyden_first_step()
      mx%type = 'broyden'
      mx%broyden_diagonal = .false.
      call mx%initialize_broyden()
      call reset_charges()

      call mx%mix(1)

      call check_real(c%q_mul_out(1, 1, 0), 3.0_rp, 'broyden iter=1: q_mul')
      call check_real(real(c%rho_net_out(1, 1, 1, 1)), 3.0_rp, 'broyden iter=1: rho_net')
   end subroutine test_broyden_first_step

   subroutine test_vector_sizes()
      mx%broyden_diagonal = .true.
      call mx%initialize_broyden()
      call check_int(size(mx%vector, 1), 6, 'diagonal: vector length')

      mx%broyden_diagonal = .false.
      call mx%initialize_broyden()
      call check_int(size(mx%vector, 1), 12, 'full: vector length')
   end subroutine test_vector_sizes

   subroutine test_namelist_io()
      open (20, file='in_mixing.txt', action='write')
      write (20, '(a)') '&mixing'
      write (20, '(a)') " type = 'linear'"
      write (20, '(a)') ' alpha = 0.25'
      write (20, '(a)') ' n_init = 3'
      write (20, '(a)') ' n_hist = 4'
      write (20, '(a)') ' /'
      close (20)

      call mx%read_txt('in_mixing.txt')

      call check_str(mx%type, 'linear', 'read_txt: type')
      call check_real(mx%alpha, 0.25_rp, 'read_txt: alpha')
      call check_int(mx%n_init, 3, 'read_txt: n_init')
      call check_int(mx%n_hist, 4, 'read_txt: n_hist')

      open (20, file='in_mixing.txt', status='old')
      close (20, status='delete')
   end subroutine test_namelist_io
end program main
