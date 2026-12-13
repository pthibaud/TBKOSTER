program main
   use hamiltonian_tb_mod
   use atom_tb_mod
   use element_tb_mod
   use charge_mod
   use lattice_mod
   use mesh_mod
   use units_mod
   use precision_mod, only: rp
   use string_mod, only: sl
   use test_helpers
   implicit none

   type(units), target :: u
   type(element_tb), target :: e_tb
   type(lattice), target :: l_r, l_k
   type(atom_tb), target :: a_tb
   type(charge), target :: q
   type(mesh), target :: k
   type(hamiltonian_tb) :: h

   call setup()

   call test_initialize()
   call test_projection()
   call test_d_projection()
   call test_add_delta_h_eei()
   call test_delta_v_lcn()
   call test_b_pen()
   call test_io()

   call test_report()

contains

   subroutine setup()
      u%energy = 'hau'
      u%length = 'hau'
      u%time = 'hau'
      u%mass = 'hau'

      e_tb = element_tb(u)
      e_tb%no_max = 3
      allocate (e_tb%no(1))
      e_tb%no(1) = 3
      allocate (e_tb%o(1, 3))
      e_tb%o(1, :) = (/1, 2, 5/)
      e_tb%o2l = (/1, 2, 2, 2, 3, 3, 3, 3, 3/)
      allocate (e_tb%os(1))
      e_tb%os(1) = 'spd'
      allocate (e_tb%q(1), e_tb%q_s(1), e_tb%q_p(1), e_tb%q_d(1))
      e_tb%q = 6.0_rp
      e_tb%q_s = 2.0_rp
      e_tb%q_p = 2.0_rp
      e_tb%q_d = 2.0_rp
      allocate (e_tb%u_lcn(1), e_tb%u_lcn_d(1))
      e_tb%u_lcn = 0.5_rp
      e_tb%u_lcn_d = 0.25_rp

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

      a_tb = atom_tb(e_tb, l_r, l_k)
      a_tb%na = 1
      a_tb%ns = 4
      call a_tb%calculate_spin()
      allocate (a_tb%ia2ie(1))
      a_tb%ia2ie = 1
      a_tb%nn_max = 1
      allocate (a_tb%nn(1), a_tb%ian2ia(1, 1))
      a_tb%nn = 1
      a_tb%ian2ia = 1
      allocate (a_tb%m(1, 3), a_tb%m_pen(1, 3))
      a_tb%m = 0.0_rp
      a_tb%m_pen(1, :) = (/0.5_rp, 0.0_rp, 0.0_rp/)
      allocate (a_tb%b_pen(1, 3), a_tb%lambda_pen(1))
      a_tb%b_pen = 0.0_rp
      a_tb%lambda_pen = 0.5_rp

      q%a => a_tb
      q%e => a_tb%e
      call q%initialize()

      k = mesh(l_r)

      h%u => a_tb%u
      h%e_tb => e_tb
      h%a_tb => a_tb
      h%q => q
      h%k => k
      call h%initialize()
   end subroutine setup

   subroutine test_initialize()
      call check_int(h%nh, 6, 'initialize: nh')
      call check_int(h%iaos2ih(1, 1, 1), 1, 'initialize: iaos2ih(1,1,1)')
      call check_int(h%iaos2ih(1, 1, 2), 2, 'initialize: iaos2ih(1,1,2)')
      call check_int(h%iaos2ih(1, 2, 1), 3, 'initialize: iaos2ih(1,2,1)')
      call check_int(h%iaos2ih(1, 2, 2), 4, 'initialize: iaos2ih(1,2,2)')
      call check_int(h%iaos2ih(1, 3, 1), 5, 'initialize: iaos2ih(1,3,1)')
      call check_int(h%iaos2ih(1, 3, 2), 6, 'initialize: iaos2ih(1,3,2)')
   end subroutine test_initialize

   subroutine test_projection()
      complex(rp), allocatable :: m_k(:, :)
      complex(rp) :: c_k(1, 1, 2)
      integer :: io1, io2

      c_k = cmplx(1.0_rp, 0.0_rp, rp)
      h%h_r = 0.0_rp
      do io1 = 1, 3
         do io2 = 1, 3
            h%h_r(1, 1, io1, io2) = io1*10.0_rp + io2
            h%h_r(1, 0, io1, io2) = 100.0_rp + io1*10.0_rp + io2
         end do
      end do

      m_k = h%build_projection_k(h%h_r, c_k, .false.)
      call check_real(real(m_k(1, 1)), 11.0_rp, 'projection: m_k(1,1) hopping')
      call check_real(real(m_k(2, 2)), 11.0_rp, 'projection: m_k(2,2) hopping')
      call check_real(real(m_k(1, 3)), 12.0_rp, 'projection: m_k(1,3) hopping')
      call check_real(real(m_k(2, 4)), 12.0_rp, 'projection: m_k(2,4) hopping')

      m_k = h%build_projection_k(h%h_r, c_k, .true.)
      call check_real(real(m_k(1, 1)), 122.0_rp, 'projection: m_k(1,1) on-site')
      call check_real(real(m_k(1, 3)), 124.0_rp, 'projection: m_k(1,3) on-site')
   end subroutine test_projection

   subroutine test_d_projection()
      complex(rp), allocatable :: d_m_k(:, :, :, :)
      complex(rp) :: c_k(1, 1, 2)
      real(rp) :: d_m_r(1, 0:1, 3, 3, 3)
      integer :: io1, io2, ix

      c_k = cmplx(1.0_rp, 0.0_rp, rp)
      d_m_r = 0.0_rp
      do ix = 1, 3
         do io1 = 1, 3
            do io2 = 1, 3
               d_m_r(1, 1, io1, io2, ix) = ix*(io1 + io2)
            end do
         end do
      end do

      d_m_k = h%build_d_projection_k(d_m_r, c_k)
      call check_real(real(d_m_k(1, 1, 1, 1)), 2.0_rp, 'd_projection: (1,1,1)')
      call check_real(real(d_m_k(1, 3, 1, 1)), 3.0_rp, 'd_projection: (1,3,1)')
      call check_real(real(d_m_k(3, 1, 1, 1)), 3.0_rp, 'd_projection: (3,1,1)')
      call check_real(real(d_m_k(2, 4, 1, 1)), 3.0_rp, 'd_projection: (2,4,1)')
      call check_real(real(d_m_k(1, 3, 2, 1)), 6.0_rp, 'd_projection: (1,3,2)')
   end subroutine test_d_projection

   subroutine test_add_delta_h_eei()
      complex(rp) :: h_k(6, 6)
      integer :: io1, io2, is

      h%delta_h_eei = cmplx(0.0_rp, 0.0_rp, rp)
      do is = 1, 4
         do io1 = 1, 3
            do io2 = 1, 3
               h%delta_h_eei(1, io1, io2, is) = cmplx(1000.0_rp*is + 10.0_rp*io1 + io2, 0.0_rp, rp)
            end do
         end do
      end do

      h_k = cmplx(0.0_rp, 0.0_rp, rp)
      call h%add_delta_h_eei(1, h_k)
      call check_real(real(h_k(1, 1)), 1011.0_rp, 'add_delta_h_eei: (1,1)')
      call check_real(real(h_k(2, 2)), 2011.0_rp, 'add_delta_h_eei: (2,2)')
      call check_real(real(h_k(1, 2)), 3011.0_rp, 'add_delta_h_eei: (1,2)')
      call check_real(real(h_k(2, 1)), 4011.0_rp, 'add_delta_h_eei: (2,1)')
   end subroutine test_add_delta_h_eei

   subroutine test_delta_v_lcn()
      q%q_mul_in = 0.0_rp
      q%q_mul_in(1, 1, 0) = 2.0_rp
      q%q_mul_in(1, 2, 0) = 3.0_rp
      q%q_mul_in(1, 3, 0) = 4.0_rp
      e_tb%q(1) = 5.0_rp
      e_tb%q_d(1) = 2.0_rp

      call h%calculate_delta_v_lcn()

      call check_real(real(h%delta_v_lcn(1, 1, 1)), 2.0_rp, 'delta_v_lcn: l=1, spin 1')
      call check_real(real(h%delta_v_lcn(1, 2, 1)), 2.0_rp, 'delta_v_lcn: l=2, spin 1')
      call check_real(real(h%delta_v_lcn(1, 3, 1)), 2.5_rp, 'delta_v_lcn: l=3, spin 1')
      call check_real(real(h%delta_v_lcn(1, 3, 2)), 2.5_rp, 'delta_v_lcn: l=3, spin 2')
   end subroutine test_delta_v_lcn

   subroutine test_b_pen()
      h%m_penalization = 'none'
      call h%calculate_b_pen()
      call check_real(maxval(abs(a_tb%b_pen)), 0.0_rp, 'b_pen: none')

      h%m_penalization = 'r'
      q%q_mul_in = 0.0_rp
      q%q_mul_in(1, 1, 1) = 1.0_rp
      a_tb%lambda_pen = 0.5_rp
      a_tb%m_pen(1, :) = (/0.5_rp, 0.0_rp, 0.0_rp/)
      call h%calculate_b_pen()
      call check_real(a_tb%b_pen(1, 1), -0.5_rp, 'b_pen: r, x')
      call check_real(a_tb%b_pen(1, 2), 0.0_rp, 'b_pen: r, y')
      call check_real(a_tb%b_pen(1, 3), 0.0_rp, 'b_pen: r, z')
   end subroutine test_b_pen

   subroutine test_io()
      open (20, file='in_hamiltonian_tb.txt', action='write')
      write (20, '(a)') '&hamiltonian_tb'
      write (20, '(a)') " e_e_interaction = 'stoner'"
      write (20, '(a)') " m_penalization = 'r,theta'"
      write (20, '(a)') ' /'
      close (20)

      call h%read_txt('in_hamiltonian_tb.txt')
      call check_str(h%e_e_interaction, 'stoner', 'read_txt: e_e_interaction')
      call check_str(h%m_penalization, 'r,theta', 'read_txt: m_penalization')

      call h%write_txt(unit=6)
      call h%write_txt_formatted(unit=6)
      call h%write_txt_formatted(unit=6, tag=.false., property=[character(len=sl) :: &
         'e_e_interaction', 'm_penalization', 'nh', 'ns'])

      open (20, file='in_hamiltonian_tb.txt', status='old')
      close (20, status='delete')
   end subroutine test_io
end program main
