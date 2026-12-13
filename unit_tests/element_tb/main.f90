module element_tb_test_helpers
   use element_tb_mod
   use units_mod
   implicit none
   type(units), target, save :: u
contains
   function make_element_tb() result(obj)
      type(element_tb) :: obj

      u%energy = 'hau'
      u%length = 'hau'
      u%time = 'hau'
      u%mass = 'hau'
      obj = element_tb(u)
   end function make_element_tb
end module element_tb_test_helpers

program main
	print *
	call test_constructor()
	print *
	call test_read_txt()
	print *
	call test_write_txt()
	print *
end program main

subroutine test_constructor()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_tb_mod
	use element_tb_test_helpers
	implicit none

	type(element_tb) :: obj

	print *, "test_constructor()"
	print *, "obj = element_tb(u)"
	print *, "obj%read_txt(file='in_element.txt')"
	print *, "obj%write_txt(unit=output_unit)"
	obj = make_element_tb()
	call obj%read_txt(file='in_element.txt')
	call obj%write_txt(unit=output_unit)
end subroutine test_constructor

subroutine test_read_txt()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_tb_mod
	use element_tb_test_helpers
	implicit none

	type(element_tb) :: obj

	print *, "test_read_txt()"
	print *, "obj%read_txt()"
	print *, "obj%write_txt(unit=output_unit)"
	obj = make_element_tb()
	call obj%read_txt(file='in_element.txt')
	call obj%write_txt(unit=output_unit)
end subroutine test_read_txt

subroutine test_write_txt()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_tb_mod
	use element_tb_test_helpers
	implicit none

	type(element_tb) :: obj

	print *, "test_write_txt()"
	print *, "obj = element_tb(u)"
	print *, "obj%write_txt(unit=output_unit)"
	obj = make_element_tb()
	call obj%read_txt(file='in_element.txt')
	call obj%write_txt(unit=output_unit)
end subroutine test_write_txt
