module element_test_helpers
   use element_mod
   use units_mod
   implicit none
   type(units), target, save :: u
contains
   function make_element() result(obj)
      type(element) :: obj

      u%energy = 'hau'
      u%length = 'hau'
      u%time = 'hau'
      u%mass = 'hau'
      obj = element(u)
   end function make_element
end module element_test_helpers

program main
	print *
	!call test_constructor()
	!print *
	!call test_accessors()
	!print *
	call test_read_txt()
	print *
	call test_write_txt()
	print *
end program main

subroutine test_constructor()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_mod
	use element_test_helpers
	implicit none

	type(element) :: obj

	print *, "test_constructor()"
	print *, "obj = element(u)"
	print *, "obj%read_txt(file='in_element.txt')"
	print *, "obj%write_txt_formatted()"
	obj = make_element()
	call obj%read_txt(file='in_element.txt')
	call obj%write_txt_formatted(unit=output_unit)
end subroutine test_constructor

subroutine test_accessors()
	!use element_mod
	!implicit none

	!type(element) :: obj

	!print *, "test_accessors()"
end subroutine test_accessors

subroutine test_read_txt()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_mod
	use element_test_helpers
	implicit none

	type(element) :: obj

	print *, "test_read_txt()"
	print *, "obj%read_txt()"
	print *, "obj%write_txt_formatted()"
	obj = make_element()
	call obj%read_txt()
	call obj%write_txt_formatted(unit=output_unit)
end subroutine test_read_txt

subroutine test_write_txt()
	use, intrinsic :: iso_fortran_env, only: output_unit
	use element_mod
	use element_test_helpers
	implicit none

	type(element) :: obj

	print *, "test_write_txt()"
	print *, "obj = element(u)"
	print *, "obj%write_txt()"
	obj = make_element()
	call obj%read_txt(file='in_element.txt')
	call obj%write_txt(unit=output_unit)
end subroutine test_write_txt
