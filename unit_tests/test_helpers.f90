module test_helpers
   use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
   use precision_mod, only: rp
   implicit none
   private
   public :: check_int, check_real, check_logical, check_str, check_true, test_report

   integer :: n_checks = 0
   integer :: n_failures = 0

contains

   subroutine check_int(actual, expected, message)
      integer, intent(in) :: actual, expected
      character(len=*), intent(in) :: message

      n_checks = n_checks + 1
      if (actual /= expected) then
         n_failures = n_failures + 1
         write (error_unit, '(a)') 'FAIL: '//message//' (expected ' &
            //itoa(expected)//', got '//itoa(actual)//')'
      end if
   end subroutine check_int

   subroutine check_real(actual, expected, message)
      real(rp), intent(in) :: actual, expected
      character(len=*), intent(in) :: message
      real(rp) :: tolerance

      n_checks = n_checks + 1
      tolerance = 1.0e-12_rp*max(1.0_rp, abs(expected))
      if (abs(actual - expected) > tolerance) then
         n_failures = n_failures + 1
         write (error_unit, '(a)') 'FAIL: '//message//' (expected ' &
            //rtoa(expected)//', got '//rtoa(actual)//')'
      end if
   end subroutine check_real

   subroutine check_logical(actual, expected, message)
      logical, intent(in) :: actual, expected
      character(len=*), intent(in) :: message

      n_checks = n_checks + 1
      if (actual .neqv. expected) then
         n_failures = n_failures + 1
         write (error_unit, '(a)') 'FAIL: '//message//' (expected ' &
            //ltoa(expected)//', got '//ltoa(actual)//')'
      end if
   end subroutine check_logical

   subroutine check_str(actual, expected, message)
      character(len=*), intent(in) :: actual, expected, message

      n_checks = n_checks + 1
      if (actual /= expected) then
         n_failures = n_failures + 1
         write (error_unit, '(a)') 'FAIL: '//message//' (expected "' &
            //trim(expected)//'", got "'//trim(actual)//'")'
      end if
   end subroutine check_str

   subroutine check_true(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      n_checks = n_checks + 1
      if (.not. condition) then
         n_failures = n_failures + 1
         write (error_unit, '(a)') 'FAIL: '//message
      end if
   end subroutine check_true

   subroutine test_report()
      write (output_unit, '(a,i0,a,i0)') 'checks: ', n_checks, ', failures: ', n_failures
      if (n_failures > 0) error stop 1
   end subroutine test_report

   function itoa(i) result(str)
      integer, intent(in) :: i
      character(len=:), allocatable :: str
      character(len=32) :: buffer

      write (buffer, '(i0)') i
      str = trim(buffer)
   end function itoa

   function rtoa(r) result(str)
      real(rp), intent(in) :: r
      character(len=:), allocatable :: str
      character(len=64) :: buffer

      write (buffer, '(g0)') r
      str = trim(buffer)
   end function rtoa

   function ltoa(l) result(str)
      logical, intent(in) :: l
      character(len=:), allocatable :: str

      if (l) then
         str = 'true'
      else
         str = 'false'
      end if
   end function ltoa
end module test_helpers
