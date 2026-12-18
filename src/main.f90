program lu_main
  use lu_solver
  implicit none
  integer, parameter :: n = 3
  real(8) :: a(n, n), b(n), x(n), lu(n, n), diag(n)
  integer :: perm(n), info, i

  ! Тестовая система:
  !  2x + 1y + 1z = 4
  !  4x + 3y + 3z = 10
  !  8x + 7y + 9z = 24
  ! Точное решение: x = 1, y = 1, z = 1
  a = reshape([2.0d0, 4.0d0, 8.0d0, &
               1.0d0, 3.0d0, 7.0d0, &
               1.0d0, 3.0d0, 9.0d0], [n, n])
  b = [4.0d0, 10.0d0, 24.0d0]

  call lu_decompose(a, n, lu, perm, diag, info)
  if (info /= 0) then
    write(*, '(A,I0)') 'Матрица вырождена, нулевой ведущий элемент на шаге: ', info
    stop 1
  end if

  call lu_solve(lu, diag, perm, n, b, x)

  write(*, '(A)') 'Решение системы A*x = b:'
  do i = 1, n
    write(*, '(A,I0,A,F0.10)') 'x(', i, ') = ', x(i)
  end do
end program lu_main
