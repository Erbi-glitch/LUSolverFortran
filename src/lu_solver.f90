module lu_solver
  implicit none
contains

  ! LU-разложение матрицы A с выбором ведущего элемента по строке (partial pivoting).
  ! Результаты L и U хранятся в одной матрице lu:
  !   lu(i,j) = U(i,j) при j >= i, lu(i,j) = L(i,j) при j < i.
  ! diag - диагональ U (L имеет единицы на диагонали).
  ! perm - вектор перестановок строк.
  ! info = 0 - успех, info = k - нулевой k-й ведущий элемент (матрица вырождена).
  subroutine lu_decompose(a, n, lu, perm, diag, info)
    integer, intent(in) :: n
    real(8), intent(in) :: a(n, n)
    real(8), intent(out) :: lu(n, n), diag(n)
    integer, intent(out) :: perm(n), info
    integer :: i, j, k, pmax
    real(8) :: pivot, vmax, tmp

    info = 0
    lu = a
    perm = [(i, i = 1, n)]

    do k = 1, n
      ! Поиск строки с максимальным модулем элемента в столбце k
      pmax = k
      vmax = abs(lu(k, k))
      do i = k + 1, n
        if (abs(lu(i, k)) > vmax) then
          vmax = abs(lu(i, k))
          pmax = i
        end if
      end do

      if (vmax == 0.0d0) then
        info = k
        return
      end if

      ! Обмен строк
      if (pmax /= k) then
        do j = 1, n
          tmp = lu(k, j)
          lu(k, j) = lu(pmax, j)
          lu(pmax, j) = tmp
        end do
        tmp = real(perm(k), 8)
        perm(k) = perm(pmax)
        perm(pmax) = int(tmp)
      end if

      diag(k) = lu(k, k)

      ! Исключение нижних строк
      do i = k + 1, n
        pivot = lu(i, k) / lu(k, k)
        lu(i, k) = pivot
        do j = k + 1, n
          lu(i, j) = lu(i, j) - pivot * lu(k, j)
        end do
      end do
    end do
  end subroutine lu_decompose

  ! Решение системы A*x = b через LU-разложение с перестановками.
  ! Требуется предварительно выполненное lu_decompose.
  subroutine lu_solve(lu, diag, perm, n, b, x)
    integer, intent(in) :: n, perm(n)
    real(8), intent(in) :: lu(n, n), diag(n), b(n)
    real(8), intent(out) :: x(n)
    integer :: i, j

    ! Прямая подстановка L*y = P*b
    x = b(perm)
    do i = 2, n
      do j = 1, i - 1
        x(i) = x(i) - lu(i, j) * x(j)
      end do
    end do

    ! Обратная подстановка U*x = y
    do i = n, 1, -1
      do j = i + 1, n
        x(i) = x(i) - lu(i, j) * x(j)
      end do
      x(i) = x(i) / diag(i)
    end do
  end subroutine lu_solve

end module lu_solver
