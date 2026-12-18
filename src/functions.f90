module lu_solver
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    implicit none
    private
    public :: lu_decompose_naive, lu_solve, lu_decompose_opt, lu_solve_opt

contains
    ! ------------------------------------------------------------------
    ! Наивная реализация LU-разложения (без выбора ведущего элемента).
    ! Результат хранится в одной матрице lu:
    !   lu(i,j) = U(i,j) при j >= i, lu(i,j) = L(i,j) при j < i.
    ! info = 0 - успех, info = k - нулевой k-й ведущий элемент.
    ! ------------------------------------------------------------------
    subroutine lu_decompose_naive(matrix, n, lu, info) bind(c, name='lu_decompose_naive')
        integer(c_int), value, intent(in) :: n
        real(c_double), intent(in) :: matrix(n, n)
        real(c_double), intent(out) :: lu(n, n)
        integer(c_int), intent(out) :: info
        integer :: row, col, mid

        lu = matrix
        info = 0
        do mid = 1, n
            if (lu(mid, mid) == 0.0d0) then
                info = mid
                return
            end if
            do row = mid + 1, n
                lu(row, mid) = lu(row, mid) / lu(mid, mid)
                do col = mid + 1, n
                    lu(row, col) = lu(row, col) - lu(row, mid) * lu(mid, col)
                end do
            end do
        end do
    end subroutine lu_decompose_naive

    ! ------------------------------------------------------------------
    ! Оптимизированная реализация: LU с выбором ведущего элемента по
    ! строке (partial pivoting) и блочным (blocked, right-looking)
    ! обновлением остатка ранговыми обновлениями строк.
    ! Возвращает разложение в lu, вектор перестановок строк perm
    ! (1-based) и признак singularity.
    ! ------------------------------------------------------------------
    subroutine lu_decompose_opt(matrix, n, lu, perm, info) bind(c, name='lu_decompose_opt')
        integer(c_int), value, intent(in) :: n
        real(c_double), intent(in) :: matrix(n, n)
        real(c_double), intent(out) :: lu(n, n)
        integer(c_int), intent(out) :: perm(n), info
        integer, parameter :: block = 64
        integer :: top, mid, row, col, pmax, last
        real(8) :: vmax, tmp

        lu = matrix
        perm = [(row, row = 1, n)]
        info = 0

        do top = 1, n, block
            last = min(top + block - 1, n)
            do mid = top, last
                ! Поиск строки с максимальным модулем элемента в столбце mid
                pmax = mid
                vmax = abs(lu(mid, mid))
                do row = mid + 1, n
                    if (abs(lu(row, mid)) > vmax) then
                        vmax = abs(lu(row, mid))
                        pmax = row
                    end if
                end do
                if (vmax == 0.0d0) then
                    info = mid
                    return
                end if

                ! Обмен строк целиком (вместе с уже готовой частью L)
                if (pmax /= mid) then
                    do col = 1, n
                        tmp = lu(mid, col)
                        lu(mid, col) = lu(pmax, col)
                        lu(pmax, col) = tmp
                    end do
                    tmp = real(perm(mid), 8)
                    perm(mid) = perm(pmax)
                    perm(pmax) = int(tmp)
                end if

                ! Исключение текущего столбца для строк блока
                if (mid < n) then
                    lu(mid + 1:, mid) = lu(mid + 1:, mid) / lu(mid, mid)
                    do row = mid + 1, last
                        lu(row, mid + 1:) = lu(row, mid + 1:) &
                            - lu(row, mid) * lu(mid, mid + 1:)
                    end do
                end if
            end do

            ! Обновление trailing-блока строками уже готового L
            if (last < n) then
                do mid = top, last
                    do row = last + 1, n
                        lu(row, last + 1:) = lu(row, last + 1:) &
                            - lu(row, mid) * lu(mid, last + 1:)
                    end do
                end do
            end if
        end do
    end subroutine lu_decompose_opt

    ! ------------------------------------------------------------------
    ! Решение системы A*x = b по результатам lu_decompose_opt:
    ! прямая подстановка L*y = P*b, затем обратная подстановка U*x = y.
    ! ------------------------------------------------------------------
    subroutine lu_solve_opt(lu, perm, n, rhs, x) bind(c, name='lu_solve_opt')
        integer(c_int), value, intent(in) :: n
        integer(c_int), intent(in) :: perm(n)
        real(c_double), intent(in) :: lu(n, n), rhs(n)
        real(c_double), intent(out) :: x(n)
        integer :: row

        x = rhs(perm)
        do row = 2, n
            x(row) = x(row) - dot_product(lu(row, 1:row - 1), x(1:row - 1))
        end do
        do row = n, 1, -1
            if (row < n) x(row) = x(row) - dot_product(lu(row, row + 1:), x(row + 1:))
            x(row) = x(row) / lu(row, row)
        end do
    end subroutine lu_solve_opt

    ! ------------------------------------------------------------------
    ! Решение системы без перестановок (к наивному разложению).
    ! ------------------------------------------------------------------
    subroutine lu_solve(lu, n, rhs, x) bind(c, name='lu_solve')
        integer(c_int), value, intent(in) :: n
        real(c_double), intent(in) :: lu(n, n), rhs(n)
        real(c_double), intent(out) :: x(n)
        integer :: row

        x = rhs
        do row = 2, n
            x(row) = x(row) - dot_product(lu(row, 1:row - 1), x(1:row - 1))
        end do
        do row = n, 1, -1
            if (row < n) x(row) = x(row) - dot_product(lu(row, row + 1:), x(row + 1:))
            x(row) = x(row) / lu(row, row)
        end do
    end subroutine lu_solve
end module lu_solver
