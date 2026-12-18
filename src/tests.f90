program lu_tests
    use lu_solver
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none
    integer, parameter :: n = 3
    real(8) :: a(n, n), b(n), x(n), lu(n, n)
    integer :: perm(n), failures
    integer(c_int) :: info

    failures = 0

    ! Тест 1: наивная реализация, система с точным решением (1, 1, 1)
    a = reshape([2.0d0, 1.0d0, 1.0d0, &
                 4.0d0, 3.0d0, 3.0d0, &
                 8.0d0, 7.0d0, 9.0d0], [n, n])
    b = matmul(a, [1.0d0, 1.0d0, 1.0d0])
    call lu_decompose_naive(a, n, lu, info)
    if (info /= 0) then
        write(*, '(A)') 'FAIL: naive decomposition reported singular matrix'
        failures = failures + 1
    end if
    call lu_solve(lu, n, b, x)
    if (maxval(abs(x - [1.0d0, 1.0d0, 1.0d0])) > 1.0d-12) then
        write(*, '(A,3F12.8)') 'FAIL: naive solve, x = ', x
        failures = failures + 1
    else
        write(*, '(A)') 'PASS: naive LU solve'
    end if

    ! Тест 2: оптимизированная реализация с pivoting, та же система
    call lu_decompose_opt(a, n, lu, perm, info)
    if (info /= 0) then
        write(*, '(A)') 'FAIL: opt decomposition reported singular matrix'
        failures = failures + 1
    end if
    call lu_solve_opt(lu, perm, n, b, x)
    if (maxval(abs(x - [1.0d0, 1.0d0, 1.0d0])) > 1.0d-12) then
        write(*, '(A,3F12.8)') 'FAIL: opt solve, x = ', x
        failures = failures + 1
    else
        write(*, '(A)') 'PASS: optimized LU solve (pivoting)'
    end if

    ! Тест 3: ведущий элемент на диагонали равен нулю (нужен pivoting)
    a(1, :) = 0.0d0
    a(1, 1) = 0.0d0
    a = reshape([0.0d0, 1.0d0, 2.0d0, &
                 1.0d0, 0.0d0, 3.0d0, &
                 4.0d0, 5.0d0, 0.0d0], [n, n])
    b = matmul(a, [1.0d0, 2.0d0, 3.0d0])
    call lu_decompose_opt(a, n, lu, perm, info)
    if (info /= 0) then
        write(*, '(A)') 'FAIL: opt decomposition on zero diagonal'
        failures = failures + 1
    end if
    call lu_solve_opt(lu, perm, n, b, x)
    if (maxval(abs(x - [1.0d0, 2.0d0, 3.0d0])) > 1.0d-12) then
        write(*, '(A,3F12.8)') 'FAIL: pivoting solve, x = ', x
        failures = failures + 1
    else
        write(*, '(A)') 'PASS: pivoting required by zero diagonal'
    end if

    ! Тест 4: вырожденная матрица должна быть обнаружена
    a = reshape([1.0d0, 2.0d0, 2.0d0, &
                 4.0d0, 8.0d0, 8.0d0, &
                 1.0d0, 2.0d0, 2.0d0], [n, n])
    call lu_decompose_opt(a, n, lu, perm, info)
    if (info == 0) then
        write(*, '(A)') 'FAIL: singular matrix not detected'
        failures = failures + 1
    else
        write(*, '(A)') 'PASS: singular matrix detected'
    end if

    if (failures /= 0) then
        write(*, '(A,I0)') 'TESTS FAILED: ', failures
        stop 1
    end if
    write(*, '(A)') 'All tests passed.'
end program lu_tests
