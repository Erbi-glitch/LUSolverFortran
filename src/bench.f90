program lu_bench
    use lu_solver
    use, intrinsic :: iso_c_binding, only: c_int
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    integer, parameter :: sizes(*) = [128, 256, 512]
    integer, parameter :: repeats = 5
    integer :: n, i, rep, rep2, idx, count_max, rate
    integer :: inner_reps
    integer(c_int) :: info
    integer(int64) :: t0, t1, best_naive, best_opt
    real(8), allocatable :: a(:, :), lu(:, :), b(:), x(:)
    integer, allocatable :: perm(:)
    real(8) :: scale

    call random_seed()
    write(*, '(A6,A16,A16,A10)') 'n', 'naive (s)', 'opt (s)', 'speedup'
    do idx = 1, size(sizes)
        n = sizes(idx)
        allocate(a(n, n), lu(n, n), b(n), x(n), perm(n))
        call random_number(a)
        a = a * 10.0d0
        do rep = 1, n
            a(rep, rep) = a(rep, rep) + real(n, 8)
        end do
        b = matmul(a, [(real(i, 8) / n, i = 1, n)])

        inner_reps = 1
        best_naive = huge(best_naive)
        best_opt = huge(best_opt)
        do rep = 1, repeats
            call lu_decompose_naive(a, int(n, c_int), lu, info)
            call lu_solve(lu, int(n, c_int), b, x)
            call system_clock(t0, count_max, rate)
            do rep2 = 1, inner_reps
                call lu_decompose_naive(a, int(n, c_int), lu, info)
                call lu_solve(lu, int(n, c_int), b, x)
            end do
            call system_clock(t1)
            best_naive = min(best_naive, t1 - t0)

            call lu_decompose_opt(a, int(n, c_int), lu, perm, info)
            call lu_solve_opt(lu, perm, int(n, c_int), b, x)
            call system_clock(t0, count_max, rate)
            do rep2 = 1, inner_reps
                call lu_decompose_opt(a, int(n, c_int), lu, perm, info)
                call lu_solve_opt(lu, perm, int(n, c_int), b, x)
            end do
            call system_clock(t1)
            best_opt = min(best_opt, t1 - t0)
        end do

        write(*, '(I6,F16.6,F16.6,F10.2)') n, &
            real(best_naive, 8) / rate, real(best_opt, 8) / rate, &
            real(best_naive, 8) / best_opt
        deallocate(a, lu, b, x, perm)
    end do
end program lu_bench
