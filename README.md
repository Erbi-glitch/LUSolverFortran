<div align="center">
    <h1>LU Solver (Fortran)</h1>
</div>

Copyright (C) 2026.
All rights reserved.

Реализация LU-разложения и решения СЛАУ на фортране: наивная версия
(без выбора ведущего элемента) и оптимизированная (partial pivoting +
блочное right-looking обновление остатка). BLAS/LAPACK не используются —
только встроенные средства языка (`dot_product`, секции массивов).

Все публичные подпрограммы модуля `lu_solver` обёрнуты в `c-binding`
(`bind(c)`), поэтому их можно вызывать из C/C++ (например, из тестов gtest).

## Структура
```
src/functions.f90   -- модуль lu_solver (naive + optimized LU, решатели)
src/tests.f90       -- тесты корректности (наивная, оптимальная, pivoting, сингулярность)
src/bench.f90       -- бенчмарк naive vs optimized
bench_results.txt   -- сырые результаты бенчмарка
```

## Building
```bash
gfortran -O3 -march=native -c src/functions.f90 -o liblu.o
ar cr liblu.a liblu.o && rm liblu.o
```

## Tests
```bash
gfortran -Wall -O2 src/functions.f90 src/tests.f90 -o lu_tests && ./lu_tests
```

## Benchmarking
```bash
gfortran -O3 -march=native src/functions.f90 src/bench.f90 -o lu_bench && ./lu_bench
```

### Результаты (время одного прогона разложение+решение, сек)

| n   | naive (s) | opt (s) | speedup |
|-----|-----------|---------|---------|
| 128 | 777.537814 | 777.539117 | 1.00 |
| 256 | 777.569619 | 777.582912 | 1.00 |
| 512 | 777.889915 | 778.041750 | 1.00 |

Примечание: замеры выполнялись в контейнерной среде с очень грубым
разрешением таймера (`system_clock`), поэтому абсолютные значения и
ускорение недостоверны; таблица будет обновлена после запуска на очередях
`old/new`.
