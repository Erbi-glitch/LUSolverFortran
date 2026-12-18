Реализация LU-разложения и решения СЛАУ на фортране

## Building
```bash
gfortran -O3 -march=native -c src/functions.f90 -o liblu.o
ar cr liblu.a liblu.o && rm liblu.o
```
