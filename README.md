# Física Computacional en Fortran

Colección de cuatro proyectos de cálculo numérico y simulación física implementados en **Fortran 77** durante el Doble Grado en Física y Matemáticas (Universidad de Salamanca).

## Contenido

### 1. [Modelización de Datos y Técnicas de Fourier](01-fourier-modulacion-am/)
Transformada de Fourier Discreta (DFT) aplicada al análisis espectral de señales y comunicaciones AM.
- `Ejercicio1.f`: suma de dos señales sinusoidales y espectro de amplitud.
- `Ejercicio2.f`: modulación en amplitud (AM) y aparición de bandas laterales.
- `Ejercicio3.f`: demodulación coherente, filtrado paso bajo y reconstrucción temporal mediante DFT inversa.
- `Ejercicio4.f`: modulación AM en el rango audible (`fc = 440 Hz`, `fm = 5 Hz`) y elección de parámetros según Nyquist y resolución espectral.
- `informe.pdf`: memoria con gráficas y análisis de resultados.

### 2. [Simulación de Monte Carlo y Metropolis](02-monte-carlo-particulas/)
Simulación estocástica de partículas confinadas entre paredes duras bajo un campo gravitatorio.
- `Ejercicio1.f`: una partícula con criterio de Metropolis y estudio de la tasa de aceptación frente al paso `MCstep`.
- `Ejercicio2.f`: reestructuración con subrutinas, fase de precalentamiento y comparación de `ρ(z)` con la solución analítica (con y sin gravedad).
- `Ejercicio3.f`: extensión a múltiples partículas no interactuantes (`Npart = 10`).
- `Ejercicio4.f`: interacción de esferas duras y formación de capas al aumentar el número de partículas.
- `informe.pdf`: memoria con deducción analítica, trayectorias 3D y distribuciones de densidad.

### 3. [Ecuación de Schrödinger Radial — Potencial de Hulthén](03-schrodinger-hulthen/)
- `hulthen.f`: discretización en diferencias finitas como matriz tridiagonal simétrica (`N = 100000`) y diagonalización mediante **LAPACK (`DSTEVR`)** para `l = 0, 1, 2`. Normaliza las autofunciones de los estados ligados, calcula valores esperados (`<V>`, `<T>`, `<r>`, `<r^2>`) y valida los resultados frente a la solución exacta y el teorema de Feynman-Hellmann.

### 4. [Ecuación del Calor 2D — Método FTCS](04-calor-2d-ftcs/)
- `ftcs_calor2d.f`: simulación explícita por diferencias finitas (**FTCS**) de la evolución térmica de una habitación 2D (`2.5 × 2.5 m`) con paredes, aire interior y ventana (vidrio simple o doble acristalamiento). Usa media armónica para la conductividad en las interfases y calcula el paso temporal a partir del criterio de estabilidad.

## Compilación y ejecución

Se requiere `gfortran` (y `LAPACK`/`BLAS` para el proyecto 3).

```bash
# Proyectos 1, 2 y 4 (ejemplo)
gfortran 01-fourier-modulacion-am/Ejercicio1.f -o ejercicio1
./ejercicio1

# Proyecto 3 (requiere LAPACK y BLAS)
gfortran 03-schrodinger-hulthen/hulthen.f -llapack -lblas -o hulthen
./hulthen
```
