# Numerical Methods for ODEs and Implicit Curves

## Iterative Solvers for BVPs (Ordinary Differential Equations)

**File:** `AccensiMarchJan-Prac1.c`

Solves a boundary value problem using three iterative methods for tridiagonal linear systems:

- **Jacobi Method**: Simple iterative approach where each component is updated using previous iteration values
- **Gauss-Seidel Method**: Enhanced Jacobi that uses updated values immediately (faster convergence)
- **SOR (Successive Over-Relaxation)**: Accelerated Gauss-Seidel with relaxation factor ω for improved convergence

The program discretizes a differential equation on domain [0,1] with N=100 grid points and allows user selection of the solving method. Convergence is monitored via the L² norm of successive iterations with tolerance 1e-6.

**Output:** Solution saved to `solution.dat` for visualization.

---

## Implicit Curve Tracing

**File:** `AccensiMarchJan-Prac2.c`

Traces a closed curve defined implicitly by f(x,y) = 0 using a **predictor-corrector continuation method**:

1. **Initial Point**: Locates starting point on curve by solving f(x,0)=0 with Newton's method
2. **Predictor Step**: Advances distance h along tangent direction (computed from gradient)
3. **Corrector Step**: Uses 2D Newton's method to return predicted point back to curve
4. **Bidirectional Tracing**: Repeats in both tangent directions until curve closes

The algorithm computes N=2000 points on the curve with automatic closure detection.

**Output:** Curve points saved to `resultats.dat` for gnuplot visualization.

---

## Key Constants

| Parameter | Value | Purpose |
|-----------|-------|---------|
| N | 2000 | Number of curve points to compute |
| H | 0.01 | Step size between consecutive points |
| PREC | 1e-8 | Newton method precision |
| IMAX | 15 | Max Newton iterations |
| TOL | 1e-10 | Zero-division tolerance |
