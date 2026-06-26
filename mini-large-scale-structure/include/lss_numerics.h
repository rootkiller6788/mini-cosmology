/**
 * @file lss_numerics.h
 * @brief Numerical Methods for Large-Scale Structure Calculations
 *
 * Reference: Press, Teukolsky, Vetterling & Flannery (2007)
 *            "Numerical Recipes", 3rd Edition
 *
 * Knowledge coverage:
 *   L5: Simpson integration, Romberg integration, Gaussian quadrature,
 *       cubic spline interpolation, root finding, ODE integration
 */

#ifndef LSS_NUMERICS_H
#define LSS_NUMERICS_H

#include <stddef.h>

/* === L5: Adaptive Simpson Integration ===
 *
 * Computes integral_a^b f(x) dx with adaptive refinement
 * to achieve a requested relative accuracy.
 */

typedef double (*lss_integrand_1d)(double x, void *params);

/** Adaptive Simpson integration over [a, b].
 *  @param f       Integrand function f(x, params)
 *  @param params  User data passed to f
 *  @param a, b    Integration limits
 *  @param eps     Relative tolerance
 *  @param max_depth Maximum recursion depth
 *  @return Integral estimate
 */
double lss_integrate_simpson_adaptive(lss_integrand_1d f, void *params,
                                       double a, double b,
                                       double eps, int max_depth);

/** Fixed-step Simpson integration with n intervals (n must be even).
 *  Complexity: O(n).
 */
double lss_integrate_simpson_fixed(lss_integrand_1d f, void *params,
                                    double a, double b, int n);

/** Trapezoidal integration with n intervals. */
double lss_integrate_trapezoid(lss_integrand_1d f, void *params,
                                double a, double b, int n);

/* === L5: Romberg Integration ===
 *
 * Uses Richardson extrapolation on the trapezoidal rule
 * to achieve high accuracy with fewer function evaluations.
 */

/** Romberg integration over [a, b].
 *  @param f         Integrand
 *  @param params    User data
 *  @param a, b      Integration limits
 *  @param eps       Tolerance
 *  @param max_order Max extrapolation order
 *  @return Integral estimate
 */
double lss_integrate_romberg(lss_integrand_1d f, void *params,
                              double a, double b,
                              double eps, int max_order);

/* === L5: Integration over Logarithmic Interval ===
 *
 * For cosmological integrals, it is often optimal to integrate in log(k)
 * or log(1+z).  We provide utilities for log-spaced sampling.
 */

/** Generate n points logarithmically spaced between x_min and x_max.
 *  x[i] = x_min * (x_max/x_min)^{i/(n-1)}
 *  @param x    Output array (size n, pre-allocated)
 *  @param n    Number of points
 *  @param x_min, x_max Range
 */
void lss_logspace(double *x, int n, double x_min, double x_max);

/** Integrate f(x) over x in [x_min, x_max] using log-spaced Simpson rule.
 *  Integrand evaluated at n log-spaced points.
 */
double lss_integrate_log_simpson(lss_integrand_1d f, void *params,
                                  double x_min, double x_max, int n);

/* === L5: Cubic Spline Interpolation ===
 *
 * Natural cubic spline: given n points (x_i, y_i), construct a
 * piecewise cubic polynomial S(x) with:
 *   S(x_i) = y_i
 *   S''(x_0) = S''(x_{n-1}) = 0  (natural boundary)
 *   S, S', S'' continuous at knots
 */

typedef struct {
    int n;           /**< Number of knots */
    double *x;       /**< Knot positions (size n) */
    double *y;       /**< Function values (size n) */
    double *y2;      /**< Second derivatives (size n, computed) */
} LssSpline;

/** Construct a natural cubic spline.
 *  @param sp  Spline struct (sp->x, sp->y, sp->n must be set)
 *  @return 0 on success, -1 on error
 */
int lss_spline_init(LssSpline *sp);

/** Evaluate spline at point xp.
 *  @return S(xp)
 */
double lss_spline_eval(const LssSpline *sp, double xp);

/** Free spline internal storage. */
void lss_spline_free(LssSpline *sp);

/* === L5: Root Finding - Bisection Method ===
 *
 * Robust (but slow) root-finding for a continuous function f(x)
 * on an interval [a, b] where f(a)*f(b) < 0.
 */

typedef double (*lss_func_1d)(double x, void *params);

/** Bisection root finding.
 *  @param f       Function f(x, params)
 *  @param params  User data
 *  @param a, b    Bracket with f(a)*f(b) < 0
 *  @param eps     Tolerance in x
 *  @param max_iter Maximum iterations
 *  @return Root estimate
 */
double lss_root_bisection(lss_func_1d f, void *params,
                           double a, double b,
                           double eps, int max_iter);

/* === L5: Runge-Kutta 4th Order ODE Integrator ===
 *
 * For solving dy/dx = f(x, y).  Can be used for growth factor ODE,
 * background evolution, etc.
 */

typedef double (*lss_ode_rhs)(double x, const double *y, int n_eq, int eq_idx, void *params);

/** Single RK4 step: y_out = y_in + h * (k1 + 2k2 + 2k3 + k4)/6.
 *  @param n_eq   Number of equations
 *  @param h      Step size
 *  @param y_in   Input state [n_eq]
 *  @param y_out  Output state [n_eq]
 */
void lss_rk4_step(lss_ode_rhs f, double x, const double *y_in,
                   double *y_out, int n_eq, double h, void *params);

/** Integrate ODE from x0 to xf with adaptive step size control.
 *  @return Number of steps taken, or -1 on error
 */
int lss_rk4_adaptive(lss_ode_rhs f, void *params,
                      double *x, double *y, int n_eq,
                      double xf, double h0, double eps);

/* === L5: Special Functions === */

/** Complementary error function erfc(x).
 *  Uses Chebyshev approximation accurate to ~1e-12.
 */
double lss_erfc(double x);

/** Error function erf(x) = 1 - erfc(x). */
double lss_erf(double x);

/** Modified Bessel function I_0(x) for small arguments.
 *  (Used in von Mises distribution; applicable to peak statistics.)
 */
double lss_bessel_i0(double x);

#endif /* LSS_NUMERICS_H */
