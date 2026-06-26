
/**
 * @file lss_numerics.c
 * @brief Numerical Methods: Integration (Simpson, Romberg, log-spaced),
 *        Cubic Spline, Root Finding (Bisection), ODE (RK4),
 *        and Special Functions (erf, erfc, Bessel I0).
 *
 * Reference:
 *   Press, Teukolsky, Vetterling & Flannery (2007) "Numerical Recipes", 3rd Ed.
 *   Abramowitz & Stegun (1964) "Handbook of Mathematical Functions"
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/lss_numerics.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* =========================================================================
 * L5: Fixed-Step Simpson Integration
 *
 * Simpson's rule for n intervals (n must be even):
 *   integral = (h/3) * [f_0 + f_n + 4*sum_{odd} + 2*sum_{even}]
 *
 * Error ~ O(1/n^4) for smooth functions.
 * ========================================================================= */

double lss_integrate_simpson_fixed(lss_integrand_1d f, void *params,
                                    double a, double b, int n) {
    if (n < 2) n = 2;
    if (n % 2 != 0) n++;  /* ensure even */

    double h = (b - a) / n;
    double sum = f(a, params) + f(b, params);

    for (int i = 1; i < n; i++) {
        double x = a + i * h;
        double coeff = (i % 2 == 0) ? 2.0 : 4.0;
        sum += coeff * f(x, params);
    }

    return sum * h / 3.0;
}

/* =========================================================================
 * L5: Trapezoidal Integration
 *
 * integral = (h/2) * [f_0 + f_n + 2*sum_{i=1}^{n-1} f_i]
 *
 * Used as the base rule for Romberg extrapolation.
 * ========================================================================= */

double lss_integrate_trapezoid(lss_integrand_1d f, void *params,
                                double a, double b, int n) {
    if (n < 1) n = 1;
    double h = (b - a) / n;
    double sum = 0.5 * (f(a, params) + f(b, params));

    for (int i = 1; i < n; i++) {
        sum += f(a + i * h, params);
    }

    return sum * h;
}

/* =========================================================================
 * L5: Adaptive Simpson Integration
 *
 * Recursively subdivides the interval until the requested tolerance
 * is achieved.  Uses Simpson's rule on [a,b] and [a,m]+[m,b].
 *
 * S(a,b) = (h/6)*[f(a) + 4*f((a+b)/2) + f(b)]
 *
 * If |S(a,b) - S(a,m) - S(m,b)| < 15*eps, accept result.
 * Otherwise recurse on [a,m] and [m,b].
 * ========================================================================= */

static double adaptive_simpson_recursive(lss_integrand_1d f, void *params,
                                          double a, double b,
                                          double eps, int max_depth,
                                          double fa, double fb, double fm,
                                          double S_ab) {
    if (max_depth <= 0) return S_ab;

    double m = 0.5 * (a + b);
    double h = 0.5 * (b - a);
    double f_lm = f(a + 0.5 * h, params);
    double f_rm = f(m + 0.5 * h, params);

    double S_left = h / 6.0 * (fa + 4.0 * f_lm + fm);
    double S_right = h / 6.0 * (fm + 4.0 * f_rm + fb);
    double S_total = S_left + S_right;

    if (fabs(S_total - S_ab) < 15.0 * eps * fabs(S_ab) + 1e-15) {
        return S_total + (S_total - S_ab) / 15.0;
    }

    return adaptive_simpson_recursive(f, params, a, m, eps / 2.0,
                                       max_depth - 1, fa, fm, f_lm, S_left)
         + adaptive_simpson_recursive(f, params, m, b, eps / 2.0,
                                       max_depth - 1, fm, fb, f_rm, S_right);
}

double lss_integrate_simpson_adaptive(lss_integrand_1d f, void *params,
                                       double a, double b,
                                       double eps, int max_depth) {
    double fa = f(a, params);
    double fb = f(b, params);
    double m = 0.5 * (a + b);
    double fm = f(m, params);
    double h = b - a;
    double S_ab = h / 6.0 * (fa + 4.0 * fm + fb);

    return adaptive_simpson_recursive(f, params, a, b, eps,
                                       max_depth, fa, fb, fm, S_ab);
}

/* =========================================================================
 * L5: Romberg Integration
 *
 * Romberg integration uses Richardson extrapolation on the
 * trapezoidal rule to accelerate convergence:
 *
 *   R(n, 0) = trapezoid with 2^n intervals
 *   R(n, m) = (4^m * R(n, m-1) - R(n-1, m-1)) / (4^m - 1)
 *
 * The diagonal elements R(n,n) converge to the integral with
 * error O(h^{2n+2}) for smooth integrands.
 * ========================================================================= */

double lss_integrate_romberg(lss_integrand_1d f, void *params,
                              double a, double b,
                              double eps, int max_order) {
    if (max_order < 1) max_order = 1;
    if (max_order > 20) max_order = 20;

    double *R_prev = (double*)malloc((max_order + 1) * sizeof(double));
    double *R_curr = (double*)malloc((max_order + 1) * sizeof(double));
    if (!R_prev || !R_curr) {
        free(R_prev);
        free(R_curr);
        return 0.0;
    }

    /* R[0,0] = trapezoid with 1 interval */
    R_prev[0] = lss_integrate_trapezoid(f, params, a, b, 1);
    double result = R_prev[0];

    for (int n = 1; n <= max_order; n++) {
        int n_intervals = 1 << n;  /* 2^n */
        R_curr[0] = lss_integrate_trapezoid(f, params, a, b, n_intervals);

        for (int m = 1; m <= n; m++) {
            double four_m = pow(4.0, m);
            R_curr[m] = (four_m * R_curr[m-1] - R_prev[m-1]) / (four_m - 1.0);
        }

        double new_result = R_curr[n];
        if (fabs(new_result - result) < eps * fabs(new_result) + 1e-15 && n > 2) {
            result = new_result;
            break;
        }
        result = new_result;

        /* Swap */
        double *tmp = R_prev;
        R_prev = R_curr;
        R_curr = tmp;
    }

    free(R_prev);
    free(R_curr);
    return result;
}

/* =========================================================================
 * L5: Logarithmic Integration
 *
 * Integrating in log(x): integral f(x) dx = integral f(e^t) * e^t dt
 *
 * For a function sampled at log-spaced points, we use Simpson's
 * rule in t = ln(x) with the Jacobian e^t.
 * ========================================================================= */

void lss_logspace(double *x, int n, double x_min, double x_max) {
    if (n <= 0 || !x) return;
    if (n == 1) {
        x[0] = 0.5 * (x_min + x_max);
        return;
    }
    double ratio = pow(x_max / x_min, 1.0 / (n - 1.0));
    x[0] = x_min;
    for (int i = 1; i < n; i++) {
        x[i] = x[i-1] * ratio;
    }
}

double lss_integrate_log_simpson(lss_integrand_1d f, void *params,
                                  double ln_x_min, double ln_x_max, int n) {
    if (n < 4) n = 4;
    if (n % 2 != 0) n++;

    double dlnx = (ln_x_max - ln_x_min) / n;
    double sum = f(ln_x_min, params) + f(ln_x_max, params);

    for (int i = 1; i < n; i++) {
        double lnx = ln_x_min + i * dlnx;
        double coeff = (i % 2 == 0) ? 2.0 : 4.0;
        sum += coeff * f(lnx, params);
    }

    return sum * dlnx / 3.0;
}

/* =========================================================================
 * L5: Cubic Spline Interpolation
 *
 * Natural cubic spline: S''(x_0) = S''(x_{n-1}) = 0
 *
 * Algorithm:
 *   1. Solve tridiagonal system for y2[i] = S''(x_i):
 *      x_i+1 - x_i             x_i - x_i-1        y_i+1 - y_i   y_i - y_i-1
 *      ----------- * y2[i-1] + ----------- * y2[i] + ... = ----------- - -----------
 *          6                        3                x_i+1 - x_i   x_i - x_i-1
 *
 *   2. Evaluate S(x) for x in [x_i, x_i+1]:
 *      S(x) = A*y_i + B*y_i+1 + C*y2_i + D*y2_i+1
 *      where h = x_i+1 - x_i
 *            A = (x_i+1 - x) / h
 *            B = (x - x_i) / h
 *            C = (A^3 - A) * h^2 / 6
 *            D = (B^3 - B) * h^2 / 6
 * ========================================================================= */

int lss_spline_init(LssSpline *sp) {
    if (!sp || sp->n < 2 || !sp->x || !sp->y) return -1;

    int n = sp->n;
    sp->y2 = (double*)malloc(n * sizeof(double));
    if (!sp->y2) return -1;

    double *u = (double*)malloc(n * sizeof(double));
    if (!u) {
        free(sp->y2);
        sp->y2 = NULL;
        return -1;
    }

    /* Natural boundary: y2[0] = y2[n-1] = 0 */
    sp->y2[0] = 0.0;
    u[0] = 0.0;

    for (int i = 1; i < n - 1; i++) {
        double sig = (sp->x[i] - sp->x[i-1]) / (sp->x[i+1] - sp->x[i-1]);
        double p = sig * sp->y2[i-1] + 2.0;
        sp->y2[i] = (sig - 1.0) / p;
        u[i] = (sp->y[i+1] - sp->y[i]) / (sp->x[i+1] - sp->x[i])
             - (sp->y[i] - sp->y[i-1]) / (sp->x[i] - sp->x[i-1]);
        u[i] = (6.0 * u[i] / (sp->x[i+1] - sp->x[i-1]) - sig * u[i-1]) / p;
    }

    sp->y2[n-1] = 0.0;
    for (int i = n - 2; i >= 0; i--) {
        sp->y2[i] = sp->y2[i] * sp->y2[i+1] + u[i];
    }

    free(u);
    return 0;
}

double lss_spline_eval(const LssSpline *sp, double xp) {
    if (!sp || !sp->x || !sp->y || !sp->y2 || sp->n < 2) return 0.0;

    int n = sp->n;

    /* Binary search for interval */
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (sp->x[mid] > xp) hi = mid;
        else lo = mid;
    }

    double h = sp->x[hi] - sp->x[lo];
    if (h <= 0.0) return sp->y[lo];

    double a = (sp->x[hi] - xp) / h;
    double b = (xp - sp->x[lo]) / h;
    double h2_6 = h * h / 6.0;

    return a * sp->y[lo] + b * sp->y[hi]
         + ((a * a * a - a) * sp->y2[lo]
          + (b * b * b - b) * sp->y2[hi]) * h2_6;
}

void lss_spline_free(LssSpline *sp) {
    if (sp) {
        free(sp->y2);
        sp->y2 = NULL;
    }
}

/* =========================================================================
 * L5: Root Finding — Bisection Method
 *
 * Finds a root of f(x)=0 in [a,b] assuming f(a)*f(b) < 0.
 *
 * Halving the interval each iteration:
 *   c = (a + b) / 2
 *   if f(a)*f(c) < 0: b = c  else: a = c
 *
 * Convergence: guaranteed for continuous f.
 * Rate: linear (~1 bit per iteration).
 * ========================================================================= */

double lss_root_bisection(lss_func_1d f, void *params,
                           double a, double b,
                           double eps, int max_iter) {
    double fa = f(a, params);
    double fb = f(b, params);

    /* Check bracket */
    if (fa * fb > 0.0) {
        /* Try to find a valid bracket by expanding */
        double expand = 1.5;
        double a_new = a - expand * fabs(b - a);
        double b_new = b + expand * fabs(b - a);
        fa = f(a_new, params);
        fb = f(b_new, params);
        if (fa * fb > 0.0) return a;  /* give up */
        a = a_new;
        b = b_new;
    }

    double c = 0.5 * (a + b);
    for (int i = 0; i < max_iter; i++) {
        c = 0.5 * (a + b);
        double fc = f(c, params);

        if (fabs(fc) < 1e-15) break;
        if (fabs(b - a) < eps * (fabs(a) + fabs(b)) + 1e-15) break;

        if (fa * fc < 0.0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
    }
    return c;
}

/* =========================================================================
 * L5: Runge-Kutta 4th Order ODE Integration
 *
 * Single step: y_{n+1} = y_n + (h/6)*(k1 + 2k2 + 2k3 + k4)
 * where:
 *   k1 = f(x_n, y_n)
 *   k2 = f(x_n + h/2, y_n + h/2*k1)
 *   k3 = f(x_n + h/2, y_n + h/2*k2)
 *   k4 = f(x_n + h, y_n + h*k3)
 *
 * Adaptive step: estimate error from two half-steps vs one full step.
 *   Delta = |y_half - y_full| / (eps * (|y| + 1))
 * ========================================================================= */

void lss_rk4_step(lss_ode_rhs f, double x, const double *y_in,
                   double *y_out, int n_eq, double h, void *params) {
    double *k1 = (double*)malloc(4 * n_eq * sizeof(double));
    if (!k1) return;
    double *k2 = k1 + n_eq;
    double *k3 = k2 + n_eq;
    double *k4 = k3 + n_eq;

    double *y_tmp = (double*)malloc(n_eq * sizeof(double));
    if (!y_tmp) { free(k1); return; }

    /* k1 */
    for (int i = 0; i < n_eq; i++) {
        k1[i] = f(x, y_in, n_eq, i, params);
    }

    /* k2 */
    for (int i = 0; i < n_eq; i++) {
        y_tmp[i] = y_in[i] + 0.5 * h * k1[i];
    }
    for (int i = 0; i < n_eq; i++) {
        k2[i] = f(x + 0.5 * h, y_tmp, n_eq, i, params);
    }

    /* k3 */
    for (int i = 0; i < n_eq; i++) {
        y_tmp[i] = y_in[i] + 0.5 * h * k2[i];
    }
    for (int i = 0; i < n_eq; i++) {
        k3[i] = f(x + 0.5 * h, y_tmp, n_eq, i, params);
    }

    /* k4 */
    for (int i = 0; i < n_eq; i++) {
        y_tmp[i] = y_in[i] + h * k3[i];
    }
    for (int i = 0; i < n_eq; i++) {
        k4[i] = f(x + h, y_tmp, n_eq, i, params);
    }

    /* Final step */
    for (int i = 0; i < n_eq; i++) {
        y_out[i] = y_in[i] + (h / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
    }

    free(y_tmp);
    free(k1);
}

int lss_rk4_adaptive(lss_ode_rhs f, void *params,
                      double *x, double *y, int n_eq,
                      double xf, double h0, double eps) {
    if (h0 <= 0.0 || n_eq <= 0) return -1;

    double *y_full = (double*)malloc(n_eq * sizeof(double));
    double *y_half = (double*)malloc(n_eq * sizeof(double));
    double *y_tmp = (double*)malloc(n_eq * sizeof(double));
    if (!y_full || !y_half || !y_tmp) {
        free(y_full); free(y_half); free(y_tmp);
        return -1;
    }

    double h = h0;
    int n_steps = 0;
    int max_steps = 1000000;

    while (*x < xf && n_steps < max_steps) {
        if (*x + h > xf) h = xf - *x;
        if (h < 1e-15) break;

        /* Full step */
        lss_rk4_step(f, *x, y, y_full, n_eq, h, params);
        /* Two half-steps */
        lss_rk4_step(f, *x, y, y_tmp, n_eq, 0.5 * h, params);
        lss_rk4_step(f, *x + 0.5 * h, y_tmp, y_half, n_eq, 0.5 * h, params);

        /* Error estimate */
        double err = 0.0;
        for (int i = 0; i < n_eq; i++) {
            double diff = fabs(y_half[i] - y_full[i]);
            double scale = eps * (fabs(y[i]) + fabs(y_full[i]) + 1e-10);
            double ei = diff / scale;
            if (ei > err) err = ei;
        }

        if (err < 1.0) {
            /* Accept step */
            *x += h;
            for (int i = 0; i < n_eq; i++) {
                y[i] = y_half[i];
            }
            n_steps++;

            /* Increase step size */
            if (err < 0.1) h *= 2.0;
        } else {
            /* Reject step, decrease step size */
            h *= 0.5;
        }

        if (h > fabs(xf - *x) && *x + h > xf) {
            h = xf - *x;
        }
    }

    free(y_full);
    free(y_half);
    free(y_tmp);

    return n_steps;
}

/* =========================================================================
 * L5: Special Functions — erfc, erf, Bessel I0
 *
 * erfc(x): Complementary error function.
 * Uses Chebyshev fitting (Abramowitz & Stegun 7.1.28).
 *
 * erf(x) = 1 - erfc(x)
 *
 * Bessel I_0(x): Modified Bessel function of the first kind.
 * Uses polynomial approximation (Abramowitz & Stegun 9.8.1).
 * ========================================================================= */

double lss_erfc(double x) {
    /* Chebyshev fit for erfc (Abramowitz & Stegun 7.1.28) */
    double t = 1.0 / (1.0 + 0.5 * fabs(x));
    double t2 = t * t;
    double t3 = t2 * t;
    double t4 = t3 * t;
    double t5 = t4 * t;
    double t6 = t5 * t;
    double t7 = t6 * t;
    double t8 = t7 * t;
    double t9 = t8 * t;

    double p = 0.17087277e-9 * t9 - 0.82215223e-7 * t8
             + 0.17087277e-5 * t7 - 0.12811534e-4 * t6
             + 0.27868636e-3 * t5 - 0.18628806e-2 * t4
             + 0.96784656e-2 * t3 - 0.20551191e-1 * t2
             + 0.11235793    * t  + 0.3275911;

    double erfc_val = t * exp(-x * x - 0.3746541 + p);
    if (x < 0.0) erfc_val = 2.0 - erfc_val;
    return erfc_val;
}

double lss_erf(double x) {
    return 1.0 - lss_erfc(x);
}

double lss_bessel_i0(double x) {
    /* I_0 via polynomial approximation (A&S 9.8.1).
     * For |x| < 3.75, use polynomial. For larger |x|, use asymptotic expansion. */
    double ax = fabs(x);
    double result;

    if (ax < 3.75) {
        double t = x / 3.75;
        double t2 = t * t;
        result = 1.0 + 3.5156229 * t2
               + 3.0899424 * t2 * t2
               + 1.2067492 * t2 * t2 * t2
               + 0.2659732 * t2 * t2 * t2 * t2
               + 0.0360768 * t2 * t2 * t2 * t2 * t2
               + 0.0045813 * t2 * t2 * t2 * t2 * t2 * t2;
    } else {
        double t = 3.75 / ax;
        result = exp(ax) / sqrt(ax)
               * (0.39894228 + 0.01328592 * t
                  + 0.00225319 * t * t
                  - 0.00157565 * t * t * t
                  + 0.00916281 * t * t * t * t
                  - 0.02057706 * t * t * t * t * t
                  + 0.02635537 * t * t * t * t * t * t
                  - 0.01647633 * t * t * t * t * t * t * t
                  + 0.00392377 * t * t * t * t * t * t * t * t);
    }

    return result;
}
