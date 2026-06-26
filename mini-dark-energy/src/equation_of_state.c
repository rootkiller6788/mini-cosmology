
#include "dark_energy_model.h"
#include <math.h>

double eos_cpl_dwda(double a, double wa) {
    (void)a;
    return -wa;
}

double eos_pivot_redshift(const cpl_params_t *cpl) {
    if (cpl->z_pivot > 0.0) return cpl->z_pivot;
    return 0.3;
}

double dark_energy_density_ratio(double a, const cosmology_params_t *p) {
    double w0 = p->w0, wa = p->wa;
    double exponent = -3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0);
    return exp(exponent);
}

double effective_w(double z, const cosmology_params_t *p) {
    double a = 1.0/(1.0+z);
    return p->w0 + p->wa * (1.0 - a);
}

double w_a_binned(double a, const double *w_i, const double *a_edges, int n_bins) {
    if (a <= a_edges[0]) return w_i[0];
    for (int i = 0; i < n_bins; i++) {
        if (a >= a_edges[i] && a < a_edges[i+1]) return w_i[i];
    }
    if (a >= a_edges[n_bins]) return w_i[n_bins-1];
    return w_i[0];
}

double eos_jbp(double a, double w0, double wa) {
    return w0 + wa * a * (1.0 - a);
}

double eos_ba(double z, double w0, double wa) {
    return w0 + wa * z * (1.0+z) / (1.0+z*z);
}

double eos_generalized_cpl(double a, double w0, double wa, double beta) {
    return w0 + wa * (1.0 - pow(a, beta));
}

double eos_logarithmic(double a, double w0, double wa) {
    return w0 + wa * log(a);
}

double eos_hannestad_mortsell(double a, double w_early, double w_late, double a_trans, double width) {
    double x = (a - a_trans)/width;
    double weight = 1.0/(1.0+exp(-x));
    return w_early + (w_late - w_early)*weight;
}


double w_evolution_rate(double a, double wa) {
    return -wa;
}

double pivot_redshift_from_fisher(double sigma_w0, double sigma_wa, double cov_w0_wa) {
    double num = -cov_w0_wa;
    double denom = sigma_wa*sigma_wa;
    if (fabs(denom) < 1e-60) return 0.0;
    return num/denom;
}

double w_pivot_value(double w0, double wa, double z_pivot) {
    double a_pivot = 1.0/(1.0+z_pivot);
    return w0 + wa*(1.0-a_pivot);
}

double eos_to_density_exponent(double a, double w0, double wa) {
    return -3.0*(1.0+w0+wa)*log(a) + 3.0*wa*(a-1.0);
}

double eos_average(double a1, double a2, const cosmology_params_t *p) {
    int n = 100; double da = (a2-a1)/n; double sum = 0.0;
    for (int i = 0; i <= n; i++) {
        double a = a1 + i*da;
        double w = p->w0 + p->wa*(1.0-a);
        sum += ((i==0||i==n)?1.0:(i%2==0?2.0:4.0))*w;
    }
    return sum*da/(3.0*(a2-a1));
}

int w_crosses_phantom(double a, double w0, double wa) {
    double w_a = eos_cpl(a, w0, wa);
    double w_a_next = eos_cpl(a+0.01, w0, wa);
    return (w_a + 1.0)*(w_a_next + 1.0) < 0 ? 1 : 0;
}

double eos_redshift_derivative(double z, double w0, double wa) {
    (void)w0;
    double a = 1.0/(1.0+z);
    return -wa * a*a;
}

void eos_grid_params(double *w0_grid, double *wa_grid, int n_w0, int n_wa, double w0_min, double w0_max, double wa_min, double wa_max) {
    for (int i = 0; i < n_w0; i++) {
        w0_grid[i] = w0_min + i*(w0_max-w0_min)/(n_w0-1.0);
    }
    for (int j = 0; j < n_wa; j++) {
        wa_grid[j] = wa_min + j*(wa_max-wa_min)/(n_wa-1.0);
    }
}
