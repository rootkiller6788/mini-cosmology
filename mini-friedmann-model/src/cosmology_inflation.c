#include "inflation.h"
#include "friedmann.h"
#include <math.h>
#include <string.h>

#define INFLATION_MPL2_RED (1.0/(8.0*M_PI))

double inflation_potential(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    switch (p->pot_type) {
    case INFLATION_POTENTIAL_QUADRATIC:
        return 0.5 * p->mass * p->mass * phi * phi;
    case INFLATION_POTENTIAL_QUARTIC:
        return 0.25 * p->lambda * phi * phi * phi * phi;
    case INFLATION_POTENTIAL_STAROBINSKY: {
        double x = exp(-sqrt(2.0/3.0) * phi);
        return p->V0 * (1.0 - x) * (1.0 - x);
    }
    case INFLATION_POTENTIAL_HILLTOP: {
        double r = phi / p->mu;
        if (fabs(r) >= 1.0) return 0.0;
        return p->V0 * (1.0 - pow(r, p->p));
    }
    case INFLATION_POTENTIAL_NATURAL:
        return p->V0 * (1.0 + cos(phi / p->f));
    case INFLATION_POTENTIAL_POWER_LAW:
        return p->V0 * exp(-p->lambda * phi);
    default: return 0.0;
    }
}

double inflation_potential_derivative(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double dphi = 1e-6 * (fabs(phi) + 1e-10);
    return (inflation_potential(p, phi + dphi) -
            inflation_potential(p, phi - dphi)) / (2.0 * dphi);
}

double inflation_potential_second_derivative(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double dphi = 1e-6 * (fabs(phi) + 1e-10);
    double Vp = inflation_potential(p, phi + dphi);
    double V0 = inflation_potential(p, phi);
    double Vm = inflation_potential(p, phi - dphi);
    return (Vp - 2.0 * V0 + Vm) / (dphi * dphi);
}

double inflation_slowroll_epsilon(const InflationParams *p, double phi) {
    if (!p) return 1.0;
    double V = inflation_potential(p, phi);
    if (fabs(V) < 1e-60) return 1e99;
    double dV = inflation_potential_derivative(p, phi);
    double ratio = dV / V;
    return 0.5 * INFLATION_MPL2_RED * ratio * ratio;
}

double inflation_slowroll_eta(const InflationParams *p, double phi) {
    if (!p) return 1e99;
    double V = inflation_potential(p, phi);
    if (fabs(V) < 1e-60) return 1e99;
    double ddV = inflation_potential_second_derivative(p, phi);
    return INFLATION_MPL2_RED * ddV / V;
}

double inflation_slowroll_xi2(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double dphi = 1e-4 * (fabs(phi) + 1e-8);
    double etap = inflation_slowroll_eta(p, phi + dphi);
    double etam = inflation_slowroll_eta(p, phi - dphi);
    double deta_dphi = (etap - etam) / (2.0 * dphi);
    double V = inflation_potential(p, phi);
    double dV = inflation_potential_derivative(p, phi);
    if (fabs(V) < 1e-60) return 0.0;
    double mpl4 = INFLATION_MPL2_RED * INFLATION_MPL2_RED;
    return mpl4 * (dV / V) * deta_dphi;
}

double inflation_efolds(const InflationParams *p,
                         double phi_start, double phi_end, int n_steps) {
    if (!p || n_steps < 10 || phi_start <= phi_end) return 0.0;
    int i;
    double dphi = (phi_start - phi_end) / (double)n_steps;
    double N = 0.0;
    for (i = 0; i < n_steps; i++) {
        double phi = phi_start - (i + 0.5) * dphi;
        double eps = inflation_slowroll_epsilon(p, phi);
        if (eps <= 0.0 || eps > 1.0) continue;
        N += dphi / sqrt(2.0 * eps * INFLATION_MPL2_RED);
    }
    return N;
}

double inflation_phi_star_from_efolds(const InflationParams *p,
                                       double N_target, double phi_end,
                                       int n_steps) {
    if (!p || N_target <= 0.0) return phi_end;
    double phi_lo = phi_end;
    double phi_hi = p->phi_initial;
    int i;
    for (i = 0; i < 60; i++) {
        double phi_mid = (phi_lo + phi_hi) / 2.0;
        double N = inflation_efolds(p, phi_mid, phi_end, n_steps);
        if (fabs(N - N_target) < 0.01) return phi_mid;
        if (N > N_target) phi_lo = phi_mid;
        else phi_hi = phi_mid;
    }
    return (phi_lo + phi_hi) / 2.0;
}

double inflation_efolds_from_reheating(double r, double V_star_over_V_end,
                                        double T_reh_GeV) {
    double N0 = 50.0;
    if (r > 1e-12) N0 += 0.25 * log(r / 0.01);
    if (V_star_over_V_end > 0.0) N0 += 0.25 * log(V_star_over_V_end);
    if (T_reh_GeV > 0.0) {
        double g_reh = 106.75;
        N0 -= (1.0/12.0) * log(g_reh);
        N0 += (1.0/3.0) * log(T_reh_GeV / 1e15);
    }
    return N0;
}

double inflation_scalar_spectral_index(const InflationParams *p, double phi) {
    if (!p) return 1.0;
    double eps = inflation_slowroll_epsilon(p, phi);
    double eta = inflation_slowroll_eta(p, phi);
    return 1.0 - 6.0 * eps + 2.0 * eta;
}

double inflation_tensor_scalar_ratio(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double eps = inflation_slowroll_epsilon(p, phi);
    if (eps < 0.0) return 0.0;
    return 16.0 * eps;
}

double inflation_scalar_amplitude(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double V = inflation_potential(p, phi);
    double eps = inflation_slowroll_epsilon(p, phi);
    if (eps <= 0.0 || V <= 0.0) return 0.0;
    return V / (24.0 * M_PI * M_PI * eps);
}

double inflation_running_spectral_index(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    double eps = inflation_slowroll_epsilon(p, phi);
    double eta = inflation_slowroll_eta(p, phi);
    double xi2 = inflation_slowroll_xi2(p, phi);
    return 16.0 * eps * eta - 24.0 * eps * eps - 2.0 * xi2;
}

double inflation_tensor_spectral_index(const InflationParams *p, double phi) {
    if (!p) return 0.0;
    return -2.0 * inflation_slowroll_epsilon(p, phi);
}

int inflation_compute_observables(const InflationParams *p,
                                   double phi,
                                   InflationObservables *obs) {
    if (!p || !obs) return -1;
    memset(obs, 0, sizeof(InflationObservables));
    obs->n_s   = inflation_scalar_spectral_index(p, phi);
    obs->r     = inflation_tensor_scalar_ratio(p, phi);
    obs->alpha_s = inflation_running_spectral_index(p, phi);
    obs->n_t   = inflation_tensor_spectral_index(p, phi);
    obs->A_s   = inflation_scalar_amplitude(p, phi);
    obs->N_star = inflation_efolds(p, phi, p->phi_end, 500);
    obs->delta_phi = fabs(phi - p->phi_end);
    return 0;
}

void inflation_params_init(InflationParams *p, InflationPotentialType t) {
    if (!p) return;
    memset(p, 0, sizeof(InflationParams));
    p->pot_type = t;
    switch (t) {
    case INFLATION_POTENTIAL_QUADRATIC:
        p->mass = 1e-5; p->phi_initial = 15.0; p->phi_end = sqrt(2.0); break;
    case INFLATION_POTENTIAL_STAROBINSKY:
        p->V0 = 1e-10; p->phi_initial = 6.0; p->phi_end = 0.0; break;
    case INFLATION_POTENTIAL_HILLTOP:
        p->V0 = 1e-10; p->mu = 10.0; p->p = 4.0;
        p->phi_initial = 0.5; p->phi_end = 1e-3; break;
    default:
        p->phi_initial = 15.0; p->phi_end = 1.0; break;
    }
}

void inflation_set_quadratic(InflationParams *p, double mass_Mpl) {
    if (!p) return;
    memset(p, 0, sizeof(InflationParams));
    p->pot_type = INFLATION_POTENTIAL_QUADRATIC;
    p->mass = mass_Mpl;
    p->phi_initial = 15.0;
    p->phi_end = sqrt(2.0);
}

void inflation_set_starobinsky(InflationParams *p, double V0) {
    if (!p) return;
    memset(p, 0, sizeof(InflationParams));
    p->pot_type = INFLATION_POTENTIAL_STAROBINSKY;
    p->V0 = V0;
    p->phi_initial = 6.0;
    p->phi_end = 0.0;
}

void inflation_set_hilltop(InflationParams *p, double V0, double mu, double pp) {
    if (!p) return;
    memset(p, 0, sizeof(InflationParams));
    p->pot_type = INFLATION_POTENTIAL_HILLTOP;
    p->V0 = V0;
    p->mu = mu;
    p->p = pp;
    p->phi_initial = mu * 0.5;
    p->phi_end = 1e-3;
}
