
/**
 * @file lss_struct_impl.c
 * @brief Implementation of convenience functions that populate
 *        PowerSpectrumResult, HaloProperties, CorrelationResult,
 *        and BAOMeasurement structs.
 */
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "../include/lss_core.h"
#include "../include/lss_halo.h"
#include "../include/lss_correlation.h"
#include "../include/lss_models.h"

PowerSpectrumResult lss_power_spectrum_full(const CosmologicalParameters *cp,
                                             double k, double z, double A_s) {
    PowerSpectrumResult r;
    r.k = k;
    r.z = z;
    r.T_k = lss_transfer_EH98(cp, k);
    double k_piv = 0.05;
    r.P_primordial = 2.0 * M_PI * M_PI / (k * k * k)
                   * A_s * pow(k / k_piv, cp->n_s - 1.0);
    r.P_matter = lss_power_spectrum(cp, k, z, A_s);
    r.Delta2 = k * k * k * r.P_matter / (2.0 * M_PI * M_PI);
    double a = 1.0 / (1.0 + z);
    r.D_growth = lss_growth_factor_D(cp, a);
    return r;
}

HaloProperties lss_halo_properties_full(const CosmologicalParameters *cp,
                                         double M, double z, double A_s) {
    HaloProperties hp;
    hp.M = M;
    hp.z = z;
    hp.r_vir = lss_virial_radius(cp, M, z);
    hp.c = lss_concentration_Duffy(cp, M, z);
    hp.sigma_M = lss_sigma_M(cp, M, A_s);
    hp.b_PS = lss_bias_PS(cp, M, A_s);
    hp.b_ST = lss_bias_ST(cp, M, A_s);
    hp.dn_dM_PS = lss_mass_function_PS(cp, M, z, A_s);
    hp.dn_dM_ST = lss_mass_function_ST(cp, M, z, A_s);
    hp.rho_s = lss_nfw_rho_s(cp, M, z);
    return hp;
}

CorrelationResult lss_correlation_full(const CosmologicalParameters *cp,
                                        double r, double z, double A_s,
                                        double bias, double beta, double sigma_v) {
    CorrelationResult cr;
    cr.r = r;
    cr.z = z;
    cr.xi = lss_correlation_xi(cp, r, z, A_s);
    cr.wp = lss_wp_projected(cp, r, 40.0, z, A_s);
    double k_equiv = 2.0 * M_PI / r;
    cr.P_gg = lss_galaxy_power_spectrum(cp, k_equiv, z, A_s, bias);
    cr.P_0 = lss_rsd_monopole(cp, k_equiv, z, A_s, beta);
    cr.P_2 = lss_rsd_quadrupole(cp, k_equiv, z, A_s, beta);
    cr.P_4 = lss_rsd_hexadecapole(cp, k_equiv, z, A_s, beta);
    (void)sigma_v;  /* used in extended RSD models */
    return cr;
}

BAOMeasurement lss_bao_measurement_full(const CosmologicalParameters *cp, double z) {
    BAOMeasurement bm;
    bm.z = z;
    bm.D_M = lss_transverse_comoving_distance(cp, z);
    bm.D_H = 2997.92458 / cp->h / lss_efunc(cp, 1.0/(1.0+z));
    bm.D_V = lss_dilation_volume(cp, z);
    bm.r_drag = lss_sound_horizon_drag(cp);
    bm.alpha_par = bm.D_H / bm.r_drag;
    bm.alpha_perp = bm.D_M / bm.r_drag;
    bm.F_AP = lss_alcock_paczynski_F(cp, z);
    bm.t_age = lss_lookback_time(cp, z);
    return bm;
}
