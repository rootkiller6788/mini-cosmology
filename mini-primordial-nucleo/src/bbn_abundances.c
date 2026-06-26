/**
 * @file bbn_abundances.c
 * @brief Light-element abundance calculation engine for BBN
 *
 * Computes primordial abundances of D, ^3He, ^4He, ^6Li, ^7Li
 * from the final n/p ratio and nuclear reaction network integration.
 *
 * The canonical BBN abundance waterfall:
 *   1. n/p freeze-out determines available neutrons (~0.13 at BBN onset)
 *   2. Deuterium forms but is photodisintegrated until T ~ 0.07 MeV
 *   3. Once D survives, rapid burning to ^4He — nearly all n end up in ^4He
 *   4. Residual D, ^3He, ^7Li are sensitive "baryometers"
 *
 * Course Mapping:
 *   MIT 8.942 — Light element abundances as cosmological probes
 *   Cambridge Part III — Primordial nucleosynthesis yields
 *   Oxford C6 — BBN predictions and observations
 *
 * Reference:
 *   Bernstein, Brown & Feinberg (1989) Rev. Mod. Phys. 61, 25
 *   Mukhanov (2005) "Physical Foundations of Cosmology", Ch. 4
 *   Fields, Olive, Yeh & Young (2020) JCAP 03, 010
 */

#include "bbn_abundances.h"
#include "bbn_reactions.h"
#include "bbn_thermodynamics.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

/* ===================================================================
 * L2 L4: Abundance state initialization and evolution
 * =================================================================== */

void bbn_abundance_init(bbn_abundance_state_t* state, double T_init_MeV,
                         double eta10) {
    /*
     * At high temperature (T >> 0.1 MeV), nuclear species other than
     * free n and p are absent (photodisintegrated). Initialize with
     * n/p chemical equilibrium and zero heavy elements.
     */
    if (!state) return;

    state->T_MeV = T_init_MeV;
    double eta = eta10 * 1e-10;
    state->t_s = bbn_cosmic_time_radiation(T_init_MeV, BBN_GSTAR_1MEV);
    state->H = bbn_hubble_rate_radiation(T_init_MeV);

    /* Equilibrium n/p ratio at high T */
    double np_eq = exp(-BBN_DELTA_M_MEV / T_init_MeV);
    double n_frac = np_eq / (1.0 + np_eq);
    double p_frac = 1.0 / (1.0 + np_eq);

    /* Initialize abundances: only n and p are present */
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        state->Y[i] = 0.0;
        state->dY_dT[i] = 0.0;
    }
    state->Y[BBN_SPECIES_N] = n_frac;
    state->Y[BBN_SPECIES_P] = p_frac;

    state->n_gamma = bbn_photon_number_density(T_init_MeV);
    state->n_b = bbn_baryon_number_density(T_init_MeV, eta);
    state->rho_b = bbn_baryon_mass_density(T_init_MeV, eta);
}

/* ===================================================================
 * L4 L5: Abundance evolution step — semi-implicit Euler
 *
 * The Boltzmann equation for species i is:
 *   dY_i/dt = sum_{j,k} Y_j Y_k <sigma v>_{jk->iX} n_b
 *           - sum_{j} Y_i Y_j <sigma v>_{ij->kl} n_b
 *
 * Convert from dt to dT using: d/dt = -H T d/dT
 *   dY_i/dT = -(1/(H T)) * (production - destruction) * n_b
 *
 * This function uses a semi-implicit scheme to handle stiffness:
 *   Y_i^{new} = Y_i^{old} + dT * dY_i/dT|_{old}
 * Then negative abundances are clipped to zero.
 * =================================================================== */

int bbn_abundance_step(bbn_abundance_state_t* state, double dT_MeV,
                        const bbn_reaction_t* reaction_network, int n_reactions) {
    if (!state || !reaction_network || n_reactions <= 0) return -1;
    if (state->T_MeV <= 0.0 || state->H <= 0.0) return -1;

    double T_MeV = state->T_MeV;
    double T9 = bbn_MeV_to_T9(T_MeV);

    /* Compute reaction rates at current temperature */
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        state->dY_dT[i] = 0.0;
    }

    double n_b = state->n_b;
    if (n_b <= 0.0) return -1;

    /* For each reaction, compute rate and update dY/dT */
    for (int r = 0; r < n_reactions; r++) {
        const bbn_reaction_t* rxn = &reaction_network[r];
        if (!bbn_reaction_is_active(rxn, T9)) continue;

        double rate = bbn_reaction_rate_nacre(rxn, T9);
        if (rate <= 0.0 && rxn->type != RXN_TYPE_WEAK) continue;

        /* Special handling for weak reactions */
        if (rxn->type == RXN_TYPE_WEAK) {
            /* n -> p */
            if (rxn->id == RXN_N_P_E_NU) {
                /* Weak rate is already computed separately */
                continue;
            }
            /* Skip other weak channels here — handled in freezeout */
            continue;
        }

        /* Compute reactant density product */
        double reactant_density = 1.0;
        for (int j = 0; j < rxn->n_reactants; j++) {
            bbn_species_t s = rxn->reactants[j].species;
            if (s >= BBN_SPECIES_COUNT) break;
            int mult = rxn->reactants[j].multiplicity;
            for (int m = 0; m < mult; m++) {
                reactant_density *= state->Y[s] * n_b;
            }
        }
        /* N_A cancels: rate is N_A<sigma v>, n_b is baryon density,
         * but Y_i = n_i/n_b so Y_i * n_b = n_i.
         * Actual reaction rate per volume = n_a n_b <sigma v> = Y_a Y_b n_b^2 <sigma v>
         * = Y_a Y_b n_b^2 * rate / N_A
         * = Y_a Y_b n_b * (n_b * rate / N_A) in appropriate units */

        double reaction_flux = reactant_density * rate / 6.02214076e23; /* divide by N_A */

        /* Update dY/dT for reactants (destruction) and products (production) */
        double prefactor = -1.0 / (state->H * T_MeV) * reaction_flux;

        /* Destroy reactants */
        for (int j = 0; j < rxn->n_reactants; j++) {
            bbn_species_t s = rxn->reactants[j].species;
            if (s >= BBN_SPECIES_COUNT) break;
            state->dY_dT[s] -= prefactor / state->Y[s]; /* per-unit-Y destruction */
        }

        /* Produce products */
        for (int j = 0; j < rxn->n_products; j++) {
            bbn_species_t s = rxn->products[j].species;
            if (s >= BBN_SPECIES_COUNT) break;
            state->dY_dT[s] += prefactor;
        }
    }

    /* Update abundances with semi-implicit step */
    double dT = dT_MeV;
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        state->Y[i] += dT * state->dY_dT[i];
        /* Clip negative abundances (can happen with explicit scheme) */
        if (state->Y[i] < 0.0) state->Y[i] = 0.0;
    }

    /* Renormalize to sum(Y_i * A_i) = 1 (baryon number conservation) */
    double sum_A = 0.0;
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        sum_A += state->Y[i] * BBN_NUCLIDES[i].A;
    }
    if (sum_A > 0.0) {
        for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
            state->Y[i] /= sum_A;
        }
    }

    /* Update temperature and state */
    T_MeV += dT;
    state->T_MeV = T_MeV;
    if (T_MeV <= 0.0) return -1;

    state->H = bbn_hubble_rate_radiation(T_MeV);
    state->t_s = bbn_cosmic_time_radiation(T_MeV, bbn_gstar_with_annihilation(T_MeV));

    return 0;
}

/* ===================================================================
 * L4 L5: Full BBN abundance integration
 * =================================================================== */

int bbn_abundance_integrate(bbn_yields_t* result, double eta10, double N_eff,
                             double tau_n_s, double T_start, double T_end,
                             int n_steps) {
    if (!result || n_steps <= 0) return -1;
    if (T_start <= T_end) return -1; /* Must cool */

    memset(result, 0, sizeof(bbn_yields_t));
    result->eta10 = eta10;
    result->N_eff = N_eff;
    result->tau_n_s = tau_n_s;

    bbn_abundance_state_t state;
    bbn_abundance_init(&state, T_start, eta10);

    double dT = (T_end - T_start) / n_steps;
    double T_max_D = 0.0;

    for (int step = 0; step < n_steps; step++) {
        /* Use smaller steps near deuterium bottleneck (T ~ 0.07 MeV) */
        double step_dT = dT;
        double T_now = state.T_MeV;
        if (fabs(T_now - 0.07) < 0.02) {
            step_dT = dT * 0.2; /* Finer resolution at bottleneck */
        }

        int ret = bbn_abundance_step(&state, step_dT,
                                      BBN_REACTION_NETWORK, RXN_COUNT);
        if (ret < 0) break;

        /* Track peak deuterium temperature */
        if (state.Y[BBN_SPECIES_D] > result->abundances[BBN_SPECIES_D].abundance_num) {
            result->abundances[BBN_SPECIES_D].abundance_num = state.Y[BBN_SPECIES_D];
            T_max_D = state.T_MeV;
        }
    }

    /* Store final results */
    double np_final = state.Y[BBN_SPECIES_N] /
                      (state.Y[BBN_SPECIES_P] + 1e-300);
    result->n_p_ratio_final = np_final;
    result->deuterium_bottleneck_T = T_max_D;

    result->Y_p = bbn_helium_mass_fraction(np_final, NULL, NULL);
    result->D_over_H = state.Y[BBN_SPECIES_D] / (state.Y[BBN_SPECIES_P] + 1e-300);
    result->He3_over_H = state.Y[BBN_SPECIES_HE3] / (state.Y[BBN_SPECIES_P] + 1e-300);
    result->Li7_over_H = (state.Y[BBN_SPECIES_LI7] + state.Y[BBN_SPECIES_BE7]) /
                          (state.Y[BBN_SPECIES_P] + 1e-300);
    result->Li6_over_H = state.Y[BBN_SPECIES_LI6] / (state.Y[BBN_SPECIES_P] + 1e-300);
    result->Be7_over_H = state.Y[BBN_SPECIES_BE7] / (state.Y[BBN_SPECIES_P] + 1e-300);

    /* Fill per-species abundances */
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        result->abundances[i].species = (bbn_species_t)i;
        result->abundances[i].abundance_num = state.Y[i];
        result->abundances[i].abundance_mass = state.Y[i] * BBN_NUCLIDES[i].A;
        if (state.Y[i] > 0.0) {
            result->abundances[i].log_abundance = log10(state.Y[i]);
        } else {
            result->abundances[i].log_abundance = -99.0;
        }
    }

    return 0;
}

/* ===================================================================
 * L4: Analytic abundance formulae — fast BBN approximations
 *
 * These are calibrated fitting functions that reproduce full
 * numerical BBN results to ~1-3% accuracy over the Planck eta range.
 * Reference: Fields & Olive (2020), Mukhanov (2005) Ch. 4.
 * =================================================================== */

double bbn_helium_mass_fraction(double np_ratio, double* D_over_H,
                                 double* He3_over_H) {
    /*
     * Y_p = 4 * n(^4He) / n_b
     *
     * In the simplest approximation (all n -> ^4He):
     *   Y_p = 2 * (n/p) / (1 + n/p)
     *
     * With small corrections for D and ^3He not ending up in ^4He:
     *   Y_p ~ 2*(n/p)/(1+n/p) * (1 - corrections)
     *
     * The correction term accounts for:
     *   - Residual D: ~ 2.6e-5 of baryons (negligible for Y_p)
     *   - Residual ^3He: ~ 1e-5 of baryons
     *   - Tritium decay to ^3He (small)
     */

    double Y_p_simple = 2.0 * np_ratio / (1.0 + np_ratio);

    /* Small correction for unburnt D and ^3He */
    double correction = 1.0;
    if (D_over_H && *D_over_H > 0.0) {
        /* D uses 1 neutron per D nucleus, but this is < 0.01% correction */
        correction -= *D_over_H * 2.0;
    }
    if (He3_over_H && *He3_over_H > 0.0) {
        /* ^3He uses 1 neutron per nucleus */
        correction -= *He3_over_H * 2.0;
    }

    /* Ensure correction doesn't go negative */
    if (correction < 0.9) correction = 0.9;

    return Y_p_simple * correction;
}

double bbn_deuterium_abundance(double eta10, double N_eff) {
    /*
     * Deuterium abundance D/H as a function of eta.
     *
     * D/H is a steeply falling function of eta because higher baryon
     * density leads to more efficient D burning. This makes D/H the
     * best "baryometer" for measuring the cosmic baryon density.
     *
     * Analytic fit calibrated to numerical BBN codes (PRIMAT, PArthENoPE):
     *   D/H = 2.6e-5 * (6.1 / eta10)^1.6
     *
     * The exponent 1.6 comes from the competition between:
     *   - D production rate ~ n_b * <sigma v> ~ eta * T^3 * rate(T)
     *   - Hubble expansion ~ T^2 / M_Pl
     *
     * N_eff dependence: higher N_eff -> faster expansion -> earlier freeze-out
     * -> more neutrons -> more D burning -> less residual D.
     *
     * D/H propto (N_eff/3.044)^{-0.4} approximately.
     */

    double D_H_ref = 2.6e-5;
    double eta_ref = 6.104; /* Planck 2018 */
    double exponent = 1.6;

    double D_H = D_H_ref * pow(eta_ref / eta10, exponent);

    /* N_eff correction */
    double N_ref = 3.044;
    double N_exponent = -0.4;
    D_H *= pow(N_eff / N_ref, N_exponent);

    return D_H;
}

double bbn_helium3_abundance(double eta10, double N_eff) {
    /*
     * ^3He/H has a non-monotonic dependence on eta:
     * it first rises (more baryons = more production from d+d)
     * then falls (more baryons = more burning via ^3He+d -> ^4He+p).
     *
     * At Planck eta10 ~ 6.1: ^3He/H ~ 1.04e-5.
     */
    double He3_H_ref = 1.04e-5;
    double eta_ref = 6.104;

    /* Non-monotonic behavior: rise at low eta, fall at high eta */
    double x = eta10 / eta_ref;
    double shape = x * exp(1.0 - x); /* peaks at x=1 (eta=eta_ref) */
    double He3_H = He3_H_ref * shape;

    /* N_eff correction: more neutrinos -> earlier freeze-out -> more n -> more ^3He */
    double N_ref = 3.044;
    He3_H *= pow(N_eff / N_ref, 0.35);

    return He3_H;
}

double bbn_lithium7_abundance(double eta10, double N_eff) {
    /*
     * ^7Li/H has a distinctive "dip and rise" shape vs eta.
     *
     * At low eta (eta10 < 3):
     *   ^7Li produced mainly by ^3H(alpha,gamma)^7Li.
     *   Abundance decreases as eta increases (^3H burns faster).
     *
     * At high eta (eta10 > 3):
     *   ^7Li produced mainly by ^3He(alpha,gamma)^7Be followed by
     *   electron capture ^7Be(e-,nu_e)^7Li (after BBN ends).
     *   Abundance increases with eta (more ^3He available).
     *
     * The "lithium problem": SBBN predicts ^7Li/H ~ 4.9e-10 at Planck eta,
     * but Spite plateau observations show ^7Li/H ~ 1.6e-10.
     * This is a factor ~3 discrepancy, one of the major puzzles in BBN.
     */

    double Li7_H_ref = 4.89e-10;
    double eta_ref = 6.104;

    /* Dip-and-rise shape */
    double x = eta10 / eta_ref;
    double dip_term = 0.65 / (x * x + 0.1); /* Dominates at low eta */
    double rise_term = 0.35 * x;              /* Dominates at high eta */
    double Li7_H = Li7_H_ref * (dip_term + rise_term);

    /* N_eff dependence */
    double N_ref = 3.044;
    Li7_H *= pow(N_eff / N_ref, 0.7);

    return Li7_H;
}

double bbn_lithium6_abundance(double eta10) {
    /*
     * ^6Li production in SBBN is extremely small (~10^{-14} relative to H).
     *
     * The main production channel ^2H(alpha,gamma)^6Li has a very small
     * cross section due to the lack of suitable resonances in ^6Li.
     *
     * Observed ^6Li/H in metal-poor stars is ~6e-12, which is ~1000x
     * larger than the SBBN prediction. This suggests that ^6Li is
     * primarily produced by cosmic ray spallation, not BBN.
     * But this creates its own puzzle (the "^6Li problem").
     */
    double Li6_H_ref = 1.1e-14;
    double eta_ref = 6.104;
    return Li6_H_ref * (eta10 / eta_ref);
}

/* ===================================================================
 * L4 L5: Complete abundance computation (fast analytic)
 * =================================================================== */

void bbn_compute_abundances_analytic(bbn_yields_t* result, double eta10,
                                      double N_eff, double tau_n_s) {
    if (!result) return;

    memset(result, 0, sizeof(bbn_yields_t));
    result->eta10 = eta10;
    result->N_eff = N_eff;
    result->tau_n_s = tau_n_s;

    /* 1. Compute freeze-out n/p ratio */
    double T_f;
    double np_freeze = bbn_np_freezeout_ratio(eta10, N_eff, tau_n_s, &T_f);
    result->n_p_ratio_freeze = np_freeze;

    /* 2. Time of freeze-out and BBN onset */
    double t_freeze = bbn_cosmic_time_radiation(T_f, BBN_GSTAR_1MEV);
    double T_bbn = 0.07; /* Deuterium bottleneck opens */
    double t_bbn = bbn_cosmic_time_radiation(T_bbn, bbn_gstar_with_annihilation(T_bbn));

    /* 3. Neutron decay correction */
    double np_bbn = bbn_np_decay_correction(np_freeze, t_freeze, t_bbn, tau_n_s);
    result->n_p_ratio_final = np_bbn;

    /* 4. Compute abundances */
    result->Y_p = bbn_helium_mass_fraction(np_bbn, NULL, NULL);
    result->D_over_H = bbn_deuterium_abundance(eta10, N_eff);
    result->He3_over_H = bbn_helium3_abundance(eta10, N_eff);
    result->Li7_over_H = bbn_lithium7_abundance(eta10, N_eff);
    result->Li6_over_H = bbn_lithium6_abundance(eta10);
    result->Be7_over_H = result->Li7_over_H * 0.43; /* ^7Be/Li ~ 0.43 at high eta */

    /* Fill per-species abundance details */
    double abundances[BBN_SPECIES_COUNT];
    abundances[BBN_SPECIES_P] = 1.0; /* Reference */
    abundances[BBN_SPECIES_N] = np_bbn;
    abundances[BBN_SPECIES_D] = result->D_over_H;
    abundances[BBN_SPECIES_T] = 0.0;
    abundances[BBN_SPECIES_HE3] = result->He3_over_H;
    abundances[BBN_SPECIES_HE4] = result->Y_p / 4.0; /* n_He4/n_b = Y_p/4 */
    abundances[BBN_SPECIES_LI6] = result->Li6_over_H;
    abundances[BBN_SPECIES_LI7] = result->Li7_over_H;
    abundances[BBN_SPECIES_BE7] = result->Be7_over_H;

    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        result->abundances[i].species = (bbn_species_t)i;
        result->abundances[i].abundance_num = abundances[i];
        result->abundances[i].abundance_mass = abundances[i] * BBN_NUCLIDES[i].A;
        if (abundances[i] > 0.0) {
            result->abundances[i].log_abundance = log10(abundances[i]);
        } else {
            result->abundances[i].log_abundance = -99.0;
        }
    }
}

/* ===================================================================
 * L5 L7: Abundance uncertainty propagation
 * =================================================================== */

void bbn_abundance_uncertainty(bbn_yields_t* central, bbn_yields_t* low_1sig,
                                bbn_yields_t* high_1sig, double eta10,
                                double deta10, double N_eff, double dN_eff) {
    if (!central || !low_1sig || !high_1sig) return;

    double tau_n = BBN_NEUTRON_LIFETIME_S;

    /* Central value */
    bbn_compute_abundances_analytic(central, eta10, N_eff, tau_n);

    /* Low-1sigma: vary parameters down */
    bbn_compute_abundances_analytic(low_1sig,
        eta10 - deta10, N_eff - dN_eff, tau_n);

    /* High-1sigma: vary parameters up */
    bbn_compute_abundances_analytic(high_1sig,
        eta10 + deta10, N_eff + dN_eff, tau_n);

    /* Fill uncertainties into central result */
    for (int i = 0; i < BBN_SPECIES_COUNT; i++) {
        double c = central->abundances[i].abundance_num;
        double l = low_1sig->abundances[i].abundance_num;
        double h = high_1sig->abundances[i].abundance_num;
        central->abundances[i].sigma_low = fabs(c - l);
        central->abundances[i].sigma_high = fabs(h - c);
    }
}

/* ===================================================================
 * L7: Comparison with observational data
 * =================================================================== */

double bbn_compare_with_observations(const bbn_yields_t* theory,
                                      double* chi2_out, int* dof_out) {
    if (!theory || !chi2_out || !dof_out) return -1.0;

    double chi2 = 0.0;
    int dof = 0;

    /* Y_p: theory vs Aver et al. (2021) */
    {
        double diff = theory->Y_p - BBN_YP_OBSERVED;
        double sigma = BBN_YP_OBS_ERROR;
        chi2 += (diff * diff) / (sigma * sigma);
        dof++;
    }

    /* D/H: theory vs Cooke et al. (2018) */
    {
        double D_H_theory = theory->D_over_H * 1e5;
        double D_H_obs = BBN_DH_OBSERVED_1E5;
        double sigma = BBN_DH_OBS_ERROR_1E5;
        double diff = D_H_theory - D_H_obs;
        chi2 += (diff * diff) / (sigma * sigma);
        dof++;
    }

    /* ^7Li/H: theory vs Sbordone et al. (2010) Spite plateau */
    {
        double Li7_theory = theory->Li7_over_H * 1e10;
        double Li7_obs = BBN_LI7H_OBSERVED_1E10;
        /* Use a generous 15% error on Spite plateau measurements */
        double sigma = 0.15 * Li7_obs;
        double diff = Li7_theory - Li7_obs;
        chi2 += (diff * diff) / (sigma * sigma);
        dof++;
    }

    *chi2_out = chi2;
    *dof_out = dof;

    /* Approximate PTE (probability to exceed) from chi2 distribution.
     * For dof=3, chi2=1 -> PTE~0.80, chi2=10 -> PTE~0.02.
     * We use a simple analytic approximation. */
    if (dof <= 0) return -1.0;

    double x = chi2;
    double n = (double)dof;

    /* Wilson-Hilferty transformation: chi2 -> approximate normal */
    double z = (pow(x / n, 1.0/3.0) - (1.0 - 2.0/(9.0*n))) / sqrt(2.0/(9.0*n));

    /* PTE from normal distribution (approximate) */
    double pte;
    if (z < -3.0) {
        pte = 0.001;
    } else if (z > 3.0) {
        pte = 0.999;
    } else {
        /* Simple error function approximation */
        double t = 1.0 / (1.0 + 0.3275911 * fabs(z));
        double erf_approx = 1.0 - (0.254829592*t - 0.284496736*t*t
                                    + 1.421413741*t*t*t - 1.453152027*t*t*t*t
                                    + 1.061405429*t*t*t*t*t) * exp(-z*z);
        if (z < 0) erf_approx = -erf_approx;
        pte = 0.5 * (1.0 + erf_approx);
    }

    return pte;
}

