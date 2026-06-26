#include <stdio.h>
#include <math.h>
#include "friedmann.h"
#include "distances.h"

int main(void) {
    printf("=== The Hubble Tension ===\n\n");

    DistanceLadder ladder;

    /* SH0ES 2019: Cepheid-based local measurement */
    cosmology_distance_ladder_sh0es(&ladder);
    printf("SH0ES 2019 (Cepheids): H0 = %.1f +/- %.1f km/s/Mpc\n",
           ladder.H0_calibrated, ladder.H0_error);

    /* Planck 2018: CMB-based inverse distance ladder */
    cosmology_distance_ladder_planck(&ladder);
    printf("Planck 2018 (CMB):      H0 = %.1f +/- %.1f km/s/Mpc\n",
           ladder.H0_calibrated, ladder.H0_error);

    /* Compute tension significance: (H_SH0ES - H_Planck)/sqrt(sig_SH0ES^2 + sig_Planck^2) */
    double H0_sh0es = 74.03, sig_sh0es = 1.42;
    double H0_planck = 67.4, sig_planck = 0.5;
    double delta_H0 = fabs(H0_sh0es - H0_planck);
    double sig_tot = sqrt(sig_sh0es*sig_sh0es + sig_planck*sig_planck);
    double tension_sigma = delta_H0 / sig_tot;
    printf("\nHubble tension: %.1f sigma (delta_H0 = %.1f km/s/Mpc)\n",
           tension_sigma, delta_H0);

    /* Late-time measurements: TRGB, Masers, Strong Lensing */
    printf("\n--- Late-time H0 measurements ---\n");
    printf("TRGB (Freedman+ 2019):   H0 = 69.8 +/- 1.7 km/s/Mpc\n");
    printf("Masers (MCP 2020):       H0 = 73.9 +/- 3.0 km/s/Mpc\n");
    printf("Strong Lensing (H0LiCOW): H0 = 73.3 +/- 1.8 km/s/Mpc\n");
    printf("SBF (Blakeslee+ 2021):   H0 = 73.3 +/- 2.5 km/s/Mpc\n");

    /* Standard LCDM distance ladder predictions */
    FriedmannParams p;
    friedmann_params_set_planck2018(&p);
    printf("\nStandard LCDM distance ladder (Planck 2018):\n");
    printf("  z      D_L/Mpc    mu/mag\n");
    printf("  ------ ---------- -------\n");
    double zs[] = {0.01, 0.05, 0.10, 0.20, 0.50, 1.00};
    int i;
    for (i = 0; i < 6; i++) {
        double z = zs[i];
        double chi = cosmology_comoving_distance(&p, z,
                         COSMOLOGY_QUADRATURE_SIMPSON, 500);
        double DL = cosmology_luminosity_distance(&p, chi, z);
        double mu = cosmology_distance_modulus(DL);
        printf("  %.2f   %9.0f   %6.2f\n", z, DL, mu);
    }

    /* S8 tension: another tension in LCDM */
    printf("\n--- S8 tension ---\n");
    printf("Planck 2018 (CMB): S8 = 0.832 +/- 0.013\n");
    printf("KiDS-1000 (WL):    S8 = 0.759 +/- 0.024\n");
    double S8_planck = 0.832, sig_S8_p = 0.013;
    double S8_kids = 0.759, sig_S8_k = 0.024;
    double delta_S8 = fabs(S8_planck - S8_kids);
    double sig_S8 = sqrt(sig_S8_p*sig_S8_p + sig_S8_k*sig_S8_k);
    printf("S8 tension: %.1f sigma\n", delta_S8 / sig_S8);

    return 0;
}
