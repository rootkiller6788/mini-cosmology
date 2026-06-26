#include <stdio.h>
#include <math.h>
#include "friedmann.h"
#include "universe_model.h"
#include "cosmology_params.h"
#include "distances.h"

int main(void) {
    FriedmannParams p;
    friedmann_params_set_planck2018(&p);

    /* Full cosmic timeline */
    char timeline[4096];
    universe_cosmic_timeline(&p, timeline, sizeof(timeline));
    printf("%s", timeline);

    /* Detailed epoch table with temperature, time, and scale factor */
    printf("\n=== Detailed Cosmic Epochs ===\n");
    printf("%-24s %10s %14s %10s %14s\n",
           "Epoch", "z", "t/Gyr", "T/K", "a");
    printf("------------------------------------------------------------\n");

    double events_z[] = {1e27, 1e15, 1e12, 1e9, 3400, 1090,
                         20, 10, 6, 1, 0.63, 0};
    const char *events_name[] = {
        "Inflation end (~10^-32s)", "EW symmetry breaking",
        "QCD phase transition", "BBN (T~1MeV)",
        "Matter-radiation equality", "Recombination (CMB last scattering)",
        "Reionization peak", "Galaxy formation peak",
        "Cosmic noon (SFR peak)", "z=1 (half cosmic age)",
        "Acceleration onset", "Today (Planck 2018)"};
    int i;
    for (i = 0; i < 12; i++) {
        double z = events_z[i];
        double t = cosmology_age_at_redshift(&p, z, 2000);
        double T = friedmann_cmb_temperature(&p, z);
        double a = 1.0 / (1.0 + z);
        printf("%-24s %10.1f %14.6f %10.2e %10.2e\n",
               events_name[i], z, t, T, a);
    }

    /* Horizon evolution */
    printf("\n=== Horizon Evolution ===\n");
    double zh[] = {0, 0.5, 1, 2, 5, 10, 100, 1090};
    printf("%8s %12s %12s %12s\n",
           "z", "chi/Mpc", "R_H/Mpc", "D_A/Mpc");
    for (i = 0; i < 8; i++) {
        double z = zh[i];
        double chi = cosmology_comoving_distance(&p, z,
                         COSMOLOGY_QUADRATURE_SIMPSON, 500);
        double D_A = cosmology_angular_diameter_distance(&p, chi, z);
        double R_H = friedmann_hubble_radius(&p, z);
        printf("%8.0f %12.0f %12.0f %12.0f\n", z, chi, R_H, D_A);
    }

    /* Future evolution */
    printf("\n=== Future Universe ===\n");
    int recollapse = universe_will_recollapse(&p);
    printf("Will recollapse: %s\n", recollapse ? "YES (Big Crunch)" : "NO (eternal expansion)");
    printf("Current q0 = %.4f (accelerating)\n", p.Omega_m/2.0 - p.Omega_L);
    printf("D_A maximum at z = %.1f\n", universe_da_max_redshift(&p));
    printf("Asymptotic H(z->inf) = %.1f km/s/Mpc\n",
           friedmann_hubble(&p, 1e8));

    return 0;
}
