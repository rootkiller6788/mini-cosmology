#include <stdio.h>
#include <math.h>
#include "friedmann.h"
#include "cosmology_params.h"
#include "distances.h"
#include "universe_model.h"

int main(void) {
    FriedmannParams p;
    friedmann_params_set_planck2018(&p);
    printf("=== LCDM Universe (Planck 2018) ===\n");
    printf("H0 = %.1f km/s/Mpc\n", p.H0);
    printf("Omega_m = %.4f, Omega_L = %.4f\n", p.Omega_m, p.Omega_L);
    printf("Omega_r = %.4e, Omega_k = %.4e\n", p.Omega_r, p.Omega_k);

    double zeq = friedmann_equality_matter_radiation(&p);
    double zacc = friedmann_transition_acceleration(&p);
    printf("Matter-radiation equality at z = %.1f\n", zeq);
    printf("Acceleration begins at z = %.3f\n", zacc);

    double t0 = cosmology_age_universe_now(&p, 2000);
    printf("Age of universe = %.2f Gyr\n", t0);
    double tH = friedmann_hubble_time(&p, 0.0);
    printf("Hubble time = %.2f Gyr\n", tH);

    printf("\nDistance ladder:\n");
    printf("  z     chi[Mpc]  DA[Mpc]   DL[Mpc]   mu[mag]  tL[Gyr]\n");
    double zvals[] = {0.1, 0.5, 1.0, 2.0, 3.0};
    int i;
    for (i = 0; i < 5; i++) {
        double z = zvals[i];
        double chi = cosmology_comoving_distance(&p, z, COSMOLOGY_QUADRATURE_SIMPSON, 500);
        double DA = cosmology_angular_diameter_distance(&p, chi, z);
        double DL = cosmology_luminosity_distance(&p, chi, z);
        double mu = cosmology_distance_modulus(DL);
        double tL = cosmology_lookback_time(&p, z, 500);
        printf("  %.1f  %.0f    %.0f     %.0f    %.2f    %.2f\n", z, chi, DA, DL, mu, tL);
    }

    FriedmannCosmography c;
    friedmann_compute_cosmography(&p, &c);
    printf("\nCosmography: q0=%.3f j0=%.2f s0=%.2f\n", c.q0, c.j0, c.s0);
    printf("Accelerating now: %s\n", universe_is_accelerating_now(&p) ? "YES" : "NO");
    return 0;
}