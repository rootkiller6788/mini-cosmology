#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    cosmology_params_t p;
    cosmology_params_flat_lcdm(&p);

    printf("# LambdaCDM Hubble Diagram (Planck 2018)\n");
    printf("# z      D_L[Mpc]   mu[mag]   H(z)[km/s/Mpc]\n");

    double zs[] = {0.01,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.2,1.4,1.6,1.8,2.0};
    int n = sizeof(zs)/sizeof(zs[0]);
    for (int i=0; i<n; i++) {
        double z = zs[i];
        double DL = luminosity_distance(z,&p);
        double mu = distance_modulus(z,&p);
        double Hz = hubble_z(z,&p);
        printf("  %.3f  %10.1f  %8.3f  %10.2f\n",z,DL,mu,Hz);
    }

    printf("\n# Cosmological parameters:\n");
    cosmology_params_print(&p);
    printf("# Age of universe: %.1f Gyr\n", age_of_universe(&p));
    printf("# Acceleration began at z = %.3f\n", acceleration_redshift(&p));
    return 0;
}
