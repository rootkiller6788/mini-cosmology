#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("# CPL (w0,wa) Parameter Scan\n\n");
    cosmology_params_t base;
    cosmology_params_flat_lcdm(&base);

    supernova_point_t *data;
    int n_data;
    generate_mock_supernova_data(&data,&n_data);

    cosmology_params_t p;
    double best_w0=-1.0,best_wa=0.0,best_chi2=1e30;

    for (int iw=0; iw<=20; iw++) {
        double w0 = -1.5+iw*0.05;
        for (int ia=0; ia<=20; ia++) {
            double wa = -1.0+ia*0.1;
            cosmology_params_cpl(&p,w0,wa,base.Omega_m);
            double chi2 = chi2_supernova(data,n_data,&p);
            if (iw%5==0 && ia%5==0)
                printf("  w0=%.3f wa=%.3f chi2=%.2f\n",w0,wa,chi2);
            if (chi2 < best_chi2) { best_chi2=chi2; best_w0=w0; best_wa=wa; }
        }
    }

    printf("\n# Best: w0=%.3f wa=%.3f chi2=%.2f\n",best_w0,best_wa,best_chi2);
    cosmology_params_cpl(&p,-1.0,0.0,base.Omega_m);
    double chi2_lcdm = chi2_supernova(data,n_data,&p);
    printf("# LCDM chi2: %.2f\n",chi2_lcdm);
    printf("# Delta chi2: %.2f\n",best_chi2-chi2_lcdm);

    free(data);
    return 0;
}
