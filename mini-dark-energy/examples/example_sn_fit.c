#include "dark_energy_model.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("# Supernova Cosmology & Hubble Tension Demo\n\n");
    supernova_point_t *data;
    int n;
    generate_mock_supernova_data(&data,&n);

    cosmology_params_t p_lcdm;
    cosmology_params_flat_lcdm(&p_lcdm);
    double chi2_lcdm = chi2_supernova(data,n,&p_lcdm);
    printf("# LCDM: chi2=%.2f dof=%d\n",chi2_lcdm,n-1);

    double w0_best, wa_best, chi2_best;
    fit_supernova_cpl(data,n,&w0_best,&wa_best,&chi2_best);
    printf("# CPL best: w0=%.3f wa=%.3f chi2=%.2f\n",w0_best,wa_best,chi2_best);
    printf("# Delta chi2 = %.2f\n",chi2_lcdm-chi2_best);

    double slope = hubble_diagram_slope(data,n);
    printf("\n# Hubble slope: %.3f mag/dex\n",slope);

    printf("\n# Hubble Tension:\n");
    hubble_tension_t ht = hubble_tension_compute(67.4,0.5,73.04,1.04);
    printf("#   H0(Planck)=%.1f +/- %.1f\n",ht.H0_early,ht.sigma_early);
    printf("#   H0(SH0ES)=%.1f +/- %.1f\n",ht.H0_late,ht.sigma_late);
    printf("#   Tension=%.1f sigma\n",ht.tension_sigma);
    printf("#   p-value=%.2e\n",hubble_tension_pvalue(ht.tension_sigma));

    double S8 = S8_parameter(OMEGA_M_PLANCK,SIGMA8_PLANCK);
    printf("\n# S8 = %.4f (Planck)\n",S8);

    printf("\n# Stage IV Forecast:\n");
    printf("#   Euclid sigma(w0)=%.3f sigma(wa)=%.3f\n",
           euclid_sigma_w0_forecast(),euclid_sigma_wa_forecast());
    printf("#   LSST   sigma(w0)=%.3f sigma(wa)=%.3f\n",
           lsst_sigma_w0_forecast(),lsst_sigma_wa_forecast());

    free(data);
    return 0;
}
