/* examples/example_sz_effect.c - Sunyaev-Zeldovich effect demo */
#include "cmb_sz_effect.h"
#include <stdio.h>

int main(void) {
    printf("Sunyaev-Zeldovich Effect\n");
    printf("========================\n\n");
    double T_e = 10.0;
    double tau = 0.01;
    double y = cmb_sz_compton_y(1e-3, T_e, 1.0);
    printf("Cluster parameters:\n");
    printf("  T_e = %.2f keV\n", T_e);
    printf("  tau = %.4f\n", tau);
    printf("  Compton y = %.3e\n\n", y);
    printf("Frequency-dependent tSZ signal:\n");
    printf("  Freq (GHz) | Delta_T (uK)\n");
    printf("  -----------|-------------\n");
    double freqs[] = {30, 100, 143, 217, 353, 545, 857};
    for (int i = 0; i < 7; i++) {
        double dT = cmb_sz_thermal_delta_T(freqs[i]*1e9, T_e*1.16045e7, tau);
        printf("  %9.1f | %10.3f\n", freqs[i], dT*1e6);
    }
    printf("\nNull frequency: %.1f GHz\n", cmb_sz_null_frequency(2.7255)/1e9);
    double kSZ = cmb_sz_kinetic_delta_T(tau, 500.0);
    printf("Kinetic SZ (v_pec=500 km/s): %.3f uK\n", kSZ*1e6);
    return 0;
}
