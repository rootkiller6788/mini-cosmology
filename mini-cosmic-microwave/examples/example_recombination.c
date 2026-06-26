/* examples/example_recombination.c - Recombination history demo */
#include "cmb_recombination.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("Cosmic Recombination History\n");
    printf("============================\n\n");
    double omega_b = 0.049, omega_m = 0.315, H0 = 67.4;
    double z_max = 2000.0, z_min = 10.0;
    int n_z = 200;
    CMBRecombinationHistory rec = cmb_recombination_history(n_z, z_min, z_max, omega_b, omega_m, H0);
    CMBVisibilityFunction vf = cmb_visibility_function(&rec);
    printf("Recombination redshift (X_e=0.5): %.1f\n", cmb_recombination_redshift(&rec));
    printf("Drag redshift: %.1f\n", cmb_drag_redshift(&rec));
    printf("Visibility peak at z = %.1f, g_peak = %.4f\n\n", vf.z_peak, vf.g_peak);
    printf("Ionization history (sample):\n");
    printf("  z     | X_e    | tau    | visibility\n");
    printf("  ------|--------|--------|-----------\n");
    for (int i = 0; i < rec.n_z; i += 20) {
        printf("  %5.0f | %6.4f | %6.4f | %9.6f\n", rec.z[i], rec.X_e[i], rec.tau[i], rec.visibility[i]);
    }
    if (rec.z) free(rec.z);
    if (rec.X_e) free(rec.X_e);
    if (rec.tau) free(rec.tau);
    if (rec.visibility) free(rec.visibility);
    if (vf.z) free(vf.z);
    if (vf.g) free(vf.g);
    if (vf.tau) free(vf.tau);
    return 0;
}
