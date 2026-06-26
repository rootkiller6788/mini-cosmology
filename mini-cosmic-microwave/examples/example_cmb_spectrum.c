/* examples/example_cmb_spectrum.c - Print CMB blackbody spectrum */
#include "cmb_blackbody.h"
#include <stdio.h>

int main(void) {
    CMBBlackbody bb = cmb_blackbody_init();
    printf("CMB Blackbody Spectrum\n");
    printf("======================\n");
    printf("T_0 = %.4f K\n", bb.temperature);
    printf("Energy density = %.3e J/m^3\n", bb.energy_density);
    printf("Photon density = %.1f cm^-3\n", bb.number_density / 1e6);
    printf("Pressure = %.3e Pa\n", bb.pressure);
    printf("\n");
    printf("Frequency (GHz) | B_nu (MJy/sr) | Occupation\n");
    printf("----------------|---------------|-----------\n");
    double freqs[] = {30.0, 100.0, 143.0, 217.0, 353.0, 545.0, 857.0};
    for (int i = 0; i < 7; i++) {
        double nu = freqs[i] * 1e9;
        double B = cmb_spectral_radiance_nu(nu, bb.temperature);
        double occ = cmb_photon_occupation_num(nu, bb.temperature);
        printf("  %8.1f    |  %10.3f   |  %8.4f\n", freqs[i], B*1e-20, occ);
    }
    printf("\n");
    printf("Wien peak wavelength: %.4f mm\n", cmb_wien_peak_wavelength(bb.temperature)*1000.0);
    printf("Wien peak frequency:  %.2f GHz\n", cmb_wien_peak_frequency(bb.temperature)/1e9);
    printf("\nThermodynamic-to-antenna conversion factors:\n");
    for (int i = 0; i < 7; i++) {
        double nu = freqs[i] * 1e9;
        double conv = cmb_thermo_to_antenna_conversion(nu);
        printf("  %6.0f GHz: %.3f\n", freqs[i], conv);
    }
    return 0;
}
