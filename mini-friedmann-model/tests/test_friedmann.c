#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "friedmann.h"
#include "cosmology_params.h"
#include "distances.h"
#include "universe_model.h"
#define EPS 1e-9
#define EPS_LOOSE 1e-2
static FriedmannParams p;
static void setup(void) { friedmann_params_set_planck2018(&p); }
static void test_scalefactor_redshift_inverse(void) {
    double a=0.5, z=friedmann_redshift_from_scalefactor(a);
    double a2=friedmann_scalefactor_from_redshift(z);
    assert(fabs(a-a2)<EPS);
    assert(fabs(friedmann_redshift_from_scalefactor(1.0))<EPS); }
static void test_hubble_law(void) {
    double v=friedmann_hubble_law_velocity(100.0,70.0);
    assert(fabs(v-7000.0)<EPS); }
static void test_friedmann_e2(void) {
    setup(); double e2=friedmann_e2_function(&p,0.0);
    assert(e2>0.0); }
static void test_friedmann_hubble(void) {
    setup(); double H=friedmann_hubble(&p,0.0);
    assert(H>0.0); }
static void test_conservation_density(void) {
    double rho=friedmann_conservation_density(1.0,0.0,1.0,0.5);
    assert(fabs(rho-8.0)<EPS); }
static void test_eos_cpl(void) {
    double w=friedmann_eos_cpl(-1.0,0.5,0.5);
    assert(fabs(w-(-0.75))<EPS); }
static void test_critical_density(void) {
    double Hsi=friedmann_hubble_to_si(70.0);
    double rc=friedmann_critical_density_si(Hsi);
    assert(rc>0.0); }
static void test_params_validate(void) {
    setup(); assert(friedmann_validate_params(&p)==0); }
static void test_cosmography(void) {
    setup(); FriedmannCosmography c;
    friedmann_compute_cosmography(&p,&c);
    assert(c.H0>0.0); }
static void test_equality_redshifts(void) {
    setup(); double zeq=friedmann_equality_matter_radiation(&p);
    assert(zeq>0.0);
    double zacc=friedmann_transition_acceleration(&p);
    assert(zacc>0.0); }
static void test_radiation_density_param(void) {
    double Or=friedmann_radiation_density_parameter(5e-5,3.044);
    assert(Or>5e-5); }
static void test_hubble_conversion(void) {
    double Hsi=friedmann_hubble_to_si(70.0);
    double Hback=friedmann_hubble_from_si(Hsi);
    assert(fabs(Hback-70.0)<EPS_LOOSE); }
static void test_comoving_distance(void) {
    setup();
    double chi=cosmology_comoving_distance(&p,1.0,COSMOLOGY_QUADRATURE_SIMPSON,500);
    assert(chi>2000.0&&chi<4000.0); }
static void test_angular_diameter(void) {
    setup();
    double chi=cosmology_comoving_distance(&p,0.5,COSMOLOGY_QUADRATURE_SIMPSON,500);
    double DA=cosmology_angular_diameter_distance(&p,chi,0.5);
    assert(DA<chi); }
static void test_luminosity_distance(void) {
    setup();
    double chi=cosmology_comoving_distance(&p,0.3,COSMOLOGY_QUADRATURE_SIMPSON,500);
    double DL=cosmology_luminosity_distance(&p,chi,0.3);
    assert(DL>chi); }
static void test_distance_modulus(void) {
    double mu=cosmology_distance_modulus(10.0);
    assert(fabs(mu-30.0)<0.01); }
static void test_etherington(void) {
    double DL=cosmology_etherington_distance(100.0,0.5);
    assert(fabs(DL-225.0)<EPS); }
static void test_scale_factor_analytic(void) {
    double t=1e16;
    double a_eds=universe_scale_factor_eds(t,70.0);
    double a_milne=universe_scale_factor_milne(t,70.0);
    assert(a_eds>0.0&&a_milne>0.0); }
static void test_growth_factor(void) {
    setup(); double D=universe_growth_factor(&p,0.5,200);
    assert(D>0.0); }
static void test_cosmology_params_conversion(void) {
    CosmologyParameterSet ps;
    cosmology_params_load_planck2018(&ps);
    assert(ps.omega_b_h2>0.0);
    assert(ps.H0>50.0&&ps.H0<80.0); }
static void test_hubble_radius(void) {
    setup(); double rh=friedmann_hubble_radius(&p,0.0);
    assert(rh>3000.0); }
int main(void) {
    int passed = 0;
    printf("Running mini-friedmann-model tests...\n");
    test_scalefactor_redshift_inverse(); passed++;
    test_hubble_law(); passed++;
    test_friedmann_e2(); passed++;
    test_friedmann_hubble(); passed++;
    test_conservation_density(); passed++;
    test_eos_cpl(); passed++;
    test_critical_density(); passed++;
    test_params_validate(); passed++;
    test_cosmography(); passed++;
    test_equality_redshifts(); passed++;
    test_radiation_density_param(); passed++;
    test_hubble_conversion(); passed++;
    test_comoving_distance(); passed++;
    test_angular_diameter(); passed++;
    test_luminosity_distance(); passed++;
    test_distance_modulus(); passed++;
    test_etherington(); passed++;
    test_scale_factor_analytic(); passed++;
    test_growth_factor(); passed++;
    test_cosmology_params_conversion(); passed++;
    test_hubble_radius(); passed++;
    printf("All %d tests passed!\n", passed);
    return 0; }
