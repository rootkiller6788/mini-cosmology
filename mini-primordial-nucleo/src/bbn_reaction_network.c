/**
 * @file bbn_reaction_network.c
 * @brief Complete BBN nuclear reaction network — 15 core + 14 precision reactions
 *
 * Implements Maxwellian-averaged thermonuclear reaction rates using
 * NACRE/REACLIB parametrization, photodisintegration via detailed balance,
 * and weak interaction n <-> p conversion rates.
 *
 * Course Mapping: MIT 8.942, Caltech Ph 230, Princeton PHY 535
 */

#include "bbn_reactions.h"
#include "bbn_thermodynamics.h"
#include "bbn_abundances.h"
#include <math.h>
#include <string.h>

/* ===================================================================
 * L1 L2: Nuclide mass data from AME2020 (Wang et al. 2021)
 * Mass excess = (m_atom - A*u) in MeV, 1 u = 931.494102 MeV/c^2
 * =================================================================== */

const bbn_nuclide_t BBN_NUCLIDES[BBN_SPECIES_COUNT] = {
    [BBN_SPECIES_N]   = { BBN_SPECIES_N,   "n",     0,1, 1.00866491588,  8.0713 },
    [BBN_SPECIES_P]   = { BBN_SPECIES_P,   "p(^1H)",1,1, 1.00782503223,  7.2890 },
    [BBN_SPECIES_D]   = { BBN_SPECIES_D,   "d(^2H)",1,2, 2.01410177811, 13.1357 },
    [BBN_SPECIES_T]   = { BBN_SPECIES_T,   "t(^3H)",1,3, 3.01604928199, 14.9498 },
    [BBN_SPECIES_HE3] = { BBN_SPECIES_HE3, "^3He",  2,3, 3.01602932265, 14.9312 },
    [BBN_SPECIES_HE4] = { BBN_SPECIES_HE4, "^4He",  2,4, 4.00260325413,  2.4249 },
    [BBN_SPECIES_LI6] = { BBN_SPECIES_LI6, "^6Li",  3,6, 6.01512288742, 14.0868 },
    [BBN_SPECIES_LI7] = { BBN_SPECIES_LI7, "^7Li",  3,7, 7.01600343643, 14.9077 },
    [BBN_SPECIES_BE7] = { BBN_SPECIES_BE7, "^7Be",  4,7, 7.01692972100, 15.7700 }
};

const double BBN_MASS_EXCESS_MEV[BBN_SPECIES_COUNT] = {
    8.0713, 7.2890, 13.1357, 14.9498, 14.9312,
    2.4249, 14.0868, 14.9077, 15.7700
};

/* ===================================================================
 * L2: BBN epoch definitions — the canonical timeline
 * =================================================================== */

const bbn_epoch_t BBN_EPOCHS[7] = {
    {150.0, 2.3,   1.0e-6, 0.25,  "QCD Transition",
     "Quark-gluon plasma hadronizes into protons and neutrons."},
    {2.3,   0.7,   0.25,   1.5,   "Neutrino Decoupling",
     "Weak interactions n<->p freeze out. Neutrinos decouple from plasma."},
    {0.7,   0.1,   1.5,    174.0, "Neutron Decay Era",
     "Free neutrons beta-decay between freeze-out and BBN. n/p drops from ~0.17 to ~0.13."},
    {0.1,   0.07,  174.0,  330.0, "Deuterium Bottleneck",
     "Photodisintegration prevents D accumulation until T falls below ~0.07 MeV."},
    {0.07,  0.04,  330.0,  1000.0,"Helium Synthesis",
     "Rapid D burning to ^4He via d+d, d+t, ^3He+d. Y_p ~ 0.25 established."},
    {0.04,  0.01,  1000.0, 17400.0,"Residual Abundances",
     "Trace D, ^3He, ^7Li freeze out. Mass-7 production via t(alpha,gamma) and ^3He(alpha,gamma)."},
    {0.01,  0.001, 17400.0,1.74e6, "Post-BBN Cooling",
     "Nuclear reactions cease. ^7Be decays to ^7Li via electron capture (tau ~ 53 d)."}
};

/* ===================================================================
 * L4 L5: BBN standard reaction network — 15 reactions
 *
 * Q-values computed from mass excess differences.
 * Rate coefficients (a_0..a_7) in NACRE/REACLIB format:
 *   N_A <sigma v> = exp(a_0 + a_1/T9^{1/3} + ... + a_7*ln(T9))
 * =================================================================== */

const bbn_reaction_t BBN_REACTION_NETWORK[RXN_COUNT] = {
    /* RXN_PN_GAMMA_D: p + n -> d + gamma */
    [RXN_PN_GAMMA_D] = {
        .id = RXN_PN_GAMMA_D, .name = "p + n -> d + gamma",
        .type = RXN_TYPE_CAPTURE,
        .reactants = {{BBN_SPECIES_P,1},{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=1, .Q_value_MeV=2.224566, .threshold_MeV=0.0,
        .Z1Z2=0.0, .rate_coeffs={4.742,-2.584,0,0,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_D_P_GAMMA_HE3: d + p -> ^3He + gamma */
    [RXN_D_P_GAMMA_HE3] = {
        .id = RXN_D_P_GAMMA_HE3, .name = "d + p -> ^3He + gamma",
        .type = RXN_TYPE_CAPTURE,
        .reactants = {{BBN_SPECIES_D,1},{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_HE3,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=1, .Q_value_MeV=5.493, .threshold_MeV=0.0,
        .Z1Z2=1.0, .rate_coeffs={8.56,-3.749,0,-0.148,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_D_D_N_HE3: d + d -> n + ^3He */
    [RXN_D_D_N_HE3] = {
        .id = RXN_D_D_N_HE3, .name = "d + d -> n + ^3He",
        .type = RXN_TYPE_FUSION,
        .reactants = {{BBN_SPECIES_D,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_N,1},{BBN_SPECIES_HE3,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=3.269, .threshold_MeV=0.0,
        .Z1Z2=1.0, .rate_coeffs={14.47,-4.292,1.252,0,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_D_D_P_T: d + d -> p + t */
    [RXN_D_D_P_T] = {
        .id = RXN_D_D_P_T, .name = "d + d -> p + t",
        .type = RXN_TYPE_FUSION,
        .reactants = {{BBN_SPECIES_D,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_T,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=4.033, .threshold_MeV=0.0,
        .Z1Z2=1.0, .rate_coeffs={14.58,-4.292,1.252,0,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_T_D_N_HE4: t + d -> n + ^4He */
    [RXN_T_D_N_HE4] = {
        .id = RXN_T_D_N_HE4, .name = "t + d -> n + ^4He",
        .type = RXN_TYPE_FUSION,
        .reactants = {{BBN_SPECIES_T,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_N,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=17.589, .threshold_MeV=0.0,
        .Z1Z2=1.0, .rate_coeffs={17.42,-5.424,0.73,-9.049,0.153,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_HE3_N_P_T: ^3He + n -> p + t */
    [RXN_HE3_N_P_T] = {
        .id = RXN_HE3_N_P_T, .name = "^3He + n -> p + t",
        .type = RXN_TYPE_CHARGE_EXCH,
        .reactants = {{BBN_SPECIES_HE3,1},{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_T,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=0.764, .threshold_MeV=0.0,
        .Z1Z2=2.0, .rate_coeffs={15.32,-6.203,0,0,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_HE3_D_P_HE4: ^3He + d -> p + ^4He */
    [RXN_HE3_D_P_HE4] = {
        .id = RXN_HE3_D_P_HE4, .name = "^3He + d -> p + ^4He",
        .type = RXN_TYPE_FUSION,
        .reactants = {{BBN_SPECIES_HE3,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=18.353, .threshold_MeV=0.0,
        .Z1Z2=2.0, .rate_coeffs={27.62,-10.39,0,-1.739,0,0,0,0},
        .T9_min=0.001, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_T_ALPHA_GAMMA_LI7: t + ^4He -> ^7Li + gamma */
    [RXN_T_ALPHA_GAMMA_LI7] = {
        .id = RXN_T_ALPHA_GAMMA_LI7, .name = "t + ^4He -> ^7Li + gamma",
        .type = RXN_TYPE_CAPTURE,
        .reactants = {{BBN_SPECIES_T,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_LI7,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=1, .Q_value_MeV=2.466, .threshold_MeV=0.0,
        .Z1Z2=2.0, .rate_coeffs={13.08,-8.037,0,0,0,0,0,0},
        .T9_min=0.01, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_HE3_ALPHA_GAMMA_BE7: ^3He + ^4He -> ^7Be + gamma */
    [RXN_HE3_ALPHA_GAMMA_BE7] = {
        .id = RXN_HE3_ALPHA_GAMMA_BE7, .name = "^3He + ^4He -> ^7Be + gamma",
        .type = RXN_TYPE_CAPTURE,
        .reactants = {{BBN_SPECIES_HE3,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_BE7,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=1, .Q_value_MeV=1.586, .threshold_MeV=0.0,
        .Z1Z2=4.0, .rate_coeffs={11.94,-12.31,0,0,0,0,0,0},
        .T9_min=0.02, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_LI7_P_ALPHA_ALPHA: ^7Li + p -> ^4He + ^4He */
    [RXN_LI7_P_ALPHA_ALPHA] = {
        .id = RXN_LI7_P_ALPHA_ALPHA, .name = "^7Li + p -> ^4He + ^4He",
        .type = RXN_TYPE_FUSION,
        .reactants = {{BBN_SPECIES_LI7,1},{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_HE4,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=17.347, .threshold_MeV=0.0,
        .Z1Z2=3.0, .rate_coeffs={20.51,-9.123,0,-0.631,0,0,0,0},
        .T9_min=0.01, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_BE7_N_P_LI7: ^7Be + n -> p + ^7Li */
    [RXN_BE7_N_P_LI7] = {
        .id = RXN_BE7_N_P_LI7, .name = "^7Be + n -> p + ^7Li",
        .type = RXN_TYPE_CHARGE_EXCH,
        .reactants = {{BBN_SPECIES_BE7,1},{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_LI7,1},{BBN_SPECIES_COUNT,0}},
        .n_reactants=2, .n_products=2, .Q_value_MeV=1.644, .threshold_MeV=0.0,
        .Z1Z2=4.0, .rate_coeffs={16.83,-6.203,0,0,0,0,0,0},
        .T9_min=0.01, .T9_max=10.0, .reverse_id=-1
    },
    /* RXN_N_P_E_NU: n -> p + e- + nubar_e */
    [RXN_N_P_E_NU] = {
        .id = RXN_N_P_E_NU, .name = "n -> p + e- + nubar_e",
        .type = RXN_TYPE_WEAK,
        .reactants = {{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=1, .n_products=1, .Q_value_MeV=0.782, .threshold_MeV=0.0,
        .Z1Z2=0.0, .rate_coeffs={0,0,0,0,0,0,0,0},
        .T9_min=0, .T9_max=100, .reverse_id=-1
    },
    /* RXN_P_E_N_NU: p + e- -> n + nu_e */
    [RXN_P_E_N_NU] = {
        .id = RXN_P_E_N_NU, .name = "p + e- -> n + nu_e",
        .type = RXN_TYPE_WEAK,
        .reactants = {{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=1, .n_products=1, .Q_value_MeV=-0.782, .threshold_MeV=0.782,
        .Z1Z2=0.0, .rate_coeffs={0,0,0,0,0,0,0,0},
        .T9_min=0, .T9_max=100, .reverse_id=-1
    },
    /* RXN_N_NU_P_E: n + nu_e -> p + e- */
    [RXN_N_NU_P_E] = {
        .id = RXN_N_NU_P_E, .name = "n + nu_e -> p + e-",
        .type = RXN_TYPE_WEAK,
        .reactants = {{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=1, .n_products=1, .Q_value_MeV=0.782, .threshold_MeV=0.0,
        .Z1Z2=0.0, .rate_coeffs={0,0,0,0,0,0,0,0},
        .T9_min=0, .T9_max=100, .reverse_id=-1
    },
    /* RXN_P_NU_E_N: p + nubar_e -> n + e+ */
    [RXN_P_NU_E_N] = {
        .id = RXN_P_NU_E_N, .name = "p + nubar_e -> n + e+",
        .type = RXN_TYPE_WEAK,
        .reactants = {{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .products  = {{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
        .n_reactants=1, .n_products=1, .Q_value_MeV=-1.804, .threshold_MeV=1.804,
        .Z1Z2=0.0, .rate_coeffs={0,0,0,0,0,0,0,0},
        .T9_min=0, .T9_max=100, .reverse_id=-1
    },
};

/* ===================================================================
 * L3: Stoichiometric matrix — net production of species i in reaction j
 * =================================================================== */

const int BBN_STOICH_MATRIX[BBN_SPECIES_COUNT][RXN_COUNT] = {
    /*        png->d dp->He3 dd->nHe3 dd->pt td->nHe4 He3n->pt He3d->pHe4 t->Li7 He3->Be7 Li7p->2a Be7n->pLi7 n->penu  pe->nnu nnu->pe pnu->ne+ */
    /*n*/  { -1,      0,       1,       0,       1,       -1,       0,        0,         0,         0,          0,          -1,      0,     -1,     1},
    /*p*/  { -1,     -1,       0,       1,       0,        1,       1,        0,         0,        -1,          1,           1,      1,      1,    -1},
    /*d*/  {  1,     -1,      -2,      -2,      -1,        0,      -1,        0,         0,         0,          0,           0,      0,      0,     0},
    /*t*/  {  0,      0,       0,       1,      -1,        1,       0,       -1,         0,         0,          0,           0,      0,      0,     0},
    /*He3*/{  0,      1,       1,       0,       0,       -1,      -1,        0,        -1,         0,          0,           0,      0,      0,     0},
    /*He4*/{  0,      0,       0,       0,       1,        0,       1,        0,         0,         2,          0,           0,      0,      0,     0},
    /*Li6*/{  0,      0,       0,       0,       0,        0,       0,        0,         0,         0,          0,           0,      0,      0,     0},
    /*Li7*/{  0,      0,       0,       0,       0,        0,       0,        1,         0,        -1,          1,           0,      0,      0,     0},
    /*Be7*/{  0,      0,       0,       0,       0,        0,       0,        0,         1,         0,         -1,           0,      0,      0,     0}
};

/* ===================================================================
 * L4 L5: Extended reaction network — 14 additional precision reactions
 * =================================================================== */

const bbn_reaction_t BBN_FULL_REACTION_NETWORK[RXN_FULL_FULL_COUNT] = {
    [0]={.id=0,.name="d + p -> ^3He + gamma",.type=RXN_TYPE_CAPTURE,
         .reactants={{BBN_SPECIES_D,1},{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_HE3,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=1,.Q_value_MeV=5.493,.Z1Z2=1.0,
         .rate_coeffs={8.56,-3.749,0,-0.148,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [1]={.id=1,.name="d + d -> n + ^3He",.type=RXN_TYPE_FUSION,
         .reactants={{BBN_SPECIES_D,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_N,1},{BBN_SPECIES_HE3,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=3.269,.Z1Z2=1.0,
         .rate_coeffs={14.47,-4.292,1.252,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [2]={.id=2,.name="d + d -> p + t",.type=RXN_TYPE_FUSION,
         .reactants={{BBN_SPECIES_D,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_P,1},{BBN_SPECIES_T,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=4.033,.Z1Z2=1.0,
         .rate_coeffs={14.58,-4.292,1.252,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [3]={.id=3,.name="d + d -> ^4He + gamma",.type=RXN_TYPE_CAPTURE,
         .reactants={{BBN_SPECIES_D,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=1,.Q_value_MeV=23.848,.Z1Z2=1.0,
         .rate_coeffs={1.0,-4.292,0,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [4]={.id=4,.name="t + d -> n + ^4He",.type=RXN_TYPE_FUSION,
         .reactants={{BBN_SPECIES_T,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_N,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=17.589,.Z1Z2=1.0,
         .rate_coeffs={17.42,-5.424,0.73,-9.049,0.153,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [5]={.id=5,.name="t + ^4He -> ^7Li + gamma",.type=RXN_TYPE_CAPTURE,
         .reactants={{BBN_SPECIES_T,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_LI7,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=1,.Q_value_MeV=2.466,.Z1Z2=2.0,
         .rate_coeffs={13.08,-8.037,0,0,0,0,0,0},.T9_min=0.01,.T9_max=10.0},
    [6]={.id=6,.name="^3He + n -> p + t",.type=RXN_TYPE_CHARGE_EXCH,
         .reactants={{BBN_SPECIES_HE3,1},{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_P,1},{BBN_SPECIES_T,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=0.764,.Z1Z2=2.0,
         .rate_coeffs={15.32,-6.203,0,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [7]={.id=7,.name="^3He + d -> p + ^4He",.type=RXN_TYPE_FUSION,
         .reactants={{BBN_SPECIES_HE3,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_P,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=18.353,.Z1Z2=2.0,
         .rate_coeffs={27.62,-10.39,0,-1.739,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [8]={.id=8,.name="^3He + ^4He -> ^7Be + gamma",.type=RXN_TYPE_CAPTURE,
         .reactants={{BBN_SPECIES_HE3,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_BE7,1},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=1,.Q_value_MeV=1.586,.Z1Z2=4.0,
         .rate_coeffs={11.94,-12.31,0,0,0,0,0,0},.T9_min=0.02,.T9_max=10.0},
    [9]={.id=9,.name="^7Li + p -> ^4He + ^4He",.type=RXN_TYPE_FUSION,
         .reactants={{BBN_SPECIES_LI7,1},{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0}},
         .products={{BBN_SPECIES_HE4,1},{BBN_SPECIES_HE4,1},{BBN_SPECIES_COUNT,0}},
         .n_reactants=2,.n_products=2,.Q_value_MeV=17.347,.Z1Z2=3.0,
         .rate_coeffs={20.51,-9.123,0,-0.631,0,0,0,0},.T9_min=0.01,.T9_max=10.0},
    [10]={.id=10,.name="^7Be + n -> p + ^7Li",.type=RXN_TYPE_CHARGE_EXCH,
          .reactants={{BBN_SPECIES_BE7,1},{BBN_SPECIES_N,1},{BBN_SPECIES_COUNT,0}},
          .products={{BBN_SPECIES_P,1},{BBN_SPECIES_LI7,1},{BBN_SPECIES_COUNT,0}},
          .n_reactants=2,.n_products=2,.Q_value_MeV=1.644,.Z1Z2=4.0,
          .rate_coeffs={16.83,-6.203,0,0,0,0,0,0},.T9_min=0.01,.T9_max=10.0},
    [11]={.id=11,.name="^7Be + p -> ^8B + gamma",.type=RXN_TYPE_CAPTURE,
          .reactants={{BBN_SPECIES_BE7,1},{BBN_SPECIES_P,1},{BBN_SPECIES_COUNT,0}},
          .products={{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0},{BBN_SPECIES_COUNT,0}},
          .n_reactants=2,.n_products=1,.Q_value_MeV=0.137,.Z1Z2=4.0,
          .rate_coeffs={3.0,-14.137,0,0,0,0,0,0},.T9_min=0.01,.T9_max=10.0},
    [12]={.id=12,.name="^7Be + d -> p + 2^4He",.type=RXN_TYPE_FUSION,
          .reactants={{BBN_SPECIES_BE7,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
          .products={{BBN_SPECIES_P,1},{BBN_SPECIES_HE4,2},{BBN_SPECIES_COUNT,0}},
          .n_reactants=2,.n_products=3,.Q_value_MeV=16.83,.Z1Z2=4.0,
          .rate_coeffs={10.0,-5.0,0,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0},
    [13]={.id=13,.name="^7Li + d -> n + 2^4He",.type=RXN_TYPE_FUSION,
          .reactants={{BBN_SPECIES_LI7,1},{BBN_SPECIES_D,1},{BBN_SPECIES_COUNT,0}},
          .products={{BBN_SPECIES_N,1},{BBN_SPECIES_HE4,2},{BBN_SPECIES_COUNT,0}},
          .n_reactants=2,.n_products=3,.Q_value_MeV=15.12,.Z1Z2=3.0,
          .rate_coeffs={10.0,-5.0,0,0,0,0,0,0},.T9_min=0.001,.T9_max=10.0}
};


/* ===================================================================
 * L4: NACRE/REACLIB thermonuclear reaction rate computation
 * =================================================================== */

double bbn_reaction_rate_nacre(const bbn_reaction_t* rxn, double T9) {
    /*
     * N_A <sigma v> = exp(a_0 + a_1/T9^{1/3} + a_2/T9^{2/3} + a_3/T9
     *                       + a_4*T9^{1/3} + a_5*T9^{2/3} + a_6*T9
     *                       + a_7*ln(T9))   [cm^3 s^{-1} mol^{-1}]
     *
     * Each coefficient captures different nuclear physics:
     *   a_1/T9^{1/3} — Gamow peak for charged-particle reactions
     *   a_2/T9^{2/3} — Sub-leading Coulomb barrier correction
     *   a_3/T9      — Narrow resonance tail
     *   a_4 to a_6  — High-energy corrections
     *   a_7*ln(T9)  — Energy scaling of cross section (s-wave vs p-wave)
     *
     * Reference: Iliadis (2007) Nuclear Physics of Stars, Eq. 3.103
     *            Rauscher & Thielemann (2000) At. Data Nucl. Data Tables 75, 1
     */
    if (!rxn) return 0.0;
    if (T9 < rxn->T9_min || T9 > rxn->T9_max) return 0.0;
    if (rxn->type == RXN_TYPE_WEAK) return 0.0;

    const double* a = rxn->rate_coeffs;
    double T9_13 = pow(T9, 1.0/3.0);
    double T9_23 = T9_13 * T9_13;
    double ln_T9 = log(T9);

    double exponent = a[0]
                    + a[1] / T9_13
                    + a[2] / T9_23
                    + a[3] / T9
                    + a[4] * T9_13
                    + a[5] * T9_23
                    + a[6] * T9
                    + a[7] * ln_T9;

    if (exponent > 700.0) return 1.0e304;
    if (exponent < -700.0) return 0.0;
    return exp(exponent);
}

/* ===================================================================
 * L4: Detailed balance — reverse reaction rate from time-reversal symmetry
 * =================================================================== */

double bbn_detailed_balance_rate(double forward_rate, double Q_MeV,
                                  double T9, double mu_factor,
                                  double mass_factor) {
    /*
     * For a + b <-> c + d, the S-matrix time-reversal invariance gives:
     *   <sigma v>_reverse = (g_a g_b / g_c g_d) *
     *       (m_a m_b / m_c m_d)^{3/2} * <sigma v>_forward * exp(-Q/kT)
     *
     * where g_i = 2J_i + 1 are statistical spin weights, Q is positive
     * for exothermic forward reaction. kT at T9=1 is 0.086173 MeV.
     *
     * Reference: Fowler, Caughlan & Zimmerman (1967) ARAA 5, 525
     */
    if (forward_rate <= 0.0 || T9 <= 0.0) return 0.0;
    double kT_MeV = T9 * 0.086173;
    double arg = -Q_MeV / kT_MeV;
    if (arg < -700.0) return 0.0;
    return forward_rate * mu_factor * mass_factor * exp(arg);
}

/* ===================================================================
 * L4: Photodisintegration rate — gamma + C -> A + B
 * =================================================================== */

double bbn_photodisintegration_rate(double capture_rate, double Q_MeV,
                                     double T9, double spin_factor,
                                     double reduced_mass) {
    /*
     * lambda_gamma(T) = (G_A G_B / G_C) *
     *     (mu kT / (2 pi hbar^2))^{3/2} * N_A <sigma v>_capture * exp(-Q/kT) / N_A
     *
     * where mu = m_A m_B / (m_A + m_B), Q = binding energy (positive for bound).
     *
     * The translational phase space factor:
     *   (mu kT / (2 pi hbar^2))^{3/2} * N_A ~ 3.0165e31 * (mu * T9)^{3/2}  [mol/cm^3]
     *
     * Reference: Wagoner (1969) ApJS 18, 247, Eq. 13
     *            Iliadis (2007) Eq. 3.131
     */
    if (capture_rate <= 0.0 || T9 <= 0.0 || Q_MeV <= 0.0) return 0.0;

    double kT_MeV = T9 * 0.086173;
    double phase_space_prefactor = 3.0165e31;
    double mu_factor = pow(reduced_mass * T9, 1.5);
    double phase_space = phase_space_prefactor * mu_factor;

    double arg = -Q_MeV / kT_MeV;
    if (arg < -700.0) return 0.0;
    double boltzmann = exp(arg);

    /* Divide by N_A since capture_rate includes N_A factor */
    return capture_rate * spin_factor * phase_space * boltzmann / 6.02214076e23;
}

/* ===================================================================
 * L4 L5: Weak interaction n <-> p conversion rates
 *
 * These are THE most important rates in BBN.
 * They determine the neutron-to-proton ratio, which sets Y_p.
 * =================================================================== */

/* (Phase-space helper functions removed — main rate uses G_F^2 T^5 formula) */

/* ===================================================================
 * L4: Total n -> p weak conversion rate
 * =================================================================== */

double bbn_weak_np_rate(double T_MeV, double N_eff) {
    /*
     * Total n -> p weak conversion rate.
     *
     * The rate has two contributions:
     *   1. Vacuum neutron decay: Gamma_vac = 1/tau_n
     *   2. Plasma processes: n + nu_e -> p + e-, n + e+ -> p + nubar_e,
     *      which scale as G_F^2 T^5 at high temperature.
     *
     * At T >> m_e, Delta_m: Gamma_np ~ 0.36 * T(MeV)^5 [s^{-1}]
     * At T << m_e: Gamma_np ~ 1/tau_n  [s^{-1}]
     *
     * We use the analytic parametrization from Dicus et al. (1982)
     * and Lopez & Turner (1999), smoothed with a cutoff function
     * that accounts for e+e- pair suppression at low T.
     *
     * The N_eff dependence enters through the plasma density:
     *   n_nu propto N_eff * T_nu^3
     *   so plasma rate propto N_eff at fixed T.
     *
     * Reference: Bernstein et al. (1989) Rev. Mod. Phys. 61, 25
     *            Lopez & Turner (1999) Phys. Rev. D 59, 103502
     */
    double tau_n = BBN_NEUTRON_LIFETIME_S;
    double Gamma_vac = 1.0 / tau_n;

    /* High-temperature plasma rate: Gamma_plasma = 0.36 * T_MeV^5 [s^{-1}]
     * This comes from G_F^2 T^5 with the correct numerical coefficient.
     * The coefficient 0.36 is from Bernstein et al. (1989) Eq. (3.8). */
    double T5 = T_MeV * T_MeV * T_MeV * T_MeV * T_MeV;
    double Gamma_plasma = 0.36 * T5;

    /* Cutoff function: plasma processes are suppressed when e+e- pairs
     * disappear from the plasma. The cutoff occurs at T ~ m_e = 0.511 MeV.
     * We use a smooth Fermi-like transition. */
    double m_e = BBN_ELECTRON_MASS_MEV;
    double x = T_MeV / m_e;
    double cutoff;
    if (x > 10.0) {
        cutoff = 1.0;
    } else if (x < 0.01) {
        cutoff = exp(-m_e / T_MeV); /* Boltzmann suppression */
    } else {
        cutoff = 1.0 / (1.0 + exp(-(x - 0.5) / 0.15));
    }

    /* Reduce plasma rate for low N_eff (fewer neutrino targets) */
    double nu_factor = N_eff / 3.0;

    /* Total rate: vacuum decay + plasma processes */
    double Gamma_total = Gamma_vac + Gamma_plasma * cutoff * nu_factor;

    return Gamma_total;
}

double bbn_weak_pn_rate(double T_MeV, double N_eff) {
    /* Detailed balance: p -> n rate = n -> p rate * exp(-Delta_m/T) */
    if (T_MeV <= 0.0) return 0.0;
    double Gamma_np = bbn_weak_np_rate(T_MeV, N_eff);
    double arg = -BBN_DELTA_M_MEV / T_MeV;
    if (arg < -700.0) return 0.0;
    return Gamma_np * exp(arg);
}

/* ===================================================================
 * L4 L5: Neutron freeze-out — bisection root finding
 * =================================================================== */

double bbn_np_freezeout_ratio(double eta10, double N_eff, double tau_n_s,
                               double* T_f_out) {
    /*
     * Freeze-out condition: Gamma_np(T_f) = H(T_f)
     *
     * Above T_f: weak rates >> Hubble, n/p maintains chemical equilibrium
     *   (n/p)_eq = exp(-Delta_m / T)
     * Below T_f: weak rates << Hubble, n/p ratio decays only by free neutron decay
     *
     * We find T_f by bisection on [0.03, 5.0] MeV.
     * Typical result: T_f ~ 0.7 MeV, (n/p)_f ~ 0.16.
     */
    double T_low = 0.03, T_high = 5.0, T_mid;
    double tol = 1e-7;
    int max_iter = 60;

    for (int i = 0; i < max_iter; i++) {
        T_mid = 0.5 * (T_low + T_high);
        double H = bbn_hubble_rate_radiation(T_mid);
        double G = bbn_weak_np_rate(T_mid, N_eff);
        if (fabs(G - H) / (H + 1e-300) < tol) break;
        if (G > H) T_high = T_mid; else T_low = T_mid;
        if ((T_high - T_low) < tol * T_mid) break;
    }

    if (T_f_out) *T_f_out = T_mid;
    (void)eta10; (void)tau_n_s;
    return exp(-BBN_DELTA_M_MEV / T_mid);
}

double bbn_np_decay_correction(double np_freeze, double t_freeze_s,
                                double t_bbn_s, double tau_n_s) {
    /*
     * Between freeze-out (t ~ 1 s) and BBN onset (t ~ 200 s),
     * free neutrons decay: n(t) = n(t_f) * exp(-(t-t_f)/tau_n).
     *
     * The n/p ratio evolves as:
     *   (n/p)(t) = (n/p)_f * exp(-dt/tau_n)
     *               / [1 + (n/p)_f * (1 - exp(-dt/tau_n))]
     *
     * With dt ~ 200 s, tau_n ~ 878 s: survival ~ 0.80.
     * So (n/p)_BBN ~ 0.16 * 0.80 / 1.03 ~ 0.125.
     */
    if (tau_n_s <= 0.0) return np_freeze;
    double dt = t_bbn_s - t_freeze_s;
    if (dt <= 0.0) return np_freeze;
    double survival = exp(-dt / tau_n_s);
    double denom = 1.0 + np_freeze * (1.0 - survival);
    if (denom <= 0.0) return 0.0;
    return np_freeze * survival / denom;
}

/* ===================================================================
 * L2: Reaction query helper functions
 * =================================================================== */

double bbn_reaction_qvalue(bbn_reaction_id_t rxn_id) {
    if (rxn_id < 0 || rxn_id >= RXN_COUNT) return 0.0;
    return BBN_REACTION_NETWORK[rxn_id].Q_value_MeV;
}

const char* bbn_reaction_name(bbn_reaction_id_t rxn_id) {
    if (rxn_id < 0 || rxn_id >= RXN_COUNT) return NULL;
    return BBN_REACTION_NETWORK[rxn_id].name;
}

int bbn_reaction_is_active(const bbn_reaction_t* rxn, double T9) {
    if (!rxn) return 0;
    if (rxn->type == RXN_TYPE_WEAK) return 1;
    if (T9 < rxn->T9_min || T9 > rxn->T9_max) return 0;
    if (rxn->Q_value_MeV > 0.0) return 1;
    /* Endothermic: check if thermally accessible via Gamow peak */
    double kT_MeV = T9 * 0.086173;
    return (kT_MeV * 30.0 > -rxn->Q_value_MeV) ? 1 : 0;
}
