# Knowledge Graph — mini-primordial-nucleo

## L1: Definitions — COMPLETE
- Nuclear species: n, p, d, t, ^3He, ^4He, ^6Li, ^7Li, ^7Be (9 nuclides, bbn_nuclide_t)
- Reaction network: 15 core + 14 extended reactions (bbn_reaction_id_t)
- Abundance types: bbn_abundance_t, bbn_yields_t, bbn_abundance_state_t
- Thermodynamic state: bbn_thermo_state_t (T, t, H, rho, n_gamma, n_b, g_star)
- Neutrino flavor: bbn_neutrino_flavor_t (nu_e, nu_mu, nu_tau)
- BBN epochs: 7 canonical epochs from QCD to post-BBN (bbn_epoch_t)
- Physical constants: G, c, k_B, sigma, m_n, m_p, m_e, G_F, sin2_thetaW
- Cosmological: eta, N_eff, H0, Omega_b h^2, T_CMB0

## L2: Core Concepts — COMPLETE
- Big Bang Nucleosynthesis: nuclear fusion in expanding early universe
- Weak interaction freeze-out: n/p ratio frozen when Gamma < H
- Neutron decay era: free n decay between freeze-out and BBN onset
- Deuterium bottleneck: photodisintegration delays D accumulation
- Helium synthesis: rapid chain to ^4He once bottleneck opens
- Neutrino decoupling: T_nu dec ~ 2.3 MeV, N_eff fixed
- e+e- annihilation: entropy transfer heats photons relative to neutrinos
- Baryon-to-photon ratio: eta = n_b/n_gamma, the key cosmological parameter
- Light element baryometers: D/H most sensitive to eta

## L3: Mathematical Structures — COMPLETE
- Friedmann equation: H^2 = 8pi G rho / 3, rho = (pi^2/30) g_* T^4
- Time-temperature: t = 0.74 sqrt(10.75/g_*) / T(MeV)^2
- Boltzmann equations: dY_i/dt = production - destruction, converted to dY_i/dT
- Saha equation: n_d/(n_n n_p) = f(T) exp(B_d/T)
- NACRE parametrization: N_A<sigma v> = exp(a_0 + a_1/T9^{1/3} + ... + a_7 ln T9)
- Stoichiometric matrix: 9x15 network connectivity
- Gamow peak: E_0 = (E_G (kT)^2 / 4)^{1/3}, Delta ~ 2.309 sqrt(E_0 kT)

## L4: Fundamental Laws — COMPLETE
- Hubble rate: H(T) [s^{-1}] = 0.2088 sqrt(g_*) T(MeV)^2
- Cosmological time: t(T) in radiation era
- n -> p weak rate: Gamma_np = 1/tau_n + 0.36 T(MeV)^5 * cutoff(T)
- p -> n weak rate: Gamma_pn = Gamma_np exp(-Delta_m/T)
- Detailed balance: reverse rate = forward * stat_factor * exp(-Q/kT)
- Photodisintegration: lambda_gamma = phase_space * <sigma v>_capture * exp(-Q/kT)
- Helium mass fraction: Y_p = 2(n/p) / (1 + n/p)
- Radiation energy density: rho_rad = (pi^2/30) g_* T^4
- Entropy density: s = (2 pi^2/45) g_*S T^3
- Neutron decay: n(t) = n(t_f) exp(-(t-t_f)/tau_n)

## L5: Computational Methods — COMPLETE
- NACRE/REACLIB reaction rate evaluation (7-parameter exponential)
- Bisection root-finding for freeze-out temperature T_f
- Semi-implicit Euler integration of nuclear network ODEs
- S-factor Taylor expansion for non-resonant cross sections
- Breit-Wigner resonance contribution to reaction rates
- Gamow peak saddle-point integration for <sigma v>
- Parameter uncertainty propagation via finite differences
- Chi-squared comparison of theory with observational data

## L6: Canonical Systems — COMPLETE
- Standard BBN (SBBN) at Planck eta: Y_p ~ 0.247, D/H ~ 2.45e-5
- Freeze-out n/p ratio: ~0.16 at T_f ~ 0.7 MeV
- n/p at BBN onset: ~0.13 after neutron decay correction
- Deuterium bottleneck: T_bn ~ 0.07 MeV, t ~ 300 s
- Lithium problem: SBBN predicts ^7Li/H ~ 4.9e-10 vs observed ~1.6e-10

## L7: Applications — PARTIAL+
- CMB constraint on eta from Planck 2018 (example_sbbn.c)
- D/H as independent baryometer (example_deuterium.c)
- BBN+CMB consistency test at ~1% level
- Lithium problem quantified (factor ~3 discrepancy)

## L8: Advanced Topics — PARTIAL+
- N_eff parameter scan (example_neutrino.c: 2.0 to 4.5)
- Neutrino chemical potential xi_e effects on n/p
- Sterile neutrino mixing angle bounds from BBN
- Electron screening corrections (Debye-Huckel)

## L9: Research Frontiers — PARTIAL (DOCUMENTED)
- Lithium problem: factor ~3 tension between SBBN and Spite plateau
- Dark radiation: N_eff > 3.044 would signal new physics
- Neutrino mass: cosmological bound sum m_nu < 0.12 eV
- Non-standard BBN: modified expansion rate, decaying particles

