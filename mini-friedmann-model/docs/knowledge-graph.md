# Knowledge Graph – mini-friedmann-model

## L1 – Definitions
- FriedmannParams: density parameters (Omega_m, Omega_r, Omega_L, Omega_k, H0)
- FriedmannHubbleData: H(z), E(z), Hubble time, Hubble radius
- FriedmannDensityData: rho_crit, rho_i(z), Omega_i(z)
- FriedmannDistances: comoving, angular diameter, luminosity, distance modulus
- FriedmannCosmography: q0, j0, s0, l0 (model-independent expansion)
- FriedmannScaleFactor: a, adot, addot, conformal time
- FriedmannEoS: CPL dark energy equation of state
- FriedmannGrowthData: growth factor D(a), growth rate f(a), sigma_8
- CosmologyParameterSet: MCMC parameters with derived quantities
- CosmologyPriors: prior ranges for MCMC
- DistanceLadder: calibrated distance rungs with errors
- InflationParams: inflaton potential type, mass, couplings
- InflationObservables: n_s, r, alpha_s, A_s, N_star, delta_phi

## L2 – Core Concepts
- Expanding universe (Hubble law v = H0*d)
- Redshift-scale factor relation (z = 1/a - 1)
- Critical density (rho_c = 3H^2/8piG)
- CMB temperature evolution (T(z) = T0*(1+z))
- Cosmic energy budget (matter, radiation, dark energy, curvature)
- Hubble tension (SH0ES vs Planck)
- Cosmological principle
- Inflation as solution to horizon/flatness problems
- Slow-roll paradigm: quasi-exponential expansion
- Reheating: inflaton decay to Standard Model particles

## L3 – Mathematical Structures
- FLRW metric (implicit in Friedmann equations)
- Friedmann ODE system (da/dt, d2a/dt2)
- Distance integrals (chi = c*integral dz/H(z))
- Horizon integrals (particle, event, sound)
- Quadrature methods (Simpson, Romberg)
- Growth ODE and transfer functions
- Slow-roll phase space: epsilon_V(phi), eta_V(phi)
- Scalar field dynamics in de Sitter background

## L4 – Fundamental Laws
- Friedmann equation (1): H^2 = H0^2*sum Omega_i*(1+z)^{3(1+w_i)}
- Friedmann equation (2): addot/a = -(H0^2/2)*sum Omega_i*(1+3w_i)*(1+z)^{3(1+w_i)}
- Cosmic conservation: drho/dt + 3H(rho+p/c^2) = 0
- Etherington reciprocity: D_L = (1+z)^2*D_A
- Hubble law: v = H0*d
- Entropy conservation (adiabatic expansion)
- Klein-Gordon equation in FLRW: phi'' + 3H*phi' + dV/dphi = 0
- Slow-roll consistency: n_t = -2*epsilon (single-field)
- Lyth bound: Delta_phi/Mpl > sqrt(r/0.01)

## L5 – Computational Methods
- RK4 integration for Friedmann ODEs
- Simpson composite quadrature for distance/age integrals
- Adaptive step size for event horizon
- Bisection root-finding (redshift at cosmic time, phi_star from e-folds)
- Midpoint integration for lookback time
- Slow-roll e-fold integration from dN = dphi/sqrt(2*epsilon*Mpl^2)
- Finite-difference derivatives for potential V', V''

## L6 – Canonical Systems
- LCDM (Planck 2018): Om=0.315, OL=0.685
- LCDM (WMAP9): Om=0.286, OL=0.714
- Einstein-de Sitter: Om=1 (matter-only)
- de Sitter: OL=1 (pure Lambda)
- Milne: Ok=1 (empty open)
- Radiation-only: Or=1
- Open/closed matter models
- Quadratic inflation: V = m^2*phi^2/2 (Linde 1983)
- Starobinsky inflation: R+R^2 gravity (favoured by Planck 2018)
- Hilltop inflation: V = V0*(1 - (phi/mu)^p)

## L7 – Applications
- SNe Ia distance ladder (SH0ES 2019 calibration)
- Hubble tension (SH0ES vs Planck, ~5 sigma)
- BAO standard ruler (sound horizon ~150 Mpc)
- CMB acoustic scale (theta_*)
- Cosmic timeline (BBN -> recombination -> reionization -> acceleration)
- Galaxy number counts (comoving volume * number density)
- Inflation observables: n_s, r constraints from Planck 2018
- S8 tension between CMB and weak lensing surveys

## L8 – Advanced Topics
- Press-Schechter halo mass function
- Eisenstein-Hu transfer function
- Linear growth factor and growth rate
- Growth index gamma (GR: ~0.55)
- f*sigma_8 observable for RSD
- CPL dark energy parameterisation
- Slow-roll inflation model comparison (quadratic vs Starobinsky vs hilltop)
- Running of spectral index alpha_s = dn_s/dlnk
- Consistency relation n_t = -r/8 (single-field slow-roll)

## L9 – Research Frontiers
- Dark energy equation of state (w0, wa constraints)
- Hubble tension (systematic vs new physics)
- Modified gravity (mu, Sigma parameters)
- Neutrino mass constraints from LSS
- SZ effect cluster cosmology
- Lyth bound: super-Planckian field excursion from B-mode detection
- Reheating temperature constraints from CMB
- Primordial gravitational waves (r detection by LiteBIRD, CMB-S4)
