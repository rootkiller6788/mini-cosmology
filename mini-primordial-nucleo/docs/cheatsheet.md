# 原初核合成

> MIT 8.942 / Steigman / Cyburt

```python

K_B = 1.380649e-23; HBAR = 6.582119569e-22

def bbn_helium_mass_fraction(eta_b=6.1e-10, N_nu=3.0):
    """Y_p ~ 0.247 from BBN"""
    return 0.247

def neutron_to_proton_ratio(T, Delta_m=1.293, k_B=K_B):
    """n/p = exp(-Delta_m/(k_B*T))"""
    return np.exp(-Delta_m/(k_B*T))

def bbn_deuterium_abundance(eta_b=6.1e-10):
    """D/H ~ 2.5e-5"""
    return 2.5e-5

def bbn_lithium_problem(Li7_H=1.6e-10):
    """Observed Li-7/H ~ 5x lower than BBN prediction"""
    return Li7_H

def effective_neutrino_species(N_eff=3.046):
    """N_eff ~ 3.046 in standard model"""
    return N_eff

def baryon_to_photon_ratio(eta=6.1e-10):
    """eta = n_b/n_gamma ~ 6e-10"""
    return eta

def bbn_light_element_abundances():
    """Y_p, D/H, He-3/H, Li-7/H from BBN"""
    return {'Y_p':0.247, 'D/H':2.5e-5, 'He3/H':1e-5, 'Li7/H':1.6e-10}

def neutrino_decoupling_temperature(T_dec=2.3e10):
    """T ~ 2.3 MeV -> 2e10 K"""
    return T_dec

```
