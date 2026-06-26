# 暗能量

> MIT 8.942 / Amendola & Tsujikawa / Copeland

```python

C_LIGHT = 299792458.0; G_N = 6.67430e-11

def cosmological_constant_rho_Lambda(Lambda_CC=1.1e-52):
    """rho_Lambda = Lambda*c^2/(8*pi*G)"""
    return Lambda_CC*C_LIGHT**2/(8.0*np.pi*G_N)

def equation_of_state_w_CDM(w=-1.0):
    """w = P/rho for cosmological constant"""
    return w

def quintessence_pressure(w, phi_dot, V):
    """P_phi = phi_dot^2/2 - V(phi)"""
    return w

def phantom_energy_w(w<-1.0):
    """w < -1 leads to Big Rip"""
    return w

def thawing_vs_freezing(Gamma):
    """Gamma = V*V_double_prime/(V_prime)^2 > 1: thawing, < 1: freezing"""
    return Gamma

def CPL_parameterization(w0, wa, a):
    """w(a) = w0 + wa*(1-a)"""
    return w0 + wa*(1.0-a)

def distance_modulus_residuals(z, w0=-1.0, wa=0.0):
    """Supernova distance modulus for dark energy models."""
    return 5.0*np.log10(3000.0*z)  # simplified

def hubble_constant_tension(H0_CMB=67.4, H0_SN=73.0):
    """~5 sigma tension between early and late universe H0 measurements"""
    return H0_SN - H0_CMB

def sigma8_tension(sigma8_CMB=0.811, sigma8_lss=0.76):
    """~2-3 sigma tension in matter clustering amplitude"""
    return sigma8_CMB - sigma8_lss

```
