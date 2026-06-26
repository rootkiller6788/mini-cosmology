# 宇宙微波背景

> MIT 8.942 / Dodelson Ch.9 / Hu & Dodelson

```python

K_B = 1.380649e-23; H_PLANCK = 6.62607015e-34; C_LIGHT = 299792458.0

def cmb_blackbody_temperature(T0=2.7255):
    """CMB monopole temperature [K]"""
    return T0

def cmb_spectrum_I(nu, T=2.7255, h=H_PLANCK, c=C_LIGHT, k_B=K_B):
    """I_nu = 2*h*nu^3/c^2 * 1/(exp(h*nu/(k_B*T))-1)"""
    return 2.0*h*nu**3/c**2/(np.exp(h*nu/(k_B*T))-1.0)

def cmb_dipole_amplitude(v_pec=370e3, c=C_LIGHT):
    """Delta_T/T = v/c ~ 1.23e-3"""
    return v_pec/c

def cmb_angular_power_spectrum(l, A_s=2.1e-9, n_s=0.96):
    """D_l = l*(l+1)*C_l/(2*pi) for large scales"""
    return A_s*(l/100.0)**(n_s-1.0)

def silk_damping_scale(l_D=1000):
    """l_D ~ 1000 for Silk damping"""
    return l_D

def sound_horizon_at_recombination(c_s, eta_rec, c=C_LIGHT):
    """r_s = integral_0^{eta_rec}(c_s d_eta)"""
    return c_s*eta_rec

def acoustic_peak_positions(l_A, m=1):
    """l_m = m*l_A for m-th peak"""
    return m*l_A

def baryon_acoustic_oscillation_scale(r_d=147.0):
    """r_drag ~ 147 Mpc"""
    return r_d

def tensor_to_scalar_ratio(r=0.03):
    """r = A_T/A_S < 0.06 (Planck+BICEP)"""
    return r

```
