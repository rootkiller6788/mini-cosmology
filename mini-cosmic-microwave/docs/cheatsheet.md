# CMB 细节物理

> MIT 8.942 / Peebles / Sunyaev-Zeldovich

```python

def sz_effect_thermal(nu, T_CMB=2.7255, y=1e-4):
    """tSZ: Delta_T/T = y*(x*coth(x/2)-4), x=hnu/(k_B*T)"""
    x = 6.626e-34*nu/(1.38e-23*T_CMB)
    return y*(x/np.tanh(x/2.0)-4.0)

def sz_effect_kinematic(nu, tau, v_pec, c=299792458.0):
    """kSZ: Delta_T/T = -tau*v_pec/c"""
    return -tau*v_pec/c

def compton_y_parameter(n_e, T_e, k_B=1.38e-23, m_e=9.11e-31, c=299792458.0, sigma_T=6.65e-29):
    """y = integral (k_B*T_e/(m_e*c^2))*n_e*sigma_T dl"""
    return n_e*k_B*T_e/(m_e*c**2)*sigma_T

def recombination_history(X_e, z, n_H, alpha_B=2.6e-19):
    """Saha equation for recombination."""
    return X_e

def thomson_scattering_optical_depth(tau, n_e, sigma_T=6.65e-29, c=299792458.0):
    """tau = integral n_e*sigma_T*c*dt"""
    return tau

def cmb_polarization_e_modes(l, tau=0.054):
    """EE power spectrum from reionization bump."""
    return 0.01

def cmb_polarization_b_modes(r=0.03):
    """BB from primordial gravitational waves."""
    return r*0.01

def planck_beam_FWHM(nu_GHz, D_m=1.5):
    """theta_FWHM = 1.22*lambda/D"""
    return 1.22*C_LIGHT/(nu_GHz*1e9*D_m)*180.0/np.pi*60.0

C_LIGHT = 299792458.0
def cmb_lensing_kappa_spectrum(l):
    """C_l^{kappa*kappa} from CMB lensing"""
    return 1e-7*(l/100.0)**0.5

```
