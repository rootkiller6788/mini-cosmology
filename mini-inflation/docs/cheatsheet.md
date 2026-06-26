# 暴胀宇宙学

> MIT 8.942 / Baumann / Liddle & Lyth

```python

HBAR = 1.054571817e-34; C_LIGHT = 299792458.0; G_N = 6.67430e-11
M_PL = 2.176434e-8  # reduced Planck mass GeV

def slow_roll_epsilon(V, dV_dphi, M_Pl=M_PL):
    """epsilon = (M_Pl^2/2)*(V_prime/V)^2"""
    return 0.5*M_Pl**2*(dV_dphi/V)**2

def slow_roll_eta(V, d2V_dphi2, M_Pl=M_PL):
    """eta = M_Pl^2*V_double_prime/V"""
    return M_Pl**2*d2V_dphi2/V

def spectral_index(epsilon, eta):
    """n_s = 1 - 6*epsilon + 2*eta"""
    return 1.0 - 6.0*epsilon + 2.0*eta

def tensor_to_scalar_ratio_slow_roll(epsilon):
    """r = 16*epsilon"""
    return 16.0*epsilon

def e_folds_before_end(V, V_end, phi, phi_end, M_Pl=M_PL):
    """N = (1/M_Pl^2)*integral(V/V_prime) dphi"""
    return abs(phi-phi_end)/M_Pl

def inflaton_potential_quadratic(m, phi):
    """V = m^2*phi^2/2"""
    return 0.5*m**2*phi**2

def inflaton_potential_quartic(lam, phi):
    """V = lambda*phi^4"""
    return lam*phi**4

def starobinsky_potential(Lambda, phi, M_Pl=M_PL):
    """V = Lambda^4*(1-exp(-sqrt(2/3)*phi/M_Pl))^2"""
    return Lambda**4*(1.0-np.exp(-np.sqrt(2.0/3.0)*phi/M_Pl))**2

def reheating_temperature(Gamma_phi, M_Pl=M_PL):
    """T_RH ~ 0.2*sqrt(Gamma_phi*M_Pl)"""
    return 0.2*np.sqrt(Gamma_phi*M_Pl)

```
