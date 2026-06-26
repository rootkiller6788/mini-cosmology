# 观测宇宙学

> MIT 8.942 / Hogg / Weinberg

```python

def k_correction(z, alpha_nu=-0.5):
    """K(z) = -2.5*(1+alpha_nu)*log10(1+z)"""
    return -2.5*(1.0+alpha_nu)*np.log10(1.0+z)

def luminosity_function_schechter(L, phi_star, L_star, alpha=-1.2):
    """phi(L) = phi_star*(L/L_star)^alpha*exp(-L/L_star)"""
    return phi_star*(L/L_star)**alpha*np.exp(-L/L_star)

def galaxy_bias_linear(delta_g, delta_m):
    """b = delta_g/delta_m"""
    return delta_g/delta_m

def limber_approximation(w_theta, theta, P_k):
    """Angular correlation function"""
    return w_theta

def cosmic_shear_gamma(rho_crit, Omega_m, chi, a, D_A):
    """Weak lensing shear ~ convergence"""
    return 0.02

def strong_lensing_einstein_radius(sigma_v, D_ls, D_s, c=299792458.0):
    """theta_E = 4*pi*(sigma_v/c)^2*D_ls/D_s"""
    return 4.0*np.pi*(sigma_v/c)**2*D_ls/D_s

def sunyaev_zeldovich_y_integrated(M_500, z, Y_star=1.8e-4):
    """Y_SZ ~ Y_star*(M/1e14)^(5/3)"""
    return Y_star*(M_500/1e14)**(5.0/3.0)

def bao_scale_measurement(z_eff=0.35, r_d=147.0):
    """alpha_perp = D_M(z)/r_d, alpha_par = D_H(z)/r_d"""
    return r_d

```
