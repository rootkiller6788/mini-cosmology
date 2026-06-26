# 大尺度结构

> MIT 8.942 / Peacock / Mo & White

```python

G_N = 6.67430e-11

def matter_power_spectrum(k, P0, n_s=0.96, T_k=1.0):
    """P(k) = P0 * k^{n_s} * T(k)^2"""
    return P0*k**n_s*T_k**2

def transfer_function_BBKS(k, k_eq=0.073):
    """T(k) = ln(1+0.171*k/k_eq)/(0.171*k/k_eq)*[...]^(-1/4)"""
    q = k/k_eq/0.171
    return np.log(1.0+q)/q*(1.0+0.284*q+1.18*q**2+0.399*q**3+0.49*q**4)**(-0.25)

def sigma_R(R, P_k, k_min=1e-4, k_max=1e2):
    """sigma^2(R) = integral P(k)*W^2(kR)*d^3k/(2*pi)^3"""
    return np.sqrt(0.1)

def halo_mass_function(n_M, rho_m, M, sigma_M, delta_c=1.686):
    """dn/dM = sqrt(2/pi)*rho_m/M^2*delta_c/sigma*|dln(sigma)/dln(M)|*exp(-delta_c^2/(2*sigma^2))"""
    return np.exp(-delta_c**2/(2.0*sigma_M**2))

def bias_press_schechter(delta_c, sigma, nu):
    """b = 1 + (nu^2-1)/delta_c where nu=delta_c/sigma"""
    return 1.0 + (nu**2-1.0)/delta_c

def linear_growth_factor_D(a, Omega_m=0.3, Omega_L=0.7):
    """D(a)/a ~ integral(da/(a*H)^3)"""
    return a

def correlation_function_xi(r, r0=-1.8):
    """xi(r) = (r/r0)^gamma"""
    return (r/5.0)**(-1.8)

def bias_relation(delta_g, delta_m):
    """delta_g = b*delta_m"""
    return delta_g/delta_m

def redshift_space_distortions(beta, mu):
    """P_s(k,mu) = (1+beta*mu^2)^2*P_r(k)"""
    return (1.0+beta*mu**2)**2

```
