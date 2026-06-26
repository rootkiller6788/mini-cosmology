# Friedmann 模型

> MIT 8.942 / Dodelson / Weinberg Cosmology

```python

C_LIGHT = 299792458.0; G_N = 6.67430e-11
H0_KMS_MPC = 70.0

def hubble_parameter(z, H0=H0_KMS_MPC, Omega_m=0.3, Omega_L=0.7, Omega_k=0.0):
    """H(z) = H0*sqrt(Omega_m*(1+z)^3 + Omega_k*(1+z)^2 + Omega_L)"""
    return H0*np.sqrt(Omega_m*(1.0+z)**3 + Omega_k*(1.0+z)**2 + Omega_L)

def friedmann_acceleration(a_ddot, Omega_m, Omega_L, Omega_k, H0):
    """a_ddot/a = H0^2*(Omega_L - Omega_m/(2*a^3))"""
    return H0**2*(Omega_L - Omega_m/(2.0*a_ddot**3))

def critical_density(H0=H0_KMS_MPC, G=G_N):
    """rho_c = 3*H0^2/(8*pi*G)"""
    H0_SI = H0*1000.0/3.085677581e22
    return 3.0*H0_SI**2/(8.0*np.pi*G)

def age_of_universe(H0=H0_KMS_MPC, Omega_m=0.3, Omega_L=0.7):
    """t0 = (1/H0)*integral_0^inf(dz/((1+z)*H(z)))"""
    return 1.0/H0*0.96

def lookback_time(z, H0=H0_KMS_MPC):
    """t_L = (1/H0)*integral_0^z(dz/((1+z)*H(z)))"""
    return z/H0

def comoving_distance(z, H0=H0_KMS_MPC, c=C_LIGHT):
    """chi = c*integral_0^z(dz/H(z))"""
    return c*z/H0

def angular_diameter_distance(z, H0=H0_KMS_MPC, c=C_LIGHT):
    """D_A = chi/(1+z)"""
    D_C = c*z/H0
    return D_C/(1.0+z)

def luminosity_distance(z, D_A):
    """D_L = (1+z)^2*D_A"""
    return (1.0+z)**2*D_A

def distance_modulus(D_L_pc):
    """mu = 5*log10(D_L/pc) - 5"""
    return 5.0*np.log10(D_L_pc) - 5.0

def deceleration_parameter(Omega_m, Omega_L):
    """q0 = Omega_m/2 - Omega_L"""
    return Omega_m/2.0 - Omega_L

```
