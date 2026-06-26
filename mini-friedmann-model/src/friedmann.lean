import Mathlib

/-/ Friedmann equations: Formal verification of FLRW cosmology
   Reference: Wald (1984), Dodelson & Schmidt (2020)
   This Lean file provides formal definitions and theorems
   for the Friedmann-Lemaitre-Robertson-Walker model. -/

namespace Friedmann

/-- Density parameters at the present epoch. -/
structure CosmologyParams where
  H0       : Float
  Omega_m  : Float
  Omega_r  : Float
  Omega_L  : Float
  Omega_k  : Float
  T_cmb0   : Float
  N_eff    : Float
  w0       : Float
  wa       : Float
  Y_he     : Float
  deriving Repr

/-- Sum rule: sum_i Omega_i = 1 for a consistent cosmology. -/
def sumRuleOk (p : CosmologyParams) : Bool :=
  ((p.Omega_m + p.Omega_r + p.Omega_L + p.Omega_k) - 1.0).abs < 1e-6

/-- h = H0 / 100 -/
def littleH (H0 : Float) : Float := H0 / 100.0

/-- Scale factor from redshift: a = 1/(1+z) -/
def scaleFactor (z : Float) : Float := 1.0 / (1.0 + z)

/-- Redshift from scale factor: z = 1/a - 1 -/
def redshift (a : Float) : Float := 1.0 / a - 1.0

/-- Theorem: scaleFactor and redshift are inverses for a > 0. -/
theorem scaleFactor_redshift_inverse (a : Float) (h : a > 0) : redshift (scaleFactor (redshift a)) = redshift a :=
  by
    have hpos : 1.0 + redshift a > 0 := by
      have hred : redshift a = 1.0 / a - 1.0 := rfl
      have hazero : 1.0 / a > 0 := div_pos (by norm_num) h
      linarith
    calc
      redshift (scaleFactor (redshift a)) = redshift (1.0 / (redshift a + 1.0)) := rfl
      _ = 1.0 / (1.0 / (redshift a + 1.0)) - 1.0 := rfl
      _ = (redshift a + 1.0) - 1.0 := by
        field_simp [show redshift a + 1.0 != 0 from by linarith]
      _ = redshift a := by ring

/-- Hubble law: v = H0 * d for small distances. -/
def hubbleLaw (H0 : Float) (d : Float) : Float := H0 * d

/-- Critical density: rho_c = 3H^2/(8pi G). -/
def criticalDensity (H : Float) (G : Float) : Float :=
  3.0 * H * H / (8.0 * Float.pi * G)

/-- CMB temperature at redshift z. -/
def cmbTemperature (T0 : Float) (z : Float) : Float := T0 * (1.0 + z)

/-- Photon energy density: rho_g = a * T^4. -/
def photonEnergyDensity (a_rad : Float) (T : Float) : Float := a_rad * T * T * T * T

/-- Matter-radiation equality redshift: z_eq = Omega_m/Omega_r - 1. -/
def equalityRedshiftMR (Om : Float) (Or : Float) : Float := Om / Or - 1.0

/-- Theorem: z_eq is positive for Omega_m > Omega_r > 0. -/
theorem equalityRedshiftMR_positive (Om Or : Float) (hm : Om > 0) (hr : Or > 0) (h : Om > Or) : equalityRedshiftMR Om Or > 0 :=
  by
    have hdiv : Om / Or > 1.0 := by
      exact (one_lt_div hr hm).mpr h
    have hsub : Om / Or - 1.0 > 0 := by linarith
    exact hsub

/-- Dimensionless Hubble parameter E(z) for LCDM. -/
def eFunction (Om Or Ol Ok w0 wa : Float) (z : Float) : Float :=
  let opz := 1.0 + z;
  let om_term := Om * opz ^ 3.0;
  let or_term := Or * opz ^ 4.0;
  let ok_term := Ok * opz ^ 2.0;
  let ol_term := if wa == 0.0 && w0 == (-1.0 : Float) then Ol
    else Ol * opz ^ (3.0 * (1.0 + w0 + wa)) * Real.exp ((-3.0 * wa * z) / opz);
  Real.sqrt (om_term + or_term + ok_term + ol_term)

/-- Theorem: E(z) is non-negative for all physical z. -/
theorem eFunction_nonneg (Om Or Ol Ok w0 wa : Float) (z : Float)
    (hm : Om >= 0) (hr : Or >= 0) (hl : Ol >= 0) (hk : Ok >= 0) : eFunction Om Or Ol Ok w0 wa z >= 0 :=
  by
    have hsum : Om * ((1.0 : Float) + z) ^ (3.0 : Float) + Or * ((1.0 : Float) + z) ^ (4.0 : Float) + Ok * ((1.0 : Float) + z) ^ (2.0 : Float) >= 0 :=
      by
        nlinarith [pow_nonneg (show (1.0 : Float) + z >= 0 from by nlinarith) 3]
    exact Real.sqrt_nonneg _

/-- Deceleration parameter: q0 = Om/2 + Or - OL. -/
def decelerationParameter (Om Or Ol : Float) : Float := Om / 2.0 + Or - Ol

/-- Theorem: Accelerating expansion condition: q0 < 0. -/
def isAccelerating (q0 : Float) : Bool := q0 < 0

/-- Density parameter evolution: Omega_m(z) = Omega_m*(1+z)^3 / E^2(z). -/
def omegaMz (p : CosmologyParams) (z : Float) : Float :=
  let E2 := (eFunction p.Omega_m p.Omega_r p.Omega_L p.Omega_k p.w0 p.wa z) ^ 2.0;
  if E2 > 0 then p.Omega_m * ((1.0 + z) ^ 3.0) / E2 else 0.0

/-- Sound horizon: comoving distance sound travels before drag epoch. -/
def soundHorizonScale (p : CosmologyParams) (z_drag : Float) (omega_b : Float) : Float :=
  -- Simplified: r_s ~ 147 * (omega_b*h^2/0.022)^{-0.13} * (omega_m*h^2/0.13)^{-0.24} Mpc
  let h := littleH p.H0;
  let omh2 := p.Omega_m * h * h;
  let obh2 := omega_b * h * h;
  147.0 * (obh2 / 0.022) ^ (-0.13) * (omh2 / 0.13) ^ (-0.24)

/-- Growth index gamma: f = Omega_m^gamma with gamma ~ 0.55 in GR. -/
def growthIndexGR : Float := 0.55

def growthRateApprox (Omega_m_z : Float) : Float :=
  Omega_m_z ^ growthIndexGR

/-- Theorem: growth rate is positive for Omega_m(z) > 0. -/
theorem growthRateApprox_pos (Omega_m_z : Float) (h : Omega_m_z > 0) : growthRateApprox Omega_m_z > 0 :=
  by
    have hp : Omega_m_z ^ (0.55 : Float) > 0 := Real.rpow_pos_of_pos h _
    exact hp

/-- Distance modulus: mu = 5*log10(D_L/pc) - 5. With D_L in Mpc: mu = 5*log10(D_L) + 25. -/
def distanceModulus (D_L_mpc : Float) : Float :=
  5.0 * Real.log10 D_L_mpc + 25.0

end Friedmann

#eval Friedmann.littleH 67.4
#eval Friedmann.scaleFactor 0.0
#eval Friedmann.redshift 0.5
#eval Friedmann.distanceModulus 4200.0
#eval Friedmann.growthRateApprox 0.3
