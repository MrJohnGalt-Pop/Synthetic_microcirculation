import numpy as np


# Input parameters
D = 8.0                 # vessel diameter, micrometres (um)
HD = 0.45               # discharge haematocrit
mu_plasma = 1.25        # plasma dynamic viscosity, mPa.s


def pries_coefficient(diameter_um):
    """Return the Pries haematocrit coefficient C."""
    return (
        (0.8 + np.exp(-0.075 * diameter_um))
        * (1.0 / (1.0 + 1e-11 * diameter_um**12) - 1.0)
        + 1.0 / (1.0 + 1e-11 * diameter_um**12)
    )


def haematocrit_factor(haematocrit, coefficient):
    """Return the viscosity correction relative to HD = 0.45."""
    return (
        ((1.0 - haematocrit) ** coefficient - 1.0)
        / ((1.0 - 0.45) ** coefficient - 1.0)
    )


def relative_viscosity_in_vitro(diameter_um, haematocrit):
    """Pries relation for blood flowing in a glass tube."""
    coefficient = pries_coefficient(diameter_um)

    mu_045 = (
        220.0 * np.exp(-1.3 * diameter_um)
        + 3.2
        - 2.44 * np.exp(-0.06 * diameter_um**0.645)
    )

    return 1.0 + (mu_045 - 1.0) * haematocrit_factor(
        haematocrit, coefficient
    )


def relative_viscosity_in_vivo(diameter_um, haematocrit):
    """Pries relation for blood flowing in a living microvessel."""
    if diameter_um <= 1.1:
        raise ValueError("The in-vivo relation requires D > 1.1 um.")

    coefficient = pries_coefficient(diameter_um)

    mu_045_star = (
        6.0 * np.exp(-0.085 * diameter_um)
        + 3.2
        - 2.44 * np.exp(-0.06 * diameter_um**0.645)
    )

    diameter_factor = (diameter_um / (diameter_um - 1.1)) ** 2

    return (
        1.0
        + (mu_045_star - 1.0)
        * haematocrit_factor(haematocrit, coefficient)
        * diameter_factor
    ) * diameter_factor


mu_rel_vitro = relative_viscosity_in_vitro(D, HD)
mu_rel_vivo = relative_viscosity_in_vivo(D, HD)

# Multiplication by plasma viscosity gives dynamic viscosity in mPa.s.
mu_vitro_mpa_s = mu_plasma * mu_rel_vitro
mu_vivo_mpa_s = mu_plasma * mu_rel_vivo

# 1 mPa.s = 1e-3 Pa.s
mu_vitro_pa_s = mu_vitro_mpa_s * 1e-3
mu_vivo_pa_s = mu_vivo_mpa_s * 1e-3

print(f"Diameter:              {D:.3f} um")
print(f"Discharge haematocrit: {HD:.3f}")
print(f"Plasma viscosity:      {mu_plasma:.6f} mPa.s")
print()
print("In-vitro glass-tube model")
print(f"  Relative viscosity:  {mu_rel_vitro:.6f}")
print(f"  Dynamic viscosity:   {mu_vitro_mpa_s:.6f} mPa.s")
print(f"  Dynamic viscosity:   {mu_vitro_pa_s:.9f} Pa.s")
print()
print("In-vivo microvessel model")
print(f"  Relative viscosity:  {mu_rel_vivo:.6f}")
print(f"  Dynamic viscosity:   {mu_vivo_mpa_s:.6f} mPa.s")
print(f"  Dynamic viscosity:   {mu_vivo_pa_s:.9f} Pa.s")
