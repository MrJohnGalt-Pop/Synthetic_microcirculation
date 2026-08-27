import math
import numpy as np

# -----------------------------
# Fluid properties
# -----------------------------
rho_real = 1060       # blood density, kg/m^3
mu_real = 0.001563652      # blood dynamic viscosity, Pa.s

rho_syn = 1413        # water(1000),gear oil(859 at 10C), honey(1413 at 30C) density, kg/m^3
mu_syn = 3.873       # water(0.001), gear oil(0.768), honey(3.873) dynamic viscosity, Pa.s

# -----------------------------
# Real biological geometry
# -----------------------------
D_cap_real = 8e-6     # real capillary diameter, m
U_cap_real = 1e-3     # real capillary velocity, m/s = 1 mm/s
D_art_real = 1.04e-5    # real arteriole/inlet diameter, m

# -----------------------------
# Synthetic geometry
# -----------------------------
D_cap_syn_old = 4e-3
reduction_factor = 0.55

D_cap_syn = D_cap_syn_old * reduction_factor

scale = D_cap_syn / D_cap_real
D_art_syn = D_art_real * scale

# -----------------------------
# Junction structure
# -----------------------------
N_cap_per_inlet = 3

# -----------------------------
# Reynolds similarity
# -----------------------------
U_cap_syn = (
    U_cap_real
    * (rho_real / rho_syn)
    * (mu_syn / mu_real)
    * (D_cap_real / D_cap_syn)
)

# -----------------------------
# Flow conservation
# -----------------------------
A_cap_syn = math.pi * (D_cap_syn / 2)**2
A_art_syn = math.pi * (D_art_syn / 2)**2

Q_cap_syn = U_cap_syn * A_cap_syn
Q_inlet_syn = N_cap_per_inlet * Q_cap_syn
U_inlet_syn = Q_inlet_syn / A_art_syn

# -----------------------------
# Reynolds check
# -----------------------------
Re_cap_real = rho_real * U_cap_real * D_cap_real / mu_real
Re_cap_syn = rho_syn * U_cap_syn * D_cap_syn / mu_syn


# -----------------------------
# Dp Expected
# -----------------------------
L_cap_syn = 1.1e-2
Dp = (128*mu_syn*L_cap_syn*Q_cap_syn)/(np.pi*D_cap_syn**4)


# -----------------------------
# Output
# -----------------------------
print(f"Reduced synthetic capillary diameter: {D_cap_syn:.6e} m")
print(f"Reduced synthetic inlet diameter:     {D_art_syn:.6e} m")

print(f"\nReal capillary Reynolds number:      {Re_cap_real:.6e}")
print(f"Synthetic capillary Reynolds number: {Re_cap_syn:.6e}")

print(f"\nSynthetic capillary velocity: {U_cap_syn:.6e} m/s")
print(f"Synthetic capillary velocity: {U_cap_syn*1000:.6e} mm/s")

print(f"\nSynthetic capillary flow rate: {Q_cap_syn:.6e} m^3/s")

print(f"\nRequired inlet flow rate: {Q_inlet_syn:.6e} m^3/s")
print(f"Required inlet flow rate: {Q_inlet_syn*60*1e6:.6e} mL/min")

print(f"\nSynthetic inlet velocity: {U_inlet_syn:.6e} m/s")
print(f"Synthetic inlet velocity: {U_inlet_syn*1000:.6e} mm/s")

print(f"Pressure Drop in each capillary sector: {Dp:.6e} Pa")