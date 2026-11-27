# -*- coding: utf-8 -*-
"""
Elastic anisotropy of a genuinely 2D material (monolayer + vacuum slab
calculation), e.g. Br2Tc2C adsorbed on 2D Tc2C.

Why this is different from the bulk-cubic script
--------------------------------------------------
For a slab calculation, C33, C44, C55, C13, C23 mix in the artificial
vacuum spacing and are NOT physical (that's why they come out tiny/
negative here, near-singular). Only the in-plane block (C11, C12, C22,
C16, C26, C66) is physical, and it must be rescaled by the cell height
Lz (monolayer + vacuum) to convert from "3D-style" GPa (diluted by the
vacuum) to proper 2D areal elastic constants in N/m:

    C2D_ij [N/m] = C3D_ij [Pa] * Lz [m]

This script:
  1) symmetrizes the raw (slightly asymmetric) Cij matrix,
  2) extracts the in-plane 3x3 Voigt block (C11, C12, C16; C12, C22, C26;
     C16, C26, C66),
  3) rescales it to N/m using the vacuum/cell height,
  4) uses elastic.Elastic2D to get the angle-dependent Young's modulus,
     shear modulus and Poisson's ratio,
  5) saves each property as its OWN PNG file (not one combined figure).
"""

import numpy as np
import matplotlib.pyplot as plt

import elastic

# ----------------------------------------------------------------------
# USER INPUT
# ----------------------------------------------------------------------
LABEL = "Br2Tc2C_on_Tc2C"

# Raw Cij from thermo_pw, in kbar (row i, col j), exactly as printed —
# small asymmetry (e.g. C13 vs C31) is normal numerical noise and is
# fixed automatically below.
C_kbar_raw = np.array([
    [829.60866, 179.34926,  -1.91291,   0.00000,   0.00000,   0.00000],
    [179.34926, 829.60866,  -1.91291,   0.00000,   0.00000,   0.00000],
    [ -1.43051,  -1.43051,  -1.32472,   0.00000,   0.00000,   0.00000],
    [  0.00000,   0.00000,   0.00000,  -1.54528,   0.00000,   0.00000],
    [  0.00000,   0.00000,   0.00000,   0.00000,  -1.54528,   0.00000],
    [  0.00000,   0.00000,   0.00000,   0.00000,   0.00000, 325.12970],
])

VACUUM_LZ_ANGSTROM = 32.7809600830  # full cell height (monolayer + vacuum)

N_POINTS = 361  # angular resolution for the in-plane sweep

# ----------------------------------------------------------------------
# 1) Symmetrize the raw matrix (averages e.g. C13 and C31)
# ----------------------------------------------------------------------
C_kbar = 0.5 * (C_kbar_raw + C_kbar_raw.T)

print("Symmetrized Cij (kbar):")
print(np.round(C_kbar, 4))

# ----------------------------------------------------------------------
# 2) Extract the physical in-plane Voigt block: indices 0,1,5 -> 1,2,6
# ----------------------------------------------------------------------
idx = [0, 1, 5]
C_inplane_kbar = C_kbar[np.ix_(idx, idx)]

print("\nIn-plane block used for the 2D elastic tensor (kbar):")
print(np.round(C_inplane_kbar, 4))
print("(C13, C23, C33, C44, C55 are vacuum-slab artifacts and are NOT used)")

# ----------------------------------------------------------------------
# 3) Convert kbar -> 2D areal elastic constants in N/m
#    C2D [N/m] = C3D [Pa] * Lz [m]
#    1 kbar = 1e8 Pa  ;  Lz(m) = Lz(Angstrom) * 1e-10
# ----------------------------------------------------------------------
KBAR_TO_PA = 1e8
LZ_M = VACUUM_LZ_ANGSTROM * 1e-10
C_inplane_Nm = C_inplane_kbar * KBAR_TO_PA * LZ_M

print(f"\nIn-plane 2D elastic constants (N/m), Lz = {VACUUM_LZ_ANGSTROM} Å:")
print(np.round(C_inplane_Nm, 4))

C11, C12, C16 = C_inplane_Nm[0]
_,   C22, C26 = C_inplane_Nm[1]
_,   _,   C66 = C_inplane_Nm[2]

# Quick isotropy check (common for hexagonal/high-symmetry 2D lattices)
iso_check = C66 - (C11 - C12) / 2
print(f"\nIsotropy check: C66 - (C11-C12)/2 = {iso_check:.4f} N/m "
      f"({'isotropic in-plane' if abs(iso_check) < 1e-2 else 'anisotropic in-plane'})")

if abs(C11 - C22) < 1e-6 and abs(iso_check) < 1e-2:
    E2D_iso = C11 - C12**2 / C11
    nu2D_iso = C12 / C11
    print(f"Isotropic 2D Young's modulus  E2D  = {E2D_iso:.3f} N/m")
    print(f"Isotropic 2D shear modulus    G2D  = {C66:.3f} N/m")
    print(f"Isotropic 2D Poisson's ratio  nu2D = {nu2D_iso:.4f}")

# ----------------------------------------------------------------------
# 4) Build the Elastic2D object and sweep the in-plane angle
# ----------------------------------------------------------------------
el2d = elastic.Elastic2D([[C11, C12, C16],
                           [C12, C22, C26],
                           [C16, C26, C66]])

thetas = np.linspace(0, 2 * np.pi, N_POINTS)
E_vals = np.array([el2d.Young(t) for t in thetas])
G_vals = np.array([el2d.shear(t) for t in thetas])
nu_vals = np.array([el2d.Poisson(t) for t in thetas])


def polar_xy(r, t):
    return r * np.cos(t), r * np.sin(t)


# ----------------------------------------------------------------------
# 5) Plot + save each property as its OWN separate PNG
# ----------------------------------------------------------------------
def save_polar_plot(values, color, title, ylabel, filename):
    x, y = polar_xy(values, thetas)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(x, y, color=color, linewidth=2)
    ax.axhline(0, color="lightgray", lw=0.6)
    ax.axvline(0, color="lightgray", lw=0.6)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=12)
    ax.set_xlabel(ylabel)
    ax.set_ylabel(ylabel)
    fig.tight_layout()
    fig.savefig(filename, dpi=200)
    plt.close(fig)
    print(f"Saved {filename}")


save_polar_plot(
    E_vals, "green",
    f"2D Young's modulus — {LABEL}",
    "E (N/m)",
    f"young_modulus_2D_{LABEL}.png",
)

save_polar_plot(
    G_vals, "royalblue",
    f"2D Shear modulus — {LABEL}",
    "G (N/m)",
    f"shear_modulus_2D_{LABEL}.png",
)

save_polar_plot(
    nu_vals, "crimson",
    f"2D Poisson's ratio — {LABEL}",
    "\u03bd (dimensionless)",
    f"poisson_ratio_2D_{LABEL}.png",
)
