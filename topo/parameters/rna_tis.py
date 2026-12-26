r"""
Parameters of the TIS RNA chain (``rna_model = tis``, three beads per nucleotide).

Source: Zhang, Maity & Nguyen, Biophys. J. 125, 3456 (2026), SI Tables S1 to S4, and
the main text for the stacking constants. Values are kept in the published units
(kcal/mol, Angstrom, radian, kelvin) so that they can be compared with the paper; the
builder (:mod:`topo.core.rna`) converts them.

Two deliberate differences from the published model:

* **Backbone bond lengths.** SI Table S1 has the lengths of P(i)-S(i) and S(i)-P(i+1)
  swapped. The values here follow the authors' code and the distances in real RNA
  structures (about 4.5 A and 3.7 A in PDB 1L2X). The force constants are as printed.
* **Excluded-volume epsilon.** 0.2 kcal/mol, the value TOPO uses for disordered protein,
  in place of the published 1 kcal/mol. It is stored with lambda in ``data/rna/tis.yaml``.

These bead types are separate from the ribosome's RNA beads (``P``, ``R``, ``BR`` in
:mod:`topo.parameters.model_parameters`), which have their own radii.
"""

KB_KCAL = 0.001985875          # kcal/mol/K, the value used with the published h and s

BASES = ("A", "C", "G", "U")

# Mass (Da), SI Table S3. "PT" is the terminal phosphate after the last nucleotide.
MASS = {"P": 78.9596, "S": 117.0557, "PT": 80.9742,
        "A": 134.0472, "C": 110.036, "G": 150.132, "U": 111.02}

# Rmin/2 (A), the radius R_i of SI Table S3. The published repulsion,
# eps*[(R/r)^12 - 2(R/r)^6 + 1] for r < R = R_i + R_j, has its minimum at R, so R_i is an
# Rmin/2 as printed and needs no factor 2^(1/6). Used for every partner, RNA or protein;
# the only exception is a pair of bases, whose contact distance is BASE_BASE_CONTACT.
RMIN_2 = {"P": 1.89, "S": 2.61, "PT": 1.89,
          "A": 2.52, "C": 2.43, "G": 2.70, "U": 2.43}
BASE_BASE_CONTACT = 3.2

PHOSPHATE_CHARGE = -1.0
TERMINAL_CHARGE = 0.0          # SI Table S3 (bead P3)

# Bonds: U = k (r - r0)^2, as (k in kcal/mol/A^2, r0 in A).
BOND_P_S = (23.0, 4.601)       # P(i)-S(i)
BOND_S_P = (64.0, 3.8157)      # S(i)-P(i+1), and S-PT
BOND_S_B = {"A": (10.0, 4.8515), "C": (10.0, 4.2738),
            "G": (10.0, 4.9659), "U": (10.0, 4.2733)}

# Angles: U = k (theta - theta0)^2, as (k in kcal/mol/rad^2, theta0 in rad).
ANGLE_P_S_P = (20.0, 1.4440)   # P(i)-S(i)-P(i+1)
ANGLE_S_P_S = (20.0, 1.5256)   # S(i)-P(i+1)-S(i+1)
ANGLE_P_S_B = {"A": (5.0, 1.7029), "C": (5.0, 1.5803),   # P(i)-S(i)-B(i)
               "G": (5.0, 1.7690), "U": (5.0, 1.5735)}
ANGLE_B_S_P = {"A": (5.0, 1.9259), "C": (5.0, 1.9655),   # B(i)-S(i)-P(i+1)
               "G": (5.0, 1.9150), "U": (5.0, 1.9663)}

# Stacking between bases i and i+1:
#   U = U0 / [1 + K_R (r - r0)^2 + K_PHI dphi1^2 + K_PHI dphi2^2]
#   U0 = -h + kB (T - Tm) s
STACK_K_R = 1.4                # 1/A^2
STACK_K_PHI = 4.0              # 1/rad^2
STACK_PHI1 = -2.58684          # P(i)-S(i)-P(i+1)-S(i+1)
STACK_PHI2 = 3.07135           # P(i+2)-S(i+1)-P(i+1)-S(i)

# 5'->3' step: (h in kcal/mol, s, Tm in K, r0 in A)
STACKING = {
    "AA": (4.980, -0.309, 299.15, 4.1806530),
    "AC": (4.970, -0.700, 299.15, 3.8260185),
    "AG": (5.735, 5.280, 341.15, 4.4255305),
    "AU": (4.970, -0.289, 299.15, 3.8260185),
    "CA": (4.940, -0.309, 299.15, 4.7010580),
    "CC": (4.700, -1.567, 286.15, 4.2500910),
    "CG": (5.450, 0.300, 315.15, 4.9790760),
    "CU": (4.700, -1.567, 286.15, 4.2273615),
    "GA": (5.732, 5.240, 341.15, 4.0128560),
    "GC": (5.783, 4.000, 343.15, 3.6784360),
    "GG": (6.198, 7.346, 366.15, 4.2427250),
    "GU": (5.700, 2.200, 338.15, 3.6616930),
    "UA": (4.963, -0.319, 299.15, 4.7010580),
    "UC": (4.690, -1.567, 286.15, 4.2679180),
    "UG": (5.700, 2.200, 338.15, 4.9977560),
    "UU": (4.100, -3.563, 252.15, 4.2453650),
}


def stacking_depth(step: str, temperature: float) -> float:
    """U0 (kcal/mol) of a 5'->3' step such as ``"AG"`` at ``temperature`` (K)."""
    h, s, tm, _ = STACKING[step]
    return -h + KB_KCAL * (temperature - tm) * s


def contact_distance(type_i: str, type_j: str) -> float:
    """RNA-RNA contact distance (A) between two bead types."""
    if type_i in BASES and type_j in BASES:
        return BASE_BASE_CONTACT
    return RMIN_2[type_i] + RMIN_2[type_j]
