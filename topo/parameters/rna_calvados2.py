r"""
Parameters of the CALVADOS RNA chain (``rna_model = calvados2``, two beads per nucleotide).

Source: the authors' code, https://github.com/KULL-Centre/CALVADOS (commit b17e255,
``examples/single_RNA`` and ``calvados/components.py``). The model is described in Yasuda et
al., J. Chem. Theory Comput. (2025), https://doi.org/10.1021/acs.jctc.4c01646. The system file
of the authors' own runs (https://github.com/KULL-Centre/_2024_yasuda_RNA, commit c421eca) has
the same force parameters.

Units are nm, kJ/mol, rad and Da. Bonds and the angle use 1/2 k (x - x0)^2. All four bases
share one bead, so the sequence has no effect on the energy. Lambda and epsilon are in
``data/rna/calvados2.yaml``.
"""

# Bead types: "P", the backbone (phosphate and ribose), and "B", the base.
MASS = {"P": 194.1, "B": 126.3}
CHARGE = {"P": -1.0, "B": 0.0}

# Published sigma (nm). Rmin/2 = 2^(1/6) sigma / 2, so that two Rmin/2 add up to the distance
# of the energy minimum.
SIGMA = {"P": 0.6954, "B": 0.6238}
RMIN_2 = {bead: 2 ** (1 / 6) * sigma / 2 for bead, sigma in SIGMA.items()}

BOND_P_P = (0.59, 1400.0)      # P(i)-P(i+1): r0, k
BOND_P_B = (0.54, 2200.0)      # P(i)-B(i)
ANGLE_P_P_P = (3.141592653589793, 4.2)     # theta0, k

# Stacking of B(i) and B(i+1): Ashbaugh-Hatch with a smaller sigma, times STACK_SCALE.
STACK_RMIN = 2 ** (1 / 6) * 0.4
STACK_SCALE = 15.0
