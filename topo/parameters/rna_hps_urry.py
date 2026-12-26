r"""
Parameters of the HPS RNA chain (``rna_model = hps_urry``, one bead per nucleotide).

The nucleotide values are those of **HPS-KR**: Regy, Dignon, Zheng, Kim & Mittal, Nucleic Acids
Res. 48, 12593 (2020), Table 1, https://doi.org/10.1093/nar/gkaa1099. The option has the name of
the protein model it is used with, HPS-Urry. No publication was found that tests this pair.
All numbers, including the bond, are taken from ``hps_kr`` in the ``cosmo`` package (commit
3b53b4e). The paper prints a bond constant of 1000 kJ/mol/nm^2 instead of 8368.

Units are nm, kJ/mol and Da. The bond uses 1/2 k (r - r0)^2; the chain has no angle and no
stacking term. Lambda and epsilon are in ``data/rna/hps_urry.yaml``.
"""

BASES = ("A", "C", "G", "U")
MASS = {"A": 329.2, "C": 305.2, "G": 345.2, "U": 306.2}
CHARGE = -1.0

# Published sigma (nm). Rmin/2 = 2^(1/6) sigma / 2, so that two Rmin/2 add up to the distance
# of the energy minimum.
SIGMA = {"A": 0.844, "C": 0.822, "G": 0.851, "U": 0.817}
RMIN_2 = {base: 2 ** (1 / 6) * sigma / 2 for base, sigma in SIGMA.items()}

BOND = (0.5, 8368.0)           # r0, k
