r"""
Parameters of the three RNA chains, one class for each value of ``rna_model``:
:class:`tis`, :class:`calvados2` and :class:`hps_urry`.

All values are in **kJ/mol, nm, rad, K, Da and elementary charges**. Every bond and angle is
given as ``(equilibrium value, k)`` for the energy 1/2 k (x - x0)^2, the form that OpenMM uses.
A comment gives the published value where the paper uses other units or another form.

``RMIN_2`` is half of the distance of the energy minimum, so two of them add up to the contact
distance. Lambda, epsilon and the matching IDR model are in ``data/rna/<rna_model>.yaml``. The
code that builds the chains is :mod:`topo.core.rna`.

These beads are separate from the ribosome's RNA beads (``P``, ``R``, ``BR`` in
:mod:`topo.parameters.model_parameters`), which have their own radii.
"""

_SIGMA_TO_RMIN_2 = 2 ** (1 / 6) / 2


class tis:
    """Three beads per nucleotide: phosphate (P), sugar (S) and base (A, C, G, U).

    Source: Zhang, Maity & Nguyen, Biophys. J. 125, 3456 (2026), SI Tables S1 to S4, and the
    main text for the stacking constants. The paper uses kcal/mol and Angstrom, and bonds and
    angles without the factor 1/2: its k = 23 kcal/mol/A^2 is 2 * 23 * 4.184 * 100 here.

    Two deliberate differences from the published model:

    * **Backbone bond lengths.** SI Table S1 has the lengths of P(i)-S(i) and S(i)-P(i+1)
      swapped. The values here follow the authors' code and the distances in real RNA
      structures (about 0.45 and 0.37 nm in PDB 1L2X). The force constants are as printed.
    * **Excluded-volume epsilon.** 0.8368 kJ/mol (0.2 kcal/mol), the value TOPO uses for
      disordered protein, in place of the published 1 kcal/mol.
    """

    KB = 0.008308901           # kJ/mol/K; the paper's 0.001985875 kcal/mol/K
    BASES = ("A", "C", "G", "U")

    # SI Table S3. "PT" is the terminal phosphate after the last nucleotide.
    MASS = {"P": 78.9596, "S": 117.0557, "PT": 80.9742,
            "A": 134.0472, "C": 110.036, "G": 150.132, "U": 111.02}

    # The radius R_i of SI Table S3. The published repulsion, eps*[(R/r)^12 - 2(R/r)^6 + 1] for
    # r < R = R_i + R_j, has its minimum at R, so R_i is an Rmin/2 as printed and needs no
    # factor 2^(1/6). Used for every partner, RNA or protein; the only exception is a pair of
    # bases, whose contact distance is BASE_BASE_CONTACT.
    RMIN_2 = {"P": 0.189, "S": 0.261, "PT": 0.189,
              "A": 0.252, "C": 0.243, "G": 0.27, "U": 0.243}
    BASE_BASE_CONTACT = 0.32

    PHOSPHATE_CHARGE = -1.0
    TERMINAL_CHARGE = 0.0      # SI Table S3 (bead P3)

    # Bonds (r0, k). Published k: 23, 64 and 10 kcal/mol/A^2.
    BOND_P_S = (0.4601, 19246.4)            # P(i)-S(i)
    BOND_S_P = (0.38157, 53555.2)           # S(i)-P(i+1), and S-PT
    BOND_S_B = {"A": (0.48515, 8368.0), "C": (0.42738, 8368.0),
                "G": (0.49659, 8368.0), "U": (0.42733, 8368.0)}

    # Angles (theta0, k). Published k: 20 and 5 kcal/mol/rad^2.
    ANGLE_P_S_P = (1.4440, 167.36)           # P(i)-S(i)-P(i+1)
    ANGLE_S_P_S = (1.5256, 167.36)           # S(i)-P(i+1)-S(i+1)
    ANGLE_P_S_B = {"A": (1.7029, 41.84), "C": (1.5803, 41.84),
                   "G": (1.7690, 41.84), "U": (1.5735, 41.84)}      # P(i)-S(i)-B(i)
    ANGLE_B_S_P = {"A": (1.9259, 41.84), "C": (1.9655, 41.84),
                   "G": (1.9150, 41.84), "U": (1.9663, 41.84)}      # B(i)-S(i)-P(i+1)

    # Stacking between bases i and i+1:
    #   U = U0 / [1 + K_R (r - r0)^2 + K_PHI dphi1^2 + K_PHI dphi2^2]
    #   U0 = -h + kB (T - Tm) s
    STACK_K_R = 140.0          # 1/nm^2 (1.4 / A^2)
    STACK_K_PHI = 4.0          # 1/rad^2
    STACK_PHI1 = -2.58684      # P(i)-S(i)-P(i+1)-S(i+1)
    STACK_PHI2 = 3.07135       # P(i+2)-S(i+1)-P(i+1)-S(i)

    # 5'->3' step: (h, s, Tm, r0). s has no unit, because it is multiplied by kB.
    STACKING = {
        "AA": (20.83632, -0.309, 299.15, 0.4180653),
        "AC": (20.79448, -0.7, 299.15, 0.38260185),
        "AG": (23.99524, 5.28, 341.15, 0.44255305),
        "AU": (20.79448, -0.289, 299.15, 0.38260185),
        "CA": (20.66896, -0.309, 299.15, 0.4701058),
        "CC": (19.6648, -1.567, 286.15, 0.4250091),
        "CG": (22.8028, 0.3, 315.15, 0.4979076),
        "CU": (19.6648, -1.567, 286.15, 0.42273615),
        "GA": (23.982688, 5.24, 341.15, 0.4012856),
        "GC": (24.196072, 4.0, 343.15, 0.3678436),
        "GG": (25.932432, 7.346, 366.15, 0.4242725),
        "GU": (23.8488, 2.2, 338.15, 0.3661693),
        "UA": (20.765192, -0.319, 299.15, 0.4701058),
        "UC": (19.62296, -1.567, 286.15, 0.4267918),
        "UG": (23.8488, 2.2, 338.15, 0.4997756),
        "UU": (17.1544, -3.563, 252.15, 0.4245365),
    }

    @classmethod
    def stacking_depth(cls, step: str, temperature: float) -> float:
        """U0 (kJ/mol) of a 5'->3' step such as ``"AG"`` at ``temperature`` (K)."""
        h, s, tm, _ = cls.STACKING[step]
        return -h + cls.KB * (temperature - tm) * s

    @classmethod
    def contact_distance(cls, type_i: str, type_j: str) -> float:
        """RNA-RNA contact distance (nm) between two bead types."""
        if type_i in cls.BASES and type_j in cls.BASES:
            return cls.BASE_BASE_CONTACT
        return cls.RMIN_2[type_i] + cls.RMIN_2[type_j]


class calvados2:
    """CALVADOS RNA. Two beads per nucleotide: backbone (P: phosphate and ribose) and base (B).

    Source: the authors' code, https://github.com/KULL-Centre/CALVADOS (commit b17e255,
    ``examples/single_RNA`` and ``calvados/components.py``). The model is described in Yasuda et
    al., J. Chem. Theory Comput. (2025), https://doi.org/10.1021/acs.jctc.4c01646. The system
    file of the authors' own runs (https://github.com/KULL-Centre/_2024_yasuda_RNA, commit
    c421eca) has the same force parameters. All four bases share one bead, so the sequence has
    no effect on the energy.
    """

    MASS = {"P": 194.1, "B": 126.3}
    CHARGE = {"P": -1.0, "B": 0.0}
    SIGMA = {"P": 0.6954, "B": 0.6238}
    RMIN_2 = {bead: _SIGMA_TO_RMIN_2 * sigma for bead, sigma in SIGMA.items()}

    BOND_P_P = (0.59, 1400.0)      # P(i)-P(i+1)
    BOND_P_B = (0.54, 2200.0)      # P(i)-B(i)
    ANGLE_P_P_P = (3.141592653589793, 4.2)

    # Stacking of B(i) and B(i+1): Ashbaugh-Hatch with sigma = 0.4 nm, times STACK_SCALE.
    STACK_RMIN = 2 ** (1 / 6) * 0.4
    STACK_SCALE = 15.0


class hps_urry:
    """HPS RNA. One bead per nucleotide; bonds are the only bonded term.

    The nucleotide values are those of **HPS-KR**: Regy, Dignon, Zheng, Kim & Mittal, Nucleic
    Acids Res. 48, 12593 (2020), Table 1, https://doi.org/10.1093/nar/gkaa1099. The option has
    the name of the protein model it is used with, HPS-Urry. No publication was found that tests
    this pair. All numbers, including the bond, are taken from ``hps_kr`` in the ``cosmo``
    package (commit 3b53b4e). The paper prints a bond constant of 1000 kJ/mol/nm^2 instead of
    8368.
    """

    BASES = ("A", "C", "G", "U")
    MASS = {"A": 329.2, "C": 305.2, "G": 345.2, "U": 306.2}
    CHARGE = -1.0
    SIGMA = {"A": 0.844, "C": 0.822, "G": 0.851, "U": 0.817}
    RMIN_2 = {base: _SIGMA_TO_RMIN_2 * sigma for base, sigma in SIGMA.items()}

    BOND = (0.5, 8368.0)
