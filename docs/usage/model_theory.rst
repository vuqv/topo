The TOPO model: theory and force field
======================================

This page explains what TOPO actually simulates: the coarse-graining choice
and every term in the potential energy function, with its functional form,
constants, and where the parameters come from. It is written for a reader who
knows classical molecular dynamics but has never used TOPO. If you only want to
*run* a simulation, the :doc:`tutorials <../tutorials/index>` and the
:doc:`simulation_control` reference are enough; come here when you want to know
*why* the model behaves the way it does, or to cite the energy terms.

Everything below is implemented in :mod:`topo.core.system` (the force objects)
and :mod:`topo.utils.nonbonded` (the contact energies); the numbers quoted are
the values hard-coded there.


What kind of model is this?
---------------------------

TOPO is a unified structure-based (Gō-like) coarse-grained model for globular
and disordered proteins. *Unified* is the operative word: one Cα force field
covers the whole spectrum below. Native contacts are a list of 12-10-6 bonds, and
one Ashbaugh–Hatch force evaluates every other pair, folded and disordered alike
(:ref:`bead-registry`). A residue's regime is decided by the native contacts it
has and by the *parameter values* of its other pairs:

* Folded proteins and folded domains: the classical Gō regime described in
  the rest of this page: native contacts from the input structure, per-domain
  ``nscale`` calibration (:doc:`domain_definition`).
* Multi-domain proteins with intrinsically disordered regions (IDRs):
  ordered and disordered residues coexist in one chain. Residues listed in a
  ``disordered:`` block get no native contacts; instead they interact through a
  transferable, sequence-dependent well on an Ashbaugh–Hatch 12-6 written in the
  :math:`\lambda` form, which decouples the attraction from the excluded volume.
  The residue-pair table :math:`\lambda_{ij}` comes from the parameter set named by
  ``model:`` (``bt``, the default, is a scaled Betancourt–Thirumalai term;
  ``hps_urry`` uses the HPS-Urry hydropathy scale; ``calvados2`` uses the
  CALVADOS 2 stickiness scale).
  The folded domains keep their structure-based native contacts.
  Folded–IDR pairs take the same sequence-dependent well as IDR–IDR pairs (the
  depth is a property of the two residue types, not of the regions they sit in) so
  an IDR can transiently associate with a domain surface, but never through a
  native (fold-encoding) contact.
* Fully disordered proteins (IDPs): the limiting case where *every* residue
  is disordered. No Gō contacts remain and the model reduces to a transferable
  Cα polymer; the default ``bt`` parameter set is calibrated against
  SAXS :math:`R_g` for an 18-IDP benchmark.

This page describes the shared force field: every term below applies in all
three regimes, and the sections on the :ref:`contact potential
<theory-contacts>` and on :ref:`Rmin_2 <theory-rmin2-transferable>` say exactly
which parameters change when a residue is disordered. The disorder-specific
energy function, the ``domain.yaml`` syntax, and the calibration are documented
in :doc:`disordered_regions`.

Three choices define the model in all three regimes:

* Coarse-graining: one bead per residue. TOPO reads an all-atom PDB/CIF
  structure and keeps only the alpha-carbon (Cα) atom of each residue
  (:meth:`~topo.core.system.system.getCAlphaOnly`). A 106-residue protein
  becomes 106 beads. Each bead carries the mass and charge of its amino-acid type
  (table below) and an excluded-volume radius that is derived from the
  structure for folded residues and taken from the per-type table for
  disordered ones (see :ref:`theory-rmin2-transferable`). Consecutive Cα beads
  *of the same chain* are bonded in sequence.

* Structure-based: the native fold is the energy minimum. Unlike a transferable
  force field, the energy function is built *from the input structure itself*:
  the pairs of residues that are in contact in your folded PDB are given
  attractive wells centred at their native distances, and everything else is
  repulsive (residues declared disordered are exempt: they get no native
  contacts at all). The crystal/NMR structure you provide therefore defines
  the global energy minimum of the folded part. This is what makes TOPO efficient for studying
  folding, unfolding, domain motions, and thermal/mechanical stability: the
  thermodynamic reference state is known by construction.

* Implicit solvent, implicit ions. There is no explicit water. Solvent enters
  through the Langevin thermostat (friction + random force) and through screened
  electrostatics (Debye–Hückel, below). A simulation is therefore typically run
  without a periodic box (``pbc = no``); the box and barostat options exist
  for the rarer cases where you want them.


The potential energy function
------------------------------

The total potential energy is a sum of bonded terms (chain geometry) and
non-bonded terms (electrostatics + structure-based contacts):

.. math::

   U_\mathrm{total}
   = \underbrace{\sum_\mathrm{bonds} U_\mathrm{bond}
              + \sum_\mathrm{angles} U_\mathrm{angle}
              + \sum_\mathrm{torsions} U_\mathrm{torsion}}_{\text{bonded (local geometry)}}
   + \underbrace{\sum_{i<j} U^\mathrm{el}_{ij}
              + \sum_{i<j} U^\mathrm{nb}_{ij}}_{\text{non-bonded (long-range)}}

Each term maps to one OpenMM force object, and each appears as its own column in
the run log (see :doc:`outputs`), so you can monitor them separately:

.. list-table::
   :header-rows: 1
   :widths: 26 30 44

   * - Term
     - OpenMM force
     - Log column (force group)
   * - Harmonic bonds *(flexible mode only)*
     - ``HarmonicBondForce``
     - ``Harmonic Bond Energy``
   * - Angles (Gaussian)
     - ``CustomAngleForce``
     - ``Gaussian Angle Energy``
   * - Torsions (periodic)
     - ``PeriodicTorsionForce``
     - ``Periodic Torsion Energy``
   * - Electrostatics (Yukawa)
     - ``CustomNonbondedForce``
     - ``Yukawa Energy``
   * - Native contacts
     - ``CustomBondForce``
     - ``Native Contact Energy``
   * - Every other pair (excluded volume, IDR and RNA attraction)
     - ``CustomNonbondedForce``
     - ``Ashbaugh-Hatch Energy``

.. note::

   Units. TOPO works internally in OpenMM's MD unit system: nm for
   length, kJ/mol for energy, ps for time, K for temperature, bar
   for pressure, and elementary charge e. Many parameters were originally
   expressed in kcal/mol and Å; both the original and converted values are given
   below.


Bonded terms (chain geometry)
-----------------------------

These three terms reproduce the local geometry of the Cα backbone: the
fixed Cα–Cα spacing, the backbone bending preference, and the
sequence-dependent torsional preference.

Bonds
~~~~~

Adjacent Cα beads are held at the canonical virtual-bond length. TOPO offers two
mutually exclusive treatments, selected by ``constraints`` in ``md.ini``:

* Flexible (default, ``constraints = None``). Each bond is a harmonic spring
  and there are no constraints:

  .. math::

     U_\mathrm{bond}(r) = \tfrac{1}{2}\,k_b\,(r - r_0)^2

  with force constant :math:`k_b = 41840\ \mathrm{kJ\,mol^{-1}\,nm^{-2}}`.
  This is 50 kcal mol\ :sup:`-1` Å\ :sup:`-2` in the CHARMM form
  :math:`K_b (r - r_0)^2`, which has no factor 1/2: 50 × 4.184 × 100 = 20920,
  times 2 for the OpenMM form above. The beads are heavy, so the bond period
  (about 160 fs or more) is long enough for the 15 fs (0.015 ps) time step.

* Rigid (``constraints = AllBonds``). Each bond is a *holonomic distance
  constraint* at the equilibrium length and there is no harmonic bond force.
  On a GPU this is slower: OpenMM solves up to 1,024 constraints on a single
  workgroup of 128 threads.

In both cases the equilibrium length is :math:`r_0 = 0.381\ \mathrm{nm}` for
protein Cα–Cα bonds (0.5 nm is reserved for nucleic backbones).

.. _theory-half:

.. rubric:: Harmonic terms: always ½ k x²

Every harmonic term of TOPO, in the code, the control files and these pages, is
:math:`E = \tfrac12 k x^2`, the form of OpenMM's built-in forces. Papers and CHARMM files often
print :math:`K` for :math:`E = K x^2`, without ½; the same spring then has :math:`k = 2K`
(1 kcal/mol/Å² = 418.4 kJ/mol/nm²).

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Term
     - TOPO: k of :math:`\tfrac12 k x^2`
     - Published: K of :math:`K x^2`
   * - Protein bond, ``bond_force_constant``
     - 41840 kJ/mol/nm²
     - 50 kcal/mol/Å²
   * - RNA ``tis``, bonds P–S, S–P, S–B
     - 19246.4, 53555.2, 8368 kJ/mol/nm²
     - 23, 64, 10 kcal/mol/Å²
   * - RNA ``tis``, angles
     - 167.36, 41.84 kJ/mol/rad²
     - 20, 5 kcal/mol/rad²
   * - C-terminus restraint, ``restraint_k``
     - 167360 kJ/mol/nm²
     - 200 kcal/mol/Å²
   * - Tunnel wall, and ``tunnel_k`` of the cylinder
     - 16736 kJ/mol/nm²
     - 20 kcal/mol/Å²
   * - tRNA tether, bond
     - 167360 kJ/mol/nm²
     - 200 kcal/mol/Å²
   * - tRNA tether, angles and improper
     - 209.2 kJ/mol/rad²
     - 25 kcal/mol/rad²

``restraint_k`` and ``tunnel_k`` were the constants of :math:`k x^2` before 2026-12-30: double the
value in an older control file. The bimodal angle potential below and the stacking term of
``tis`` are not harmonic; their constants are used as published.

Angles: a bimodal Gaussian potential
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every triplet of consecutive bonded beads (i–j–k) gets a backbone-angle term.
Real protein backbones populate two Cα–Cα–Cα angle basins (a tighter one
typical of helices and a wider one typical of extended/β geometry) so a single
harmonic well is inadequate. TOPO uses a double-Gaussian (log-sum-exp) angle
potential that interpolates smoothly between the two basins:

.. math::

   U_\mathrm{angle}(\theta) =
   -\frac{1}{\gamma}\,
   \ln\!\Big[
       e^{-\gamma\,[\,k_\alpha (\theta - \theta_\alpha)^2 + \varepsilon_\alpha\,]}
     + e^{-\gamma\,k_\beta (\theta - \theta_\beta)^2}
   \Big]

(the logarithm is natural). The two wells sit at :math:`\theta_\alpha` (the
"α/helical" basin) and :math:`\theta_\beta` (the "β/extended" basin);
:math:`\varepsilon_\alpha` offsets their relative depth and :math:`\gamma`
controls how sharply the lower of the two wells dominates.

.. list-table::
   :header-rows: 1
   :widths: 22 30 30

   * - Parameter
     - Value (MD units)
     - Value (original)
   * - :math:`\theta_\alpha`
     - 1.60047 rad
     - 91.7°
   * - :math:`\theta_\beta`
     - 2.26893 rad
     - 130.0°
   * - :math:`k_\alpha`
     - 445.18 kJ mol\ :sup:`-1` rad\ :sup:`-2`
     - 106.4 kcal mol\ :sup:`-1` rad\ :sup:`-2`
   * - :math:`k_\beta`
     - 110.04 kJ mol\ :sup:`-1` rad\ :sup:`-2`
     - 26.3 kcal mol\ :sup:`-1` rad\ :sup:`-2`
   * - :math:`\varepsilon_\alpha`
     - 17.99 kJ mol\ :sup:`-1`
     - 4.3 kcal mol\ :sup:`-1`
   * - :math:`\gamma`
     - 0.023901 mol kJ\ :sup:`-1`
     - 0.1 mol kcal\ :sup:`-1`

The same parameters are used for every angle in the chain (the potential is not
residue-specific); sequence specificity enters through the torsion and contact
terms instead.

Torsions: sequence-dependent periodic dihedrals
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every quadruplet of consecutive bonded beads (i–j–k–l) gets a backbone dihedral
term. TOPO uses a standard periodic torsion with four periodicities:

.. math::

   U_\mathrm{torsion}(\varphi) =
   \sum_{n=1}^{4} k_{D,n}\,\big[\,1 + \cos(n\,\varphi - \delta_n)\,\big]

The force constants :math:`k_{D,n}` and phases :math:`\delta_n` are
sequence-dependent: they are looked up by the two central residues of the
dihedral (beads *j* and *k*) from a parameter table
(``topo/parameters/data/dihedral_params.csv``), so an Ala–Gly junction torsions
differently from a Val–Ile junction. These are Karanicolas–Brooks-style
knowledge-based dihedral parameters; TOPO applies a global 0.756 calibration
factor to every tabulated :math:`k_{D,n}` (see
:func:`topo.parameters.dihedral.load_dihedral_params`).

Non-bonded terms (long-range)
-----------------------------

Two pairwise terms act between beads that are more than two bonds apart
(see :ref:`exclusions <theory-exclusions>`): screened electrostatics, and the
structure-based contact potential (:ref:`below <theory-contacts>`).

Electrostatics: Debye–Hückel (Yukawa)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Charged residues interact through a screened Coulomb (Yukawa) potential,
which models monovalent-salt screening implicitly:

.. math::

   U^\mathrm{el}_{ij}(r) =
   f\,\frac{q_i\,q_j}{\varepsilon_r\, r}\; e^{-r/l_D}

.. list-table::
   :header-rows: 1
   :widths: 24 36 40

   * - Symbol
     - Value
     - Meaning
   * - :math:`f`
     - 138.935458 kJ nm mol\ :sup:`-1` e\ :sup:`-2`
     - Coulomb constant :math:`1/4\pi\varepsilon_0` in MD units
   * - :math:`\varepsilon_r`
     - 78.5
     - Relative dielectric of water (~25 °C)
   * - :math:`l_D`
     - 1.0 nm
     - Debye screening length (≈ 100 mM monovalent salt)
   * - cutoff
     - 2.0 nm
     - Interactions beyond this are ignored
   * - switching
     - 1.8 nm
     - Smooth switch to zero between 1.8 and 2.0 nm

Only four residue types carry charge; everything else is neutral:

* Negative (−1 e): ASP, GLU
* Positive (+1 e): ARG, LYS
* Neutral (0 e): all other residues (including HIS)

So the electrostatic term only matters between acidic/basic residues; it is
weak and short-ranged at physiological salt because of the 1 nm screening length.

.. _theory-contacts:

Structure-based contacts
~~~~~~~~~~~~~~~~~~~~~~~~

Two folded residues in contact in the input structure interact through a 12-10-6 (Gō-type)
potential:

.. math::

   U^\mathrm{nb}_{ij}(r) =
   \varepsilon_{ij}\left[\,
     13\left(\frac{R_{ij}}{r}\right)^{12}
   - 18\left(\frac{R_{ij}}{r}\right)^{10}
   +  4\left(\frac{R_{ij}}{r}\right)^{6}
   \,\right]

This well has its minimum exactly at :math:`r = R_{ij}`, where
:math:`U^\mathrm{nb}_{ij} = -\varepsilon_{ij}`, so :math:`R_{ij}` is the
preferred distance and :math:`\varepsilon_{ij}` is the well depth. The same
cutoff (2.0 nm) and switching (1.8 nm) as the electrostatics apply. Each native contact is one
bond of a ``CustomBondForce``.

Every other pair interacts through one Ashbaugh–Hatch (AH) force. With
:math:`L(r) = (R_{ij}/r)^{12} - 2(R_{ij}/r)^6`:

.. math::

   U_{ij}(r) = \begin{cases}
      \varepsilon\,[L(r) + 1 - \lambda_{ij}], & r \le R_{ij} \\
      \lambda_{ij}\,\varepsilon\, L(r), & r > R_{ij}
   \end{cases}

With :math:`\lambda_{ij} = 0` this is excluded volume only: a repulsion below :math:`R_{ij}` and
zero beyond it. See :ref:`bead-registry` for the values of each pair.

The well position :math:`R_{ij}` and the well depth :math:`\varepsilon_{ij}` are
assigned per pair class. Pairs of ordered residues split into two classes
(both built by
:func:`topo.utils.nonbonded.build_nonbonded_interaction`); a pair touching a
disordered residue forms a third and fourth class, imposed afterwards by
:func:`topo.utils.nonbonded.apply_disorder` (see :doc:`disordered_regions`).

.. note::

   The 12-10-6 applies to native contacts only. See :ref:`idr-ashbaugh-hatch` for the reasons
   to use another form for the other pairs.

.. important::

   The same symbol :math:`R_{ij}` means two physically different things:
   a real distance in one class, a collision radius in the others. For a
   native contact, :math:`R_{ij}` is the *measured* Cα–Cα distance of that
   pair in your input structure, so the attractive well sits exactly at the
   native geometry. For every other class, :math:`R_{ij}` is *not* a distance of
   the pair at all: it is a sum of two independent per-residue collision
   radii; how close beads *i* and *j* may approach before they overlap
   (excluded volume). What makes one an attractive well and another a soft
   repulsive wall is the paired well depth :math:`\varepsilon_{ij}`.

   .. list-table::
      :header-rows: 1
      :widths: 20 40 40

      * - Pair class
        - Well position :math:`R_{ij}`
        - Well depth :math:`\varepsilon_{ij}`
      * - Native (ordered–ordered, in contact)
        - measured Cα–Cα distance
        - real energy, :math:`E_\mathrm{HB}+E_\mathrm{BS}+n_\mathrm{scale}E_\mathrm{SS}`
      * - Non-native (ordered–ordered, not in contact)
        - :math:`(R_\mathrm{min}/2)_i+(R_\mathrm{min}/2)_j`, both Karanicolas–Brooks
        - 0.00387 kJ/mol (:math:`9.2\times10^{-4}` kcal/mol) with
          :math:`\lambda = 0` (excluded volume only)
      * - IDR–ordered
        - :math:`(R_\mathrm{min}/2)_\mathrm{ordered} + (R_\mathrm{min}/2)_\mathrm{IDR}`:
          the ordered bead keeps its K–B radius, the IDR bead brings the
          transferable per-AA one; both are :math:`R_\mathrm{min}/2` values, so
          this is the plain sum rule
        - :math:`\lambda_{ij}\,\varepsilon`, with :math:`\lambda_{ij}` read from the
          selected model's residue-pair table by the two residue types and
          :math:`\varepsilon = 0.8368` kJ/mol; the non-native floor is not applied
      * - IDR–IDR
        - :math:`(R_\mathrm{min}/2)_i + (R_\mathrm{min}/2)_j`, both transferable
        - :math:`\lambda_{ij}\,\varepsilon`: the same rule

   The disordered radius is the transferable per-amino-acid
   :math:`R_\mathrm{min}/2` read straight from the parameter table, because a
   Karanicolas–Brooks radius measured from coordinates is meaningless for a
   residue whose coordinates are not its native ones: see
   :ref:`theory-rmin2-transferable`. No :math:`2^{1/6}` conversion is applied to the
   radius array: the ``R`` slot of both functional forms is an
   :math:`R_\mathrm{min}`, and both expressions are written in :math:`R_{ij}`
   (:math:`\sigma_{ij} = 2^{-1/6}R_{ij}`).

   So a disordered residue always loses its native contact, and what it regains
   is the sequence-dependent :math:`\lambda_{ij}\varepsilon` term:
   with any partner, ordered or disordered alike, since the depth depends on the
   two residue *types* and not on which region each sits in. These two classes
   are evaluated as

   .. math::

      U_{ij}(r)=
      \begin{cases}
      \varepsilon\left[\left(\dfrac{R_{ij}}{r}\right)^{12}
      -2\left(\dfrac{R_{ij}}{r}\right)^{6}\right]
      +\left(1-\lambda_{ij}\right)\varepsilon, & r\le R_{ij},\\[6pt]
      \lambda_{ij}\varepsilon\left[\left(\dfrac{R_{ij}}{r}\right)^{12}
      -2\left(\dfrac{R_{ij}}{r}\right)^{6}\right], & r>R_{ij}.
      \end{cases}

   For the default ``bt`` model,
   :math:`\lambda_{ij}\varepsilon = 0.10\,\varepsilon_\mathrm{BT}(i,j)`. The
   models are described in :ref:`idr-models`.

   .. note::

      The Ashbaugh–Hatch form evaluates every class except native contacts. For folded pairs
      without a contact, :math:`\lambda = 0` and the soft :math:`\varepsilon` apply
      (:ref:`bead-registry`).

1. Native contacts: pairs that are genuinely in contact in your input
structure. A pair counts as a native contact if it has at least one of:

* a backbone hydrogen bond (from STRIDE: see below),
* a backbone–sidechain (BS) atomic contact (any backbone heavy atom of one
  residue within 4.5 Å of a sidechain heavy atom of the other), or
* a sidechain–sidechain (SS) atomic contact (sidechain heavy atoms within
  4.5 Å),

*and* the two residues are more than two apart in sequence (``LOCAL_SEPARATION =
2``; this filter is applied per chain, so contacts *between* chains are always
kept). For a native contact:

* :math:`R_{ij}` = the Cα–Cα distance in the input structure (the native
  distance), and
* :math:`\varepsilon_{ij}` = the sum of three physically distinct
  contributions:

  .. math::

     \varepsilon_{ij}
     = \underbrace{E_\mathrm{HB}}_{\text{H-bonds}}
     + \underbrace{E_\mathrm{BS}}_{\text{backbone–sidechain}}
     + \underbrace{n^{ij}_\mathrm{scale}\; E_\mathrm{SS}}_{\text{scaled sidechain–sidechain}}

  .. list-table::
     :header-rows: 1
     :widths: 20 36 44

     * - Contribution
       - Value
       - Source
     * - :math:`E_\mathrm{HB}`
       - 0.75 kcal/mol per H-bond, capped at 1.5 (i.e. 0, 0.75, or 1.5)
       - STRIDE backbone H-bond count for the pair
     * - :math:`E_\mathrm{BS}`
       - 0.37 kcal/mol × (number of directional BS contacts: 0, 1, or 2)
       - Heavy-atom distances (≤ 4.5 Å)
     * - :math:`E_\mathrm{SS}`
       - :math:`\lvert\,\mathrm{BT}(t_i,t_j) - 0.6\,\rvert` kcal/mol *(if the pair has an SS contact)*
       - Betancourt–Thirumalai residue-pair potential, by residue types :math:`t_i,t_j`
     * - :math:`n^{ij}_\mathrm{scale}`
       - 1.0 by default; set per domain/interface
       - ``domain.yaml`` (see :doc:`domain_definition`)

  .. note::

     Why :math:`E_\mathrm{BS}` is 0, 0.37, or 0.74: BS contacts are
     directional. Unlike an SS contact, which is a single symmetric fact about
     the pair (sidechain *i* touches sidechain *j*), a BS contact has a *donor*
     and an *acceptor* role: the backbone belongs to one residue and the
     sidechain to the other. A pair *(i, j)* therefore admits two independent
     contacts, and either, both, or neither may be present:

     .. list-table::
        :header-rows: 1
        :widths: 12 44 44

        * - Count
          - Geometry
          - :math:`E_\mathrm{BS}`
        * - **0**
          - Neither backbone reaches the other's sidechain: the pair has no BS
            contact at all (it may still be native via an H-bond or an SS contact).
          - 0
        * - **1**
          - Exactly one direction is satisfied: backbone of *i* is within 4.5 Å of
            a sidechain heavy atom of *j*, or backbone of *j* is within 4.5 Å
            of a sidechain heavy atom of *i*, but not both.
          - 0.37 kcal/mol
        * - **2**
          - Both directions are satisfied simultaneously: backbone of *i* touches
            sidechain of *j* and backbone of *j* touches sidechain of *i*;
            a mutually interdigitated pair.
          - 0.74 kcal/mol

     Mechanically (:func:`topo.utils.nonbonded.get_bs_contact_matrix`), the two
     directions are found separately and stored in an asymmetric matrix whose
     entry :math:`M_{ij}=1` means "backbone of *i* within 4.5 Å of sidechain of
     *j*". The value used by the energy is the symmetrized count
     :math:`M_{ij}+M_{ji} \in \{0,1,2\}`, which is exactly the number of
     directions realized. A count of 2 marks a tighter, more mutually buried
     packing than a count of 1, so it earns twice the well depth. Note that
     glycine, having no sidechain, can only ever be the backbone partner, so any
     BS contact involving it caps at 1.

     This is a genuinely different counting rule from :math:`E_\mathrm{HB}`, which
     is also capped at two units (0, 0.75, 1.5) but for an unrelated reason: there
     the 2 counts *two H-bonds* reported by STRIDE, not two directions.

  All energies are converted to kJ/mol internally (1 kcal/mol = 4.184 kJ/mol).

2. Non-native pairs: every other (non-excluded) pair. These get a soft
excluded-volume repulsion: the Ashbaugh–Hatch form with :math:`\lambda = 0` and
:math:`\varepsilon = 0.00387` kJ/mol (:math:`9.2\times10^{-4}` kcal/mol), which is
zero beyond a collision distance built from a per-residue collision radius :math:`(R_\mathrm{min}/2)_i`
combined by the sum rule

.. math::

   R_{ij} = \left(\frac{R_\mathrm{min}}{2}\right)_i
          + \left(\frac{R_\mathrm{min}}{2}\right)_j,
   \qquad
   \left(\frac{R_\mathrm{min}}{2}\right)_i
   = \frac{2^{1/6}}{2}\times(\text{nearest non-contact Cα distance}).

Each :math:`(R_\mathrm{min}/2)_i` is residue *i*'s collision radius (half the
collision diameter :math:`R_\mathrm{min}`), so the sum rule puts the well minimum
at the sum of the two radii. This is computed by
:func:`topo.utils.nonbonded.calculate_rmin_2_values`, mirroring the per-type
``Rmin_2`` entries in :mod:`topo.parameters.model_parameters`. In effect,
non-native pairs feel almost no attraction but cannot interpenetrate: they
provide chain self-avoidance without biasing toward any non-native fold.

.. admonition:: Naming: ``Rmin/2``, not σ
   :class: note

   TOPO uses the Rmin/2 (collision-radius) convention throughout (``Rmin_2``
   in the parameter tables, :func:`~topo.utils.nonbonded.calculate_rmin_2_values`
   and ``rmin_matrix`` in the builder) to match O'Brien's CHARMM ``.prm``
   NONBONDED blocks. Earlier notes (and textbook Lennard-Jones notation) wrote the
   same quantity with a per-residue σ and the arithmetic-mean combining rule
   :math:`R_{ij}=\tfrac12(\sigma_i+\sigma_j)`. The two are numerically identical
   (:math:`\sigma_i \equiv R_\mathrm{min} = 2\,(R_\mathrm{min}/2)_i`, and
   :math:`\tfrac12(\sigma_i+\sigma_j) = (R_\mathrm{min}/2)_i + (R_\mathrm{min}/2)_j`)
   only the name changed. Note too that in this 12-10-6 potential the well
   minimum sits at :math:`r = R_{ij}` (i.e. at ``Rmin``), *not* at the potential's
   zero-crossing, so any "σ" here denotes the collision *diameter at the minimum*,
   not the 12-6 σ where :math:`U = 0`.

.. admonition:: Why this design matters
   :class: tip

   Splitting the well depth into H-bond + backbone–sidechain + sidechain–sidechain
   parts is what makes the per-domain scaling (:doc:`domain_definition`) and
   the nscale optimizer (:doc:`../tutorials/A5_opt_nscal`) possible: the
   scale factor :math:`n_\mathrm{scale}` multiplies only the sidechain–sidechain
   part, leaving the backbone hydrogen-bond and backbone–sidechain energies
   untouched. You can therefore tune the stability of one domain or one interface
   without distorting backbone-driven structure.

The role of STRIDE
~~~~~~~~~~~~~~~~~~~

The hydrogen-bond contribution :math:`E_\mathrm{HB}` requires knowing which
backbone H-bonds exist in the native structure. TOPO obtains these from
`STRIDE <http://webclu.bio.wzw.tum.de/stride/>`_, a standard secondary-structure
and H-bond assignment program:

* If you do not set ``stride_output_file``, TOPO runs ``stride -h`` on your
  PDB automatically (STRIDE must be on your ``PATH``) and caches the result
  to ``<pdb_prefix>_stride.dat`` next to the structure. Subsequent runs reuse the
  cache; delete it to force regeneration.
* If STRIDE is not installed, precompute the file once
  (``stride -h protein.pdb > stride.dat``) and point ``stride_output_file`` at it.

STRIDE output is parsed for donor/acceptor residue pairs; each physical H-bond
is counted once, and pairs with two or more H-bonds are capped so
:math:`E_\mathrm{HB} \le 1.5` kcal/mol.

.. _theory-exclusions:

Exclusion rule
~~~~~~~~~~~~~~~

Both non-bonded forces (electrostatics and Ashbaugh–Hatch) skip native contacts, which have
their own terms, and pairs that are two
or fewer bonds apart, i.e. 1–2 (bonded) and 1–3 (angle) neighbours are
excluded, because their geometry is already governed by the bond and angle
terms. This is the ``bonded_exclusions_index = 2`` rule applied via OpenMM's
``createExclusionsFromBonds``. Pairs 1–4 and beyond *do* feel the non-bonded
terms (subject to the sequence-local contact filter described above).


Per-residue parameters
----------------------

Each Cα bead inherits three properties from its amino-acid type (defined in
:mod:`topo.parameters.model_parameters`): a mass, a charge (e), and a
``Rmin_2`` collision radius (nm).

The mass is the *residue* molar mass in amu: the free amino acid minus one
water (18.02), because each residue in a chain has lost a water to the peptide
bond. It is a per-type constant and is the only one of the three properties that
every bead uses unconditionally: it sets the particle dynamics.

The ``Rmin_2`` column is a transferable, per-type parameter (O'Brien's
per-amino-acid sidechain Rmin/2 values, plus his per-type RNA values below).
Unlike everything else in a structure-based
model, these numbers depend only on the residue *type*, never on your input
structure, and consequently they are not what a folded protein or a nascent
chain uses. See :ref:`theory-rmin2-transferable` immediately after the table.

.. list-table::
   :header-rows: 1
   :widths: 14 14 16 12 14 14 16 12

   * - Residue
     - Mass
     - Rmin_2 (nm)
     - Charge
     - Residue
     - Mass
     - Rmin_2 (nm)
     - Charge
   * - ALA
     - 71.08
     - 0.2862
     - 0
     - MET
     - 131.19
     - 0.3424
     - 0
   * - ARG
     - 156.19
     - 0.3704
     - +1
     - PHE
     - 147.18
     - 0.3536
     - 0
   * - ASN
     - 114.10
     - 0.3199
     - 0
     - PRO
     - 97.12
     - 0.3087
     - 0
   * - ASP
     - 115.09
     - 0.3143
     - −1
     - SER
     - 87.08
     - 0.2918
     - 0
   * - CYS
     - 103.14
     - 0.3031
     - 0
     - THR
     - 101.10
     - 0.3143
     - 0
   * - GLU
     - 129.12
     - 0.3367
     - −1
     - TRP
     - 186.21
     - 0.3816
     - 0
   * - GLN
     - 128.13
     - 0.3424
     - 0
     - TYR
     - 163.18
     - 0.3592
     - 0
   * - GLY
     - 57.05
     - 0.2526
     - 0
     - VAL
     - 99.13
     - 0.3311
     - 0
   * - HIS
     - 137.14
     - 0.3424
     - 0
     - ILE
     - 113.16
     - 0.3424
     - 0
   * - LEU
     - 113.16
     - 0.3424
     - 0
     - LYS
     - 128.17
     - 0.3536
     - +1

Only the 20 standard amino acids are parameterized; structures containing
non-standard or modified residues (e.g. phosphorylated residues) are not
supported and raise an error at build time. The RNA sites P, R and BR are the
beads of the coarse-grained ribosome. The mobile RNA chain has its own bead types and
parameters: see :ref:`rna-model`. In :mod:`topo.parameters.model_parameters` the ribosome beads
are called ``RIBO_P``, ``RIBO_R`` and ``RIBO_BR``.

.. _theory-rmin2-transferable:

``Rmin_2`` is transferable, and folded structure overrides it
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Of the three properties, the charge enters the Yukawa electrostatics and the
mass sets the particle dynamics; both apply to every bead. ``Rmin_2`` is
different, and the distinction is the single most common source of confusion:

* ``Rmin_2`` is a transferable parameter: one fixed number per residue
  *type*, taken from O'Brien's CHARMM ``.prm`` NONBONDED blocks and independent of
  any structure. It is used where a bead has no native structure to measure:

  - rigid scenery beads: the ribosome's RNA (P/R/BR) and ribosomal-protein
    beads in continuous synthesis (:func:`topo.csp.ribosome.load_ribosome`);
  - disordered (IDR) beads: a residue in a ``disordered:`` region gets its
    ``Rmin_2`` table entry directly as its :math:`R_\mathrm{min}/2`, instead of
    a structure-derived one, so both bead classes carry the same quantity (see
    :doc:`disordered_regions`).

* For a folded domain or folded protein: the table values are not used.
  Every radius and every contact distance :math:`R_{ij}` is derived from your
  input structure: native wells sit at the measured Cα–Cα distances, and each
  folded residue's collision radius is the per-residue Karanicolas–Brooks value
  :math:`\tfrac12 2^{1/6}\times(\text{nearest non-contact Cα distance})` computed
  by :func:`topo.utils.nonbonded.calculate_rmin_2_values` (see
  :ref:`theory-contacts`). The same residue type therefore carries different
  radii in different structures: that is what makes the model
  structure-based rather than transferable.

  A consequence worth stating: in a multi-domain protein with IDRs, the two
  *sources* coexist inside one chain, but not two conventions. Folded beads keep
  their structure-derived K-B :math:`R_\mathrm{min}/2`; IDR beads take the
  transferable per-AA :math:`R_\mathrm{min}/2`. Both are the same quantity, so every
  pair, cross pairs included, combines by the plain sum rule
  :math:`R_{ij} = (R_\mathrm{min}/2)_i + (R_\mathrm{min}/2)_j`.

  The folded K-B radii are computed from the folded residues alone: disordered
  residues are not candidates for the nearest non-contact partner. Their input
  coordinates (often low-confidence AlphaFold placements) therefore cannot set a
  folded residue's radius. A folded residue that the input structure packs against
  an IDR gets a slightly larger radius than it would in a folded-only build of the
  same chain.

The ribosome beads use the transferable values in protein synthesis
(:mod:`topo.csp.ribosome`). Their pairs with the nascent chain have excluded volume and charge
only, see the next section.


.. _bead-registry:

Bead types and pair parameters
------------------------------

Every bead has a name and a kind.

* The **name** gives mass, charge and :math:`R_\mathrm{min}/2`. An amino acid has one name in
  every role. The ribosome's RNA beads are ``RIBO_P``, ``RIBO_R`` and ``RIBO_BR``. The beads of
  the one RNA model in the system keep the short names of that model.
* The **kind** is the role: ``folded``, ``idr``, ``rna``, ``ribosome`` or ``other``.

The kinds of two beads give :math:`\varepsilon` and :math:`\lambda` of the Ashbaugh–Hatch force:

.. list-table::
   :header-rows: 1

   * - Pair
     - :math:`\varepsilon` (kJ/mol)
     - :math:`\lambda`
   * - ``idr``–``idr``, ``idr``–``folded``
     - 0.8368
     - table of the IDR model
   * - ``rna``–``rna``, ``rna``–``idr``, ``rna``–``folded``
     - 0.8368
     - table of the RNA model
   * - ``folded``–``folded``, no native contact
     - 0.00387
     - 0
   * - ``ribosome``–any mobile bead
     - 0.00387
     - 0
   * - every other pair (default)
     - 0.8368
     - 0

:math:`R_{ij}` is the sum of the two :math:`R_\mathrm{min}/2`; bases of the ``tis`` RNA are the
exception (0.32 nm).

.. note::

   Why two values of ε. The radii of folded residues (Karanicolas–Brooks) and of the ribosome
   (O'Brien) were made for a soft excluded volume, the 12-10-6 with
   :math:`\varepsilon = 1.32\times10^{-4}` kcal/mol, which TOPO used for these pairs before.
   0.00387 kJ/mol (:math:`9.2\times10^{-4}` kcal/mol) gives the Ashbaugh–Hatch form the same second
   virial coefficient at the same :math:`R_{ij}`. The distances at 0.1, 1 and 10 kT agree within
   about 2%. With 0.8368 kJ/mol the same radii would give 2.8 times the excluded volume.

.. _adding-a-bead:

Adding a bead
~~~~~~~~~~~~~

A new bead needs a YAML file and no code:

.. code-block:: yaml

   beads:
     X: {mass: 95.0, charge: -1.0, Rmin_2: 0.35, kind: other}   # Da, e, nm
   pairs:                                                       # optional
     X-LYS: {lambda: 0.30}
     X-ASP: {Rmin: 0.75, epsilon_kj: 0.8368}                    # nm, kJ/mol

Name the file with ``bead_files`` in ``md.ini``, ``csp.ini`` or ``cylinder.ini``; several files are
separated by spaces.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Value
     - Meaning
   * - ``mass``, ``charge``, ``Rmin_2``
     - Required. ``Rmin_2`` is half of the distance of the energy minimum, not σ:
       :math:`R_\mathrm{min}/2 = 2^{1/6}\sigma/2`.
   * - ``kind``
     - Optional, ``other`` by default. Together with the kind of the partner it sets ε, by the
       table above. ε is therefore not a property of one bead.
   * - ``pairs``
     - Optional. λ, :math:`R_{ij}` (``Rmin``) or ε (``epsilon_kj``) for two bead names.

* **λ is looked up by the names of the two beads.** The kind only selects the table. The tables of
  the IDR and RNA models do not contain a new bead, so its λ is 0 with every partner, also with
  ``kind: idr``. Give the pairs that attract each other in ``pairs``.
* Without a pair entry, X meets every other bead with excluded volume and its charge.
* A pair entry replaces only the values it gives. It applies to the two names in every kind, for
  example to folded, disordered and ribosomal lysines.
* A file may hold only ``pairs``, to change the interaction of beads that exist already.
* **A pair entry does not change native contacts.** Two residues in native contact keep the
  12-10-6 with the distance and energy from the structure, whatever the file says about their
  names. ``<outname>_pairs.csv`` lists the Ashbaugh–Hatch parameters only.
* **λ alone has almost no effect on folded–folded and ribosome pairs**, because their ε is only
  0.00387 kJ/mol. Give ``epsilon_kj`` as well to make such a pair attractive.
* The build stops if a name exists already, a key is given twice, a value is missing or not a
  number, a pair entry is empty, or :math:`R_{ij}` exceeds the 2 nm cutoff. It warns if λ is above
  2 or below −2.
* A bead name that YAML reads as something else (``Y``, ``N``, ``ON``) needs quotes.

A bead file defines X but does not place it. Free single beads, such as ions, are placed from
Python. This example adds two of them to the protein of tutorial A.1 and prints the parameters that
TOPO uses for X:

.. code-block:: python

   import topo

   cg = topo.models.buildCoarseGrainModel(
       "P0CX28_clean.pdb", bead_files="beads.yaml",
       extra_beads=(["X", "X"], [[6.0, 6.0, 6.0], [7.0, 6.0, 6.0]]))     # names, positions in nm
   for row in cg.pairTableRows():
       if "X" in (row["bead_1"], row["bead_2"]):
           print(row["bead_1"], row["bead_2"], round(row["R_min_nm"], 3), row["epsilon_kj"],
                 row["lambda"], row["lambda_source"])

``topo-mdrun`` writes the same table to ``<outname>_pairs.csv``. Check it: a value that comes from
no table and no file is marked ``default``.

.. admonition:: Not supported
   :class: note

   * A new bead as a residue of a protein chain, for example a phosphorylated serine. The chain also
     needs angle and torsion parameters for it.
   * A new molecule with bonds, other than through a Python class
     (:class:`topo.core.rna.rna_system` is the example).
   * Placing free beads from a control file.

A λ from one model is not meant to be mixed with those of another. TOPO does not check the
physics of a new pair; that validation is up to you.


.. _rna-model:

Unstructured RNA
-----------------

TOPO can simulate an unstructured RNA chain, alone or with a protein. ``rna_model`` in
``md.ini`` selects one of three models:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20

   * - ``rna_model``
     - Beads per nucleotide
     - Bonded terms
     - Bases
     - Source
   * - ``tis`` (default)
     - 3 (phosphate, sugar, base)
     - bonds, angles, stacking
     - stacking and base size differ
     - Zhang, Maity and Nguyen 2026
   * - ``calvados2``
     - 2 (backbone, base)
     - bonds, one angle, stacking
     - all alike
     - Yasuda et al. 2025
   * - ``hps_urry``
     - 1
     - bonds
     - size, mass and λ differ
     - Regy et al. 2020 (HPS-KR)

No model has base pairing or explicit Mg\ :sup:`2+`. A system can contain one RNA chain;
several interacting RNA chains are not supported (``n_copies`` makes independent copies that
do not interact). RNA bonds are always harmonic; ``constraints`` has no effect on them.

All three models use TOPO's electrostatics: Debye length 1 nm (about 100 mM monovalent salt),
dielectric constant 78.5 and a cutoff of 2 nm. The published models use longer cutoffs, which
changes the size of the chain; see :ref:`rna-size`.

.. _rna-pairing:

.. rubric:: Which RNA model goes with which protein

The RNA model must match the IDR model in ``domain.yaml``. Any other pair stops with an error.

.. list-table::
   :header-rows: 1

   * - ``disordered: model:``
     - ``rna_model``
     - Protein–RNA λ
   * - ``bt``
     - ``tis``
     - 0
   * - ``calvados2``
     - ``calvados2``
     - (CALVADOS 2 residue + RNA bead) / 2
   * - ``hps_urry``
     - ``hps_urry``
     - (HPS-Urry residue + HPS-KR nucleotide) / 2
   * - no disordered residues
     - any
     - as in the row of the chosen ``rna_model``

λ is the same for folded and disordered residues. It is 0 or a mean of two published values,
stored in ``topo/parameters/data/rna/<rna_model>.yaml``. No value was fitted to protein–RNA
binding in TOPO.

.. warning::

   With ``calvados2`` and ``hps_urry``, RNA is also attracted to the surface of **folded**
   domains. In test runs of the folded protein P0CX28 (charge +27) with rU30, a negatively
   charged residue touched the RNA in 6% of the frames on average with ``tis``, 18% with
   ``hps_urry`` and 41% with ``calvados2``. Before you interpret binding, check that the RNA does not stick
   to a folded domain that should not bind it.

.. warning::

   ``hps_urry`` combines HPS-Urry residues with HPS-KR nucleotides, which were scaled to an
   older protein set. We found no publication that tests this pair.

.. _rna-choice:

.. rubric:: Which RNA model should I use?

* **With disordered residues, the protein decides.** ``bt`` goes with ``tis``, and so on, as in the
  table above. ``bt`` with ``tis`` is the default pair.
* ``tis`` if the RNA sequence matters. It is the only model in which stacking depends on the
  sequence. Charge is its only attraction to protein, so it cannot show binding that depends on
  aromatic or other uncharged residues.
* ``calvados2`` if the protein uses ``calvados2``. All bases are alike, so do not use it to compare
  sequences. It binds most strongly to the surface of folded domains.
* ``hps_urry`` if the protein uses ``hps_urry``, or for the smallest number of beads. The pair has no
  published validation.
* **To test a conclusion about binding, repeat it with a second pair** of protein and RNA model. The
  chain sizes below check the isolated RNA. They do not validate the protein–RNA affinity of any
  model.

.. _rna-tis:

.. rubric:: ``tis``: three beads per nucleotide

The beads are phosphate (P), sugar (S) and base (B). One more phosphate follows the last nucleotide,
because the last stacking term needs it, so N nucleotides give 3N + 1 beads. The
parameters are those of Zhang, Maity and Nguyen, *Biophys. J.* 125, 3456 (2026), SI
Tables S1–S4 (:class:`topo.parameters.rna.tis`).

.. math::

   U = \sum_\text{bonds} \tfrac12 k_b (r - r_0)^2
     + \sum_\text{angles} \tfrac12 k_\theta (\theta - \theta_0)^2
     + \sum_{i} U^\mathrm{stack}_{i,i+1} + U^\mathrm{AH}_{\lambda = 0} + U^\mathrm{el}

The paper writes the bonds and angles without ½, so TOPO stores twice the printed constants:
bonds 23, 64 and 10 kcal/mol/Å² become 19246.4 (P–S), 53555.2 (S–P) and 8368 (S–B)
kJ/mol/nm²; angles 20 and 5 kcal/mol/rad² become 167.36 and 41.84 kJ/mol/rad².

Bases i and i+1 stack with

.. math::

   U^\mathrm{stack}_{i,i+1} = \frac{-h + k_B (T - T_m)\, s}
        {1 + k_r (r - r_0)^2 + k_\phi \Delta\phi_1^2 + k_\phi \Delta\phi_2^2}

where r is the base–base distance and the two dihedrals run along the backbone. The 16
steps have their own h, s, T\ :sub:`m` and r\ :sub:`0`, which gives the chain its
sequence dependence. The depth depends on the temperature, so a run with ``tis`` must keep
one temperature: ``anneal = yes`` is refused.

The excluded volume is the Ashbaugh–Hatch force of disordered residues with λ = 0 and
ε = 0.8368 kJ/mol. Phosphates carry charge −1 in the Yukawa force; the terminal
phosphate is neutral by default. Only directly bonded beads are excluded, so
neighbouring phosphates repel each other.

Each bead has one :math:`R_\mathrm{min}/2`, used with RNA and protein alike: P 1.89,
S 2.61, A 2.52, G 2.70, C and U 2.43 Å (SI Table S3). The contact distance of a pair is the
sum of the two values, except between two bases, where it is 3.2 Å.

Three points differ from the publication: ε (0.2 in place of 1 kcal/mol), the phosphate
charge (−1 in place of a reduced charge that depends on temperature and ions), and the
P(i)–S(i) and S(i)–P(i+1) bond lengths, which are swapped in SI Table S1 and corrected
here.

.. _rna-calvados2:

.. rubric:: ``calvados2``: two beads per nucleotide

A backbone bead (P) carries the charge −1, and a base bead (B) is neutral and sticky. N
nucleotides give 2N beads. All four bases have the same parameters, so the sequence has no
effect. The values come from the authors' code (:class:`topo.parameters.rna.calvados2`).

.. list-table::
   :header-rows: 1

   * - Bead
     - Mass (Da)
     - Charge
     - σ (nm)
     - λ
   * - P
     - 194.1
     - −1
     - 0.6954
     - 0
   * - B
     - 126.3
     - 0
     - 0.6238
     - 1.18

.. math::

   U = \sum_\text{bonds} \tfrac12 k_b (r - r_0)^2
     + \sum_{i} \tfrac12 k_\theta (\theta_{\mathrm{P}_i \mathrm{P}_{i+1} \mathrm{P}_{i+2}} - \pi)^2
     + \sum_{i} 15\, U^\mathrm{AH}_{\sigma = 0.4\,\mathrm{nm},\ \lambda = 1.18}(r_{\mathrm{B}_i \mathrm{B}_{i+1}})
     + U^\mathrm{AH} + U^\mathrm{el}

- Bonds: P–P 0.59 nm with k = 1400, P–B 0.54 nm with k = 2200 kJ/mol/nm\ :sup:`2`.
- Angle: k = 4.2 kJ/mol/rad\ :sup:`2`.
- Stacking: 14.8 kJ/mol deep at 0.45 nm. It does not depend on the temperature.
- Excluded pairs: bonded beads, P(i)–P(i+2) and B(i)–B(i+1).

.. _rna-hps-urry:

.. rubric:: ``hps_urry``: one bead per nucleotide

Each nucleotide is one bead of charge −1, joined to the next by a harmonic bond of 0.50 nm,
:math:`\tfrac12 k (r - r_0)^2` with k = 8368 kJ/mol/nm\ :sup:`2`. There is no angle and no stacking term. Only bonded beads are
excluded. The values are those of HPS-KR (:class:`topo.parameters.rna.hps_urry`); the option has
the name of the protein model it is used with.

.. list-table::
   :header-rows: 1

   * - Nucleotide
     - Mass (Da)
     - σ (nm)
     - λ
   * - A
     - 329.2
     - 0.844
     - −0.054
   * - C
     - 305.2
     - 0.822
     - −0.027
   * - G
     - 345.2
     - 0.851
     - −0.189
   * - U
     - 306.2
     - 0.817
     - −0.027

A negative λ makes the Ashbaugh–Hatch pair repulsive at every distance, so RNA–RNA pairs never
attract.

.. _rna-size:

.. rubric:: Size of the isolated chain

Rg in Å of 30-nucleotide chains at 20 °C and about 100 mM salt, without Mg\ :sup:`2+`. The
statistical error of the TOPO values is 0.01 to 0.03 Å.

.. list-table::
   :header-rows: 1

   * -
     - rU30
     - rA30
   * - Experiment (Plumridge et al. 2019)
     - 26.8 ± 0.6
     - 24.5 ± 0.3
   * - ``tis``, published
     - 26.3
     - 25.4
   * - ``tis``, TOPO
     - 26.9
     - 25.5
   * - ``calvados2``, published
     - 28.8
     - 28.8
   * - ``calvados2``, TOPO
     - 26.9
     - 26.9
   * - ``hps_urry``, published
     - 27.0
     - 27.5
   * - ``hps_urry``, TOPO
     - 26.0
     - 26.5

With the electrostatics of the source of each model, TOPO reproduces the published sizes: 28.8
Å for ``calvados2``, and 27.0 and 27.5 Å for ``hps_urry``; ``tis`` with its published ε, charge
and electrostatics gives 26.2 and 25.1 Å. In TOPO's own settings the shorter electrostatic
cutoff makes the ``calvados2`` chain 1.9 Å and the ``hps_urry`` chains 1.0 Å smaller. The
agreement of ``calvados2`` with the rU30 experiment therefore comes from the cutoff and is not
evidence for the model.

.. rubric:: RNA with a protein

Every pair is evaluated by one short-range force:

.. list-table::
   :header-rows: 1

   * - Pair
     - Short-range force
   * - folded–folded, native contact
     - 12-10-6
   * - folded–folded, no contact
     - Ashbaugh–Hatch, λ = 0, soft core
   * - IDR–IDR, IDR–folded
     - Ashbaugh–Hatch, λ from the IDR model
   * - RNA–RNA, RNA–IDR, RNA–folded
     - Ashbaugh–Hatch, λ from the RNA model (0 for ``tis``)

The contact distance of a protein–RNA pair is the sum of the two :math:`R_\mathrm{min}/2`.
Charged residues also interact with the charged RNA beads through the Yukawa force. With
``tis`` this is the only attraction between protein and RNA. The protein keeps its own exclusion
rule (1-2 and 1-3 pairs). Without periodic boundaries nothing keeps the two molecules
together, so set ``pbc`` and ``box_dimension``.

A generated RNA starts ``rna_distance`` away from the protein, counted to the closest periodic
image. ``<outname>_rna.json`` records the requested distance, the generated one and the one after
energy minimization. Minimization can already bring the RNA into contact when it starts within the
2 nm cutoff, so check the last value before you call a start separated or bound.

.. _rna-from-structure:

.. rubric:: Starting from a protein–RNA complex

When ``pdb_file`` contains an RNA chain, TOPO reads the sequence and the starting position
of the RNA from it, and ``rna_sequence`` must not be set:

.. code-block:: ini

   pdb_file = complex.pdb     ; all-atom protein and RNA
   minimize = yes

The beads are placed as follows:

* ``tis``: the phosphate bead at the center of mass of P, OP1, OP2 and O5′, the sugar bead at
  that of the other sugar atoms with O3′, and the base bead at that of the base. The terminal
  phosphate is placed with ideal bonds and angles.
* ``calvados2``: the backbone bead at P, the base bead at N9 (A, G) or N1 (C, U).
* ``hps_urry``: the bead at P.

The phosphate of the first nucleotide may be absent. ``tis`` then places it with ideal bonds and
angles; the other two models use the position of O5′.

The file sets the starting coordinates of the RNA only. The RNA has no native structure,
and protein–RNA contacts of the complex do not become native contacts, so the RNA can
leave its binding site. Prepare the file with one RNA chain without breaks, all heavy
atoms present, and only A, C, G and U; anything else stops the run with a message that
names the residue. Use ``minimize = yes``, because beads of a tight complex can start
closer than their contact distance.

.. _rna-limits:

.. rubric:: Limitations and planned extensions

Limitations of all three RNA models:

* One RNA chain per system. Several interacting RNA chains, such as a duplex or many RNAs
  in a condensate, are not supported.
* No base pairing, tertiary stacking or explicit Mg\ :sup:`2+`.
* The protein–RNA attraction is not calibrated: ``tis`` has charge only, and the λ values of
  the other two models were not fitted to binding data in TOPO.
* The size of the chain is tested at about 100 mM salt only.
* ``tis`` needs one temperature per run. A restart at another ``ref_t`` stops with an error.

Extensions to consider:

* **Several RNA chains in one system.** The code numbers the beads as a single chain, so
  bonds, angles, stacking and exclusions would have to be built chain by chain. The input
  (``rna_sequence`` and ``pdb_file``) and the starting placement would have to accept more
  than one chain. The energy function itself would not change.
* **λ above 0 for the** ``tis`` **chain**, for attraction beyond charge. The λ file of the model
  already has an entry for every residue and bead.


Temperature, dynamics, and ensembles
------------------------------------

TOPO integrates Langevin dynamics (``LangevinIntegrator``): the friction
coefficient ``tau_t`` and reference temperature ``ref_t`` set the thermostat, and
the implicit solvent's viscous drag and random kicks are what make the dynamics
diffusive (as for a protein in water) rather than ballistic.

* Constant-temperature equilibrium (default) holds ``ref_t`` for the whole
  run: the standard production protocol.
* Annealing/quenching (``anneal = yes``) adds a hot *quench* phase before
  production, to unfold the protein and watch it refold; see
  :doc:`../tutorials/A6_anneal`.
* Pressure coupling (a Monte-Carlo barostat) and periodic boundary
  conditions are available (``pcoupl``/``pbc``) but are rarely needed for a
  single implicit-solvent chain.

Because the native structure is the energy minimum, raising ``ref_t`` toward the
protein's melting temperature breaks native contacts (rising
``Native Contact Energy``, falling fraction of native contacts *Q*; see
:doc:`native_contacts`), which is the basis for studying thermal stability.


Calibrating contact nscale
----------------------------

The single most important *adjustable* quantity in the model is
:math:`n_\mathrm{scale}` (the ``nscale`` field in ``domain.yaml``), which
multiplies the sidechain–sidechain well depths. The raw, unscaled model
(:math:`n_\mathrm{scale} = 1`) is usually under-stabilized: proteins sit
only marginally folded. Three pages cover why and how to set it:

* :doc:`stability_optimization`: why calibration is needed and why it is done
  per domain and per interface (start here).
* :doc:`domain_definition`: the file format, per-domain and per-interface
  scaling, discontiguous domains, and decoupling.
* :doc:`../tutorials/A5_opt_nscal`: the automatic optimizer that searches a
  discrete nscale ladder for the smallest :math:`n_\mathrm{scale}` that keeps
  each domain and interface folded across many trajectories.


Where to go next
----------------

* :doc:`simulation_control`: every ``md.ini`` option that turns these terms on
  and off and sets the run.
* :doc:`synthesis_overview`: how this base force field is extended for
  protein synthesis (a growing nascent chain in a rigid ribosome:
  ribosome↔chain excluded volume + electrostatics, the tRNA tether, codon kinetics).
* :doc:`domain_definition`: scaling the contact energies per domain.
* :doc:`native_contacts`: measuring how folded the protein is (the *Q* score).
* :doc:`outputs`: the files and the energy/temperature log a run writes.
* :doc:`python_api`: building a model and inspecting its forces in Python.
* :doc:`../tutorials/index`: hands-on, ready-to-run examples.
