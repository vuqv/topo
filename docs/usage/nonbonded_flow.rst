.. _nonbonded-flow:

.. role:: flow-key-go
.. role:: flow-key-ah
.. role:: flow-key-mc
.. role:: flow-key-rb
.. role:: flow-key-q

How residue pairs are assigned to forces
========================================

This page follows the code, in the order it runs, from the input structure to
the OpenMM forces. For each residue pair it answers three questions: which force
evaluates the pair, where the well position :math:`R_{ij}` comes from, and where
the well depth :math:`\varepsilon_{ij}` comes from. It covers a single chain, a
multi-copy run and synthesis on the ribosome.

The functional forms and their constants are given in :doc:`model_theory` and
:doc:`disordered_regions`. This page describes only the assignment.

Each step names the function that carries it out. The name links to the API
entry, and the ``[source]`` link there opens the code of the documentation
version you are reading. The line ranges in the flowchart and the code excerpts
in the sections are read from the source files when the documentation is built,
so the line numbers are those of that version.


Flowchart
---------

The first chart is the build of one chain and its optional replication. The
second chart is the build that is repeated for each nascent length during
synthesis. Each box names the function that carries out the step, followed by
the file and the line range of that function in the documentation version you
are reading. The sections after the charts show the statements.

Colours: :flow-key-go:`Gō 12-10-6` :flow-key-ah:`Ashbaugh–Hatch 12-6`
:flow-key-mc:`multi-copy replication` :flow-key-rb:`ribosome`
:flow-key-q:`decision`

.. rubric:: Single chain and multi-copy run (``topo-mdrun``)

.. container:: flowchart

   .. container:: flow-node

      Build one chain

      Cα beads, bonded terms, and Debye–Hückel on all pairs.

      :meth:`~topo.core.models.models.buildCoarseGrainModel` :srcline:`topo.core.models.models.buildCoarseGrainModel`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-go

      Contact matrices from the full input structure

      Native contact: :math:`R_{ij}` is the native Cα–Cα distance. Other pairs: :math:`R_{ij}` is the sum of two radii.

      :func:`~topo.utils.nonbonded.build_nonbonded_interaction` :srcline:`topo.utils.nonbonded.build_nonbonded_interaction`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-go

      Radius of each residue from the structure

      With a ``disordered:`` section, disordered residues are left out of the search.

      :func:`~topo.utils.nonbonded.calculate_rmin_2_values` :srcline:`topo.utils.nonbonded.calculate_rmin_2_values`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-q

      Does the domain file have a ``disordered:`` section?

   .. container:: flow-split

      .. container:: flow-branch

         .. container:: flow-label

            no

         .. container:: flow-skip

            The matrices are not changed.

      .. container:: flow-branch

         .. container:: flow-label

            yes

         .. container:: flow-node flow-ah

            Overwrite the entries of disordered residues

            Radius from the residue-type table. :math:`R_{ij}` becomes the sum of the two radii. :math:`\varepsilon_{ij}` becomes :math:`\lambda_{ij}\,\varepsilon` of the IDR model.

            :func:`~topo.utils.nonbonded.apply_disorder` :srcline:`topo.utils.nonbonded.apply_disorder` · :func:`~topo.utils.nonbonded.load_idr_model` :srcline:`topo.utils.nonbonded.load_idr_model`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-q

      Are there disordered residues?

   .. container:: flow-split flow-even

      .. container:: flow-branch

         .. container:: flow-label

            no

         .. container:: flow-node flow-go

            One contact force

            Gō 12-10-6 on all pairs.

            :meth:`~topo.core.system.addCustomNonBondedForce` :srcline:`topo.core.system.system.addCustomNonBondedForce`

      .. container:: flow-branch

         .. container:: flow-label

            yes

         .. container:: flow-node flow-ah

            Two contact forces

            Gō 12-10-6 on folded × folded. Ashbaugh–Hatch on disordered × disordered and disordered × folded.

            :meth:`~topo.core.system.addCustomNonBondedForce` :srcline:`topo.core.system.system.addCustomNonBondedForce` · :meth:`~topo.core.system.addIDRNonBondedForce` :srcline:`topo.core.system.system.addIDRNonBondedForce`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node

      OpenMM ``System`` of one chain

      :meth:`~topo.core.system.createSystemObject` :srcline:`topo.core.system.system.createSystemObject`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-q flow-mc

      Is ``n_copies`` larger than 1?

      :func:`~topo.engine.build_system` :srcline:`topo.engine.build_system`

   .. container:: flow-split

      .. container:: flow-branch

         .. container:: flow-label

            no

         .. container:: flow-skip

            The ``System`` is used as built.

      .. container:: flow-branch

         .. container:: flow-label

            yes

         .. container:: flow-node flow-mc

            Replicate the ``System``

            Every force is rebuilt for each copy. Interaction groups are repeated inside each copy, so no pair spans two copies.

            :func:`~topo.utils.multichain.make_noninteracting_copies` :srcline:`topo.utils.multichain.make_noninteracting_copies` · :func:`~topo.utils.multichain.replicate_system_intra_only` :srcline:`topo.utils.multichain.replicate_system_intra_only`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node

      Run Langevin dynamics

      One integrator advances all copies. Each energy column of the log is the sum over the copies.

      :func:`~topo.engine.setup_simulation` :srcline:`topo.engine.setup_simulation`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-mc

      After a multi-copy run: one trajectory per copy

      :func:`~topo.utils.multichain.split_chains` :srcline:`topo.utils.multichain.split_chains`


.. rubric:: Synthesis on the ribosome (``topo-csp``)

.. container:: flowchart

   .. container:: flow-node flow-rb

      Ribosome radii and charges from the bead-type table

      :func:`~topo.csp.ribosome.load_ribosome` :srcline:`topo.csp.ribosome.load_ribosome`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-go

      Contact matrices, once, from the full-length native structure

      The same builder as in the first chart, with the disordered-residue step.

      :func:`~topo.csp.core.precompute_contacts` :srcline:`topo.csp.core.precompute_contacts`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node

      For each nascent length *L*

      Take the first *L* rows and columns of the matrices, the first *L* radii and the disordered indices below *L*.

      :func:`~topo.csp.core.run_length` :srcline:`topo.csp.core.run_length`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-ah

      Forces of the nascent chain

      As in the first chart, on the *L* × *L* block.

      :func:`~topo.csp.core.build_length_model` :srcline:`topo.csp.core.build_length_model`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node flow-rb

      Append the ribosome

      Ribosome beads have mass 0. The Gō and Ashbaugh–Hatch forces stay inside the nascent chain. Debye–Hückel covers nascent–nascent and nascent–ribosome pairs. A separate 12-10-6 force covers nascent × ribosome pairs.

      :func:`~topo.csp.ribosome.append_ribosome` :srcline:`topo.csp.ribosome.append_ribosome`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node

      Optional terms

      Flexible ribosomal-protein loop, tRNA tether, tunnel wall.

      :func:`~topo.csp.ribosome.append_flexible_l24_loop` :srcline:`topo.csp.ribosome.append_flexible_l24_loop` · :func:`~topo.csp.ribosome.add_trna_tether` :srcline:`topo.csp.ribosome.add_trna_tether` · :func:`~topo.csp.ribosome.add_tunnel_wall` :srcline:`topo.csp.ribosome.add_tunnel_wall`

   .. container:: flow-arrow

      ↓

   .. container:: flow-node

      Minimise and run, then continue with length *L* + 1

      :func:`~topo.engine.setup_simulation` :srcline:`topo.engine.setup_simulation`


Which force evaluates which pair
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 17 33 28

   * - Pair
     - Force
     - Well position :math:`R_{ij}`
     - Well depth :math:`\varepsilon_{ij}`
   * - Folded and folded, native contact
     - Gō 12-10-6
     - Cα–Cα distance in the input structure
     - Hydrogen-bond, backbone–sidechain and ``nscale`` × sidechain–sidechain
       energies
   * - Folded and folded, no native contact
     - Gō 12-10-6
     - :math:`R_{\mathrm{min}/2,i} + R_{\mathrm{min}/2,j}`, both radii from the
       input structure
     - ``NON_NATIVE_KJ`` (0.000132 kcal/mol)
   * - Disordered and disordered
     - Ashbaugh–Hatch 12-6
     - :math:`R_{\mathrm{min}/2,i} + R_{\mathrm{min}/2,j}`, both radii from the
       residue-type table
     - :math:`\lambda_{ij}\,\varepsilon` of the IDR model
   * - Disordered and folded
     - Ashbaugh–Hatch 12-6
     - Table radius of the disordered residue plus structure radius of the
       folded residue
     - :math:`\lambda_{ij}\,\varepsilon` of the IDR model
   * - Beads of two different copies (multi-copy run)
     - None
     - Not evaluated
     - Not evaluated
   * - Nascent bead and ribosome bead (synthesis)
     - Separate 12-10-6
     - :math:`rm_i + rm_j`, nascent radius as in the rows above, ribosome radius
       from the bead-type table
     - ``RIBO_NC_EPS_KJ`` (0.000132 kcal/mol)
   * - Ribosome and ribosome (synthesis)
     - None, except for a freed ribosomal-protein loop
     - Not evaluated
     - Not evaluated

Debye–Hückel electrostatics is a separate force. It acts on the pairs of one
chain, on the pairs inside each copy in a multi-copy run, and on
nascent–nascent and nascent–ribosome pairs during synthesis. Pairs separated by
one or two bonds are excluded from every non-bonded force
(:ref:`theory-exclusions`).


Single chain: the contact matrices
----------------------------------

:meth:`~topo.core.models.models.buildCoarseGrainModel` calls
:func:`~topo.utils.nonbonded.build_nonbonded_interaction` on the full input
structure. The function returns the matrix of well positions, the matrix of well
depths and the radius :math:`R_{\mathrm{min}/2}` of each residue. When the domain
file has a ``disordered:`` section it also returns the indices of the disordered
residues and the energy scale :math:`\varepsilon` of the IDR model.

#. Native contacts. A pair with a hydrogen bond, a backbone–sidechain contact or
   a sidechain–sidechain contact in the input structure is a native contact. Its
   :math:`R_{ij}` is the Cα–Cα distance in that structure. Its
   :math:`\varepsilon_{ij}` is the sum of the three contact energies, with the
   sidechain–sidechain term multiplied by the domain ``nscale``
   (:doc:`domain_definition`).

#. Radius of each residue.
   :func:`~topo.utils.nonbonded.calculate_rmin_2_values` sets
   :math:`R_{\mathrm{min}/2,i}` to :math:`\tfrac{1}{2}\,2^{1/6}` times the
   shortest Cα–Cα distance from residue *i* to a residue that is not in native
   contact with *i* and is more than two positions away in sequence. With a
   ``disordered:`` section, disordered residues are left out of that search, so
   the radius of a folded residue depends on folded residues only.

   .. literalinclude:: ../../topo/utils/nonbonded.py
      :language: python
      :caption: topo/utils/nonbonded.py
      :start-at: dis_mask = None
      :end-at: exclude=dis_mask)
      :lineno-match:
      :dedent:

#. Pairs without a native contact receive
   :math:`R_{ij} = R_{\mathrm{min}/2,i} + R_{\mathrm{min}/2,j}` and
   :math:`\varepsilon_{ij}` = ``NON_NATIVE_KJ``.

#. Disordered residues. If the domain file has a ``disordered:`` section,
   :func:`~topo.utils.nonbonded.apply_disorder` overwrites three quantities in
   place. It replaces the radius of each disordered residue by the value for its
   residue type in :mod:`topo.parameters.model_parameters`:

   .. literalinclude:: ../../topo/utils/nonbonded.py
      :language: python
      :caption: topo/utils/nonbonded.py
      :start-at: rmin_2_nm[dis_idx] = [IDR_RMIN_2_NM
      :end-at: rmin_2_nm[dis_idx] = [IDR_RMIN_2_NM
      :lineno-match:
      :dedent:

   It replaces :math:`R_{ij}` of every pair with at least one disordered residue
   by the sum of the two radii. A native distance of such a pair is lost:

   .. literalinclude:: ../../topo/utils/nonbonded.py
      :language: python
      :caption: topo/utils/nonbonded.py
      :start-at: rmin_matrix[involves_dis] = (
      :end-at: rmin_2_nm[:, None] + rmin_2_nm[None, :])[involves_dis]
      :lineno-match:
      :dedent:

   It replaces :math:`\varepsilon_{ij}` of the same pairs by
   :math:`\lambda_{ij}\,\varepsilon`. The table :math:`\lambda` and the energy
   scale :math:`\varepsilon` are loaded by
   :func:`~topo.utils.nonbonded.load_idr_model` for the parameter set named by
   ``model:`` (:ref:`idr-models`):

   .. literalinclude:: ../../topo/utils/nonbonded.py
      :language: python
      :caption: topo/utils/nonbonded.py
      :start-at: names = [index_to_resname[i] for i in range(len(rmin_2_nm))]
      :end-at: eps_ij[involves_dis] = well_depth[involves_dis]
      :lineno-match:
      :dedent:

   Folded residues keep the radius from step 2, and pairs of two folded residues
   are not changed.


Single chain: the forces
------------------------

:meth:`topo.core.system.addYukawaForces` creates the Debye–Hückel force without
an interaction group. It acts on all pairs and does not use the folded or
disordered label.

The builder then creates one or two contact forces from the matrices:

.. literalinclude:: ../../topo/core/models.py
   :language: python
   :caption: topo/core/models.py
   :start-at: if idr is None and rna is None:
   :end-at: idr_idx + rna_idx, folded_idx, epsilon_kj)
   :lineno-match:
   :dedent:

Without disordered residues, :meth:`topo.core.system.addCustomNonBondedForce`
creates one Gō 12-10-6 force that evaluates every pair. With disordered
residues, the same method creates the Gō force with a single interaction group,
folded × folded, and :meth:`topo.core.system.addIDRNonBondedForce` creates an
Ashbaugh–Hatch force with the groups disordered × disordered and
disordered × folded:

.. literalinclude:: ../../topo/core/system.py
   :language: python
   :caption: topo/core/system.py
   :start-at: self.idr_non_bonded_force.addInteractionGroup(idr_idx, idr_idx)
   :end-at: self.idr_non_bonded_force.addInteractionGroup(idr_idx, folded_idx)
   :lineno-match:
   :dedent:

When the system contains an RNA chain (:ref:`rna-model`), its beads are added to the
disordered ones in these groups, with :math:`\lambda_{ij}` from the RNA model
(:ref:`rna-pairing`; 0 for ``tis``) for every pair that includes an RNA bead. The Ashbaugh–Hatch force is then created even if the protein has
no disordered residue, and the Gō force keeps folded × folded pairs only.

Both forces read the same matrix of well positions. The Gō force reads the
matrix of well depths. The Ashbaugh–Hatch force reads
:math:`\lambda_{ij} = \varepsilon_{ij} / \varepsilon` as its table and
:math:`\varepsilon` as a global parameter. The groups of the two forces do not
overlap, so each pair is evaluated by one of them.

:meth:`topo.core.system.createSystemObject` adds the particles and the forces to
the OpenMM ``System``.


Multi-copy runs
---------------

When ``n_copies`` in ``md.ini`` is larger than 1 (:doc:`simulation_control`),
:func:`topo.engine.build_system` replicates the finished single-chain
``System``:

.. literalinclude:: ../../topo/engine.py
   :language: python
   :caption: topo/engine.py
   :start-at: if cfg.n_copies > 1:
   :end-at: system, topology, positions = cgModel.system, cgModel.topology, cgModel.positions
   :lineno-match:
   :dedent:

:func:`~topo.utils.multichain.make_noninteracting_copies` calls
:func:`~topo.utils.multichain.replicate_system_intra_only`. That function
duplicates the particles and the bond constraints and rebuilds every force with
the atom indices of copy *k* shifted by *k n*, where *n* is the number of beads
in one chain. The contact matrices are not recomputed. Each force keeps its
tables, and the per-bead parameters of the single chain are repeated for every
copy.

The copies do not interact because of the interaction groups:

.. literalinclude:: ../../topo/utils/multichain.py
   :language: python
   :caption: topo/utils/multichain.py
   :start-at: n_groups = force.getNumInteractionGroups()
   :end-at: [j + off for j in s2])
   :lineno-match:
   :dedent:

A force without groups receives one group per copy that pairs the copy with
itself. This is the case for Debye–Hückel, and for the Gō force when there are
no disordered residues. A force that already has groups has each group repeated
for each copy with shifted indices. This is the case for the Gō force restricted
to folded × folded and for the Ashbaugh–Hatch force. No group contains beads of
two copies.

:func:`~topo.utils.multichain.replicate_positions` translates copy *k* by *k*
times ``copy_shift`` along *x*. The shift only separates the starting
coordinates. Copies that overlap in space still do not interact.

Each energy column of the log is the sum over all copies. Centre-of-mass motion
removal is added only when ``nstcomm`` is set, and it acts on all copies
together. After the run, :func:`~topo.utils.multichain.split_chains` writes one
trajectory per copy (:doc:`python_api`).


Synthesis on the ribosome
-------------------------

``topo-csp`` simulates one nascent chain (:doc:`continuous_synthesis`). The
``n_copies`` option is not used.

#. Ribosome parameters. :func:`~topo.csp.ribosome.load_ribosome` reads the
   radius and the charge of each ribosome bead from the bead-type table in
   :mod:`topo.parameters.model_parameters`. Ribosome radii are not derived from
   the ribosome structure.

#. Contact matrices. :func:`~topo.csp.core.precompute_contacts` runs
   :func:`~topo.utils.nonbonded.build_nonbonded_interaction` once, on the
   full-length native structure. The matrices are the ones a ``topo-mdrun``
   simulation of the full-length protein uses, with the disordered-residue step
   included.

#. Truncation to length *L*. For each nascent length,
   :func:`~topo.csp.core.run_length` takes the first *L* rows and columns of
   the two matrices, the first *L* radii and the disordered indices below *L*:

   .. literalinclude:: ../../topo/csp/core.py
      :language: python
      :caption: topo/csp/core.py
      :start-at: R_L = np.ascontiguousarray(R_full[:L, :L])
      :end-at: idr_L = {'idx': idx, 'epsilon_kj': idr_full['epsilon_kj']}
      :lineno-match:
      :dedent:

   The contact matrices are not rebuilt from the truncated structure. The radius
   of a folded residue, and its native contacts with the other residues among
   the first *L*, are those computed from the complete fold. The truncated
   structure written by :func:`~topo.csp.core.write_subset_structure` supplies
   the bonded terms, the masses and the charges.

#. Nascent chain. :func:`~topo.csp.core.build_length_model` creates the bonded
   terms, the Debye–Hückel force and the contact forces for the *L* nascent
   beads in the same way as the single-chain build. Until the first disordered
   residue has emerged there is one Gō force without an interaction group.

#. Ribosome beads. :func:`~topo.csp.ribosome.append_ribosome` appends the
   ribosome beads with mass 0, so the integrator does not move them. It gives
   each ribosome bead a placeholder entry in the Gō and Ashbaugh–Hatch forces
   and keeps the interaction groups of these two forces inside the nascent
   chain:

   .. literalinclude:: ../../topo/csp/ribosome.py
      :language: python
      :caption: topo/csp/ribosome.py
      :start-at: cf = nascent_model.custom_non_bonded_force
      :end-at: cf.addInteractionGroup(nascent_idx, nascent_idx)
      :lineno-match:
      :dedent:

   It adds the ribosome charges to the Debye–Hückel force and restricts that
   force to nascent × nascent and nascent × ribosome pairs.

#. Nascent–ribosome excluded volume. The same function creates a separate
   12-10-6 force with the interaction group nascent × ribosome:

   .. literalinclude:: ../../topo/csp/ribosome.py
      :language: python
      :caption: topo/csp/ribosome.py
      :start-at: nc = mm.CustomNonbondedForce(_NC_126_ENERGY)
      :end-at: nc.addPerParticleParameter("rm")
      :lineno-match:
      :dedent:

   The well depth is the single value ``RIBO_NC_EPS_KJ`` for every pair, and
   :math:`R_{ij} = rm_i + rm_j`. For a nascent bead, *rm* is the radius from
   step 3: the structure radius for a folded residue and the table radius for a
   disordered residue. For a ribosome bead it is the value from step 1. With
   ``nascent_ev_radii = per_aa`` (:doc:`synthesis_control`), every nascent bead
   uses the table radius. Folded and disordered nascent beads interact with the
   ribosome through this force. The Ashbaugh–Hatch force is not used for
   nascent–ribosome pairs, and there are no native contacts between the nascent
   chain and the ribosome.

#. Ribosome–ribosome pairs are not evaluated. The exception is a
   ribosomal-protein loop freed with ``ribo_free_mask`` (:ref:`flexible-loop`).
   For that loop, :func:`~topo.csp.ribosome.append_flexible_l24_loop` adds the
   groups loop × loop and loop × frozen ribosome to the force of step 6, and
   adds the native contacts of the loop as bonds.


Listing the pair sets of a built model
--------------------------------------

The interaction groups can be read back from a built model. The example uses
the mixed folded and disordered protein of :doc:`../tutorials/A7_idr_mixed`:

.. code-block:: python

   import openmm as mm
   import topo

   cg = topo.models.buildCoarseGrainModel(
       "P28566.pdb", domain_def="domain.yaml",
       stride_output_file="P28566_stride.dat")

   for force in cg.system.getForces():
       if isinstance(force, mm.CustomNonbondedForce):
           print(force.getEnergyFunction().split(";")[0])
           for g in range(force.getNumInteractionGroups()):
               set1, set2 = force.getInteractionGroupParameters(g)
               print("   group", g, ":", len(set1), "x", len(set2), "beads")

The loop prints, for this protein (283 folded and 82 disordered residues):

.. code-block:: text

   factor*charge1*charge2/epsilon_r/r*exp(-r/lD)
   eps*(13*(R/r)^12 - 18*(R/r)^10 + 4*(R/r)^6)
      group 0 : 283 x 283 beads
   epsilon*select(step(r - R), lam*LJ, LJ + 1 - lam)
      group 0 : 82 x 82 beads
      group 1 : 82 x 283 beads

The Debye–Hückel force has no group, the Gō force has the folded × folded
group, and the Ashbaugh–Hatch force has the two groups that contain a
disordered residue.


See also
--------

* :doc:`model_theory`: the functional form and the constants of every term.
* :doc:`disordered_regions`: the Ashbaugh–Hatch form and the IDR models.
* :doc:`python_api`: multi-copy replication and trajectory splitting from
  Python.
* :doc:`continuous_synthesis`: the synthesis protocol.
* :doc:`../diagrams`: the call order of the runners.
