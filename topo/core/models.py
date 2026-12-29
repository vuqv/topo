#!/usr/bin/env python
# coding: utf-8

from typing import Any

from .rna import append_rna, check_idr_model, has_rna, make_rna, mixed_matrices, rna_system
from .system import system
from ..utils.nonbonded import build_nonbonded_interaction

def describe_rna(rna: rna_system, temperature: float = None) -> str:
    """One line for the log: model, size, temperature and the model's own settings."""
    parts = [f'{rna.rna_model}', f'{len(rna.sequence)} nucleotides', f'{rna.n_atoms} beads']
    if temperature is not None:
        parts.append(f'T = {float(temperature):g} K')
    return ', '.join(parts + [f'{name} = {value:g}' for name, value in rna.settings.items()])


class models:
    """
    A class to hold functions for the automated generation of default TOPO models.

    Methods
    -------
    """

    @staticmethod
    def buildCoarseGrainModel(structure_file: str,
                     minimize: bool = False,
                     model: str = 'topo',
                     domain_def: str = None,
                     stride_output_file: str = None,
                     box_dimension: Any = None,
                     constraints: Any = 'AllBonds',
                     check_forces: bool = True,
                     rna: rna_system = None,
                     rna_temperature: float = None,
                     rna_distance: float = 1.0):
        """
        Build a topology-based coarse-grained model for a folded protein system.

        Creates an alpha-carbon only system with bonds, angles, periodic torsions,
        Yukawa electrostatics, and structure-based (contact) non-bonded interactions.
        Optionally uses domain definitions and STRIDE output for contact-based potentials.

        Parameters
        ----------
        structure_file : str
            Path to the input structure file (PDB/CIF).
        minimize : bool, optional (default: False)
            If True, run energy minimization on the initial structure.
        model : str, optional (default: 'topo')
            Model name; currently only 'topo' is supported.
        domain_def : str, optional
            Path to domain definition file (e.g. domain.yaml) for contact-based non-bonded.
        stride_output_file : str, optional
            Path to STRIDE output file for secondary structure.
        box_dimension : float or array, optional
            If set, use PBC (cubic if float, rectangular if [x,y,z]).
        constraints : str or None, optional (default: 'AllBonds')
            Controls the treatment of covalent bonds. These two modes are mutually
            exclusive (a bond is never both constrained and harmonic):

            - 'AllBonds' : rigid bonds. A distance constraint is added at each
              bond's equilibrium length and no harmonic bond force is created.
            - None (or the string 'None'/'none') : flexible bonds. A harmonic
              bond force is created and no constraints are added.
        check_forces : bool, optional (default: True)
            If True, run the build-time energy/large-force check on the initial
            input structure. Set False when restarting from a checkpoint, where
            the input-structure energy is irrelevant (the loaded state, not the
            PDB geometry, is what gets simulated).
        rna, rna_temperature, rna_distance
            RNA chain to add; use :meth:`buildProteinRNAModel` instead of setting these.

        Returns
        -------
        topo_model : topo.core.system
            Initialized coarse-grained system ready for simulation.
        """

        print('')
        print('=' * 66)
        print('[ System build ]')
        print('=' * 66)
        print(f'Building CA coarse-grained model (model={model}) from {structure_file}')

        topo_model = system(structure_file, model)

        # Build alpha-carbon topology (atoms, bonds, angles).
        topo_model.getCAlphaOnly()
        topo_model.native_positions = topo_model.positions      # kept when positions are minimized
        topo_model.getAtoms()
        topo_model.getBonds()
        topo_model.getAngles()

        # Resolve the bond-constraint mode. Accepted values: 'AllBonds' (rigid,
        # default) or None / 'None' / 'none' (flexible). Rigid and flexible are
        # mutually exclusive, so a bond is never both constrained and harmonic.
        if constraints is None or str(constraints).strip().lower() == 'none':
            use_constraints = False
        elif str(constraints).strip().lower() == 'allbonds':
            use_constraints = True
        else:
            raise ValueError(
                f"Invalid constraints option: {constraints!r}. "
                f"Expected 'AllBonds' or None.")

        bond_mode = 'rigid (AllBonds)' if use_constraints else 'flexible (harmonic)'
        print(f'  chains={topo_model.n_chains}  CA atoms={topo_model.n_atoms}  '
              f'bonds={topo_model.n_bonds}  angles={topo_model.n_angles}')
        print(f'  bonds: {bond_mode}')

        # Rigid bonds: constrain every bond at its equilibrium length (no harmonic
        # bond force is added later in that case).
        if use_constraints:
            for bond in topo_model.bonds:
                topo_model.system.addConstraint(bond[0].index, bond[1].index, topo_model.bonds[bond][0])

        # Per-residue particle properties. Mass/charge are per-AA (model_parameters).
        # The excluded-volume radius is the per-residue K-B Rmin/2 (structure-derived),
        # set from the contact build below -- NOT the fixed per-AA model_parameters value
        # (that is the rigid ribosome scenery radius). See setParticlesRadii after the
        # build_nonbonded_interaction call.
        topo_model.setCAMassPerResidueType()
        topo_model.setCAChargePerResidueType()

        # set particle interactions and add forces to system
        topo_model.setBondForceConstants()

        # Only add the harmonic bond force when bonds are flexible. With rigid
        # bonds (constraints=AllBonds) the distance is pinned, so a harmonic term
        # would be redundant (it contributes ~0 energy/force) and would also show
        # a misleading non-zero bond energy on the unconstrained input geometry.
        if not use_constraints:
            topo_model.addHarmonicBondForces()

        topo_model.addGaussianAngleForces()

        # add Periodic Torsion angle for topo model
        topo_model.getTorsions()
        topo_model.addPeriodicTorsionForce()

        if box_dimension:
            use_pbc = True
            if isinstance(box_dimension, list):
                """
                OpenMM use this to write dimension in PDB and dcd file. Require one-argument, so zip box dimension into 
                one variable.
                Rectangular box, given parameter is array of three number
                """
                topo_model.topology.setPeriodicBoxVectors(
                    ((box_dimension[0], 0, 0), (0, box_dimension[1], 0), (0, 0, box_dimension[2])))
            else:
                # cubic box, given parameter is single float
                topo_model.topology.setPeriodicBoxVectors(
                    ((box_dimension, 0, 0), (0, box_dimension, 0), (0, 0, box_dimension)))

            unit_cell = topo_model.topology.getPeriodicBoxVectors()
            # use this to write coordinate in PBC box. requires 3 numbers, unzip to 3
            topo_model.system.setDefaultPeriodicBoxVectors(*unit_cell)

        else:
            use_pbc = False

        if rna is not None:
            # Check the protein's bonds here: the RNA's are its model's own r0, up to 0.59 nm.
            topo_model.checkBondDistances()
            box = None if not box_dimension else (
                box_dimension if isinstance(box_dimension, list) else [box_dimension] * 3)
            append_rna(topo_model, rna, rna_temperature, rna_distance, box)

        topo_model.addYukawaForces(use_pbc)

        # non-bonded interaction
        # The structure-based (contact) non-bonded term is a core part of the TOPO
        # model: without it there are no native/Go contacts, no H-bond/sidechain
        # energies, and no domain scaling. A failure here must be fatal rather than
        # silently swallowed, otherwise the simulation runs an incomplete force field.
        try:
            rmin_matrix, energy_matrix, rmin_2, idr = build_nonbonded_interaction(
                structure_file,
                domain_def,
                stride_output_file,
                return_rmin_2=True,
                return_idr=True,
            )
        except Exception as e:
            raise RuntimeError(
                "Failed to build the TOPO structure-based non-bonded interactions "
                f"(domain_def={domain_def!r}, stride_output_file={stride_output_file!r}): {e}"
            ) from e

        n_protein = len(rmin_2)
        if rna is not None:
            residue_names = [a.residue.name for a in topo_model.atoms[:n_protein]]
            rmin_matrix, energy_matrix = mixed_matrices(rmin_matrix, energy_matrix, rmin_2,
                                                        residue_names, rna)
            rmin_2 = list(rmin_2) + list(rna.particle_rmin_2)
        print(f'  contact matrices: {rmin_matrix.shape}')

        # Store the matrices on the model for later use
        topo_model.rmin_matrix = rmin_matrix
        topo_model.energy_matrix = energy_matrix

        # Excluded-volume radius = per-residue K-B Rmin/2 (structure-derived), matching the
        # non-native contacts. particle_rmin_2 feeds only dumpForceFieldData; this keeps that dump
        # consistent with the actual per-residue radii rather than a fixed per-AA lookup.
        topo_model.setParticlesRadii(list(rmin_2))

        # Add the contact non-bonded force(s). With no disordered residues this is the
        # single unrestricted 12-10-6 -- the pre-IDR path, untouched. With disorder the
        # pairs are partitioned across two forces with disjoint domains: the 12-10-6
        # keeps {folded} x {folded} (a native contact, desolvation barrier and all),
        # while every pair touching an IDR bead goes to the Ashbaugh-Hatch 12-6. The
        # partition is computed once, here, and neither force's groups are widened later.
        # RNA beads join the disordered ones: their pairs are Ashbaugh-Hatch, with lambda from
        # the RNA model.
        if idr is None and rna is None:
            topo_model.addCustomNonBondedForce(rmin_matrix, energy_matrix, use_pbc)
        else:
            idr_idx = [] if idr is None else [int(i) for i in idr['idx']]
            epsilon_kj = rna.lambda_table.epsilon_kj if idr is None else idr['epsilon_kj']
            if rna is not None and epsilon_kj != rna.lambda_table.epsilon_kj:
                raise ValueError(f"The IDR model uses epsilon = {epsilon_kj} kJ/mol and the RNA "
                                 f"{rna.lambda_table.epsilon_kj}; one force cannot hold both.")
            folded_idx = sorted(set(range(n_protein)) - set(idr_idx))
            rna_idx = list(range(n_protein, topo_model.n_atoms))
            print(f'  disorder: {len(idr_idx)} IDR bead(s), {len(folded_idx)} folded '
                  f'(epsilon = {epsilon_kj} kJ/mol)' + (f', {len(rna_idx)} RNA' if rna_idx else ''))
            topo_model.addCustomNonBondedForce(rmin_matrix, energy_matrix, use_pbc,
                                               interaction_group=(folded_idx, folded_idx))
            topo_model.addIDRNonBondedForce(rmin_matrix,
                                            energy_matrix / epsilon_kj, use_pbc,
                                            idr_idx + rna_idx, folded_idx, epsilon_kj)

        # Generate the system object and add previously generated forces. The
        # bond-distance check always runs (it validates the built geometry; with RNA
        # it ran above, before the chain was added); the
        # large-force / initial-energy check is skipped on restart (check_forces
        # is False there) since the loaded checkpoint state is what matters.
        topo_model.createSystemObject(minimize=minimize, check_bond_distances=rna is None,
                                      check_large_forces=check_forces)

        return topo_model

    @staticmethod
    def buildRNAModel(sequence: str,
                       temperature: float = None,
                       minimize: bool = False,
                       seed: int = None,
                       phosphate_charge: float = None,
                       terminal_charge: float = None,
                       box_dimension: Any = None,
                       check_forces: bool = True,
                       rna_model: str = 'tis'):
        """
        Build an isolated, unstructured RNA chain.

        See :mod:`topo.core.rna` for the model. The bonds are always harmonic.

        Parameters
        ----------
        sequence : str
            RNA sequence, 5' to 3', or the path of a FASTA / plain-text file. T is read as U.
        temperature : float
            Temperature of the run in kelvin. Required by ``tis``, where it sets the stacking
            depth, so the run must stay at this temperature.
        minimize : bool, optional (default: False)
            If True, minimize the starting coordinates.
        seed : int, optional
            Seed of the starting coordinates; random when not given.
        phosphate_charge : float, optional
            ``tis`` only, where the default is -1. Change it only to compare with the published
            model, which uses a reduced charge.
        terminal_charge : float, optional
            ``tis`` only, where the default is 0. Charge of the phosphate after the last
            nucleotide. -1 suits a fragment of a longer message.
        box_dimension : float or array, optional
            If set, use PBC (cubic if float, rectangular if [x,y,z]).
        check_forces : bool, optional (default: True)
            If True, report the energies and largest force of the starting coordinates.
        rna_model : str, optional (default: 'tis')
            One of :data:`topo.core.rna.RNA_MODELS`.

        Returns
        -------
        topo.core.rna.rna_system
        """
        model = make_rna(rna_model, sequence, temperature, seed=seed,
                         phosphate_charge=phosphate_charge, terminal_charge=terminal_charge)
        print(f'Building RNA model: {describe_rna(model, temperature)}, seed = {model.seed}')

        use_pbc = bool(box_dimension)
        if use_pbc:
            box = box_dimension if isinstance(box_dimension, (list, tuple)) else [box_dimension] * 3
            vectors = ((box[0], 0, 0), (0, box[1], 0), (0, 0, box[2]))
            model.topology.setPeriodicBoxVectors(vectors)
            model.system.setDefaultPeriodicBoxVectors(*model.topology.getPeriodicBoxVectors())

        model.addHarmonicBondForces()
        model.harmonicBondForce.setUsesPeriodicBoundaryConditions(use_pbc)
        model.addYukawaForces(use_pbc)
        model.addShortRangeForce(use_pbc)
        model.addBondedForces(temperature, use_pbc)
        # The bond lengths are the model's own r0, so the check of long bonds has no use here.
        model.createSystemObject(minimize=minimize, check_bond_distances=False,
                                 check_large_forces=check_forces)
        return model

    @staticmethod
    def buildProteinRNAModel(structure_file: str,
                             sequence: str = None,
                             temperature: float = None,
                             seed: int = None,
                             phosphate_charge: float = None,
                             terminal_charge: float = None,
                             rna_distance: float = 1.0,
                             rna_model: str = 'tis',
                             **protein_options):
        """
        Build one protein (folded, disordered or both) together with one RNA chain.

        Every pair with an RNA bead is evaluated by the Ashbaugh-Hatch force, with lambda from
        the RNA model (0 for ``tis``: excluded volume only), and charged beads interact through
        the Yukawa force. The protein's own terms are those of :meth:`buildCoarseGrainModel`.

        Without periodic boundaries nothing keeps the two molecules together: use
        ``box_dimension`` to set the concentration.

        Parameters
        ----------
        structure_file : str
            Protein structure (PDB/CIF). Without ``sequence`` it must also contain the RNA
            chain, all-atom: the RNA then starts from the position it has in the file, and
            ``seed`` and ``rna_distance`` are not used. The file sets the starting
            coordinates only; no protein-RNA contact becomes a native contact.
        sequence, temperature, seed, phosphate_charge, terminal_charge, rna_model
            See :meth:`buildRNAModel`. ``seed`` also sets the RNA's starting position. A
            protein with disordered residues needs the RNA model that matches its IDR model.
        rna_distance : float, optional (default: 1.0)
            Starting distance (nm) between the protein and the closest RNA bead.
        **protein_options
            Passed to :meth:`buildCoarseGrainModel` (``domain_def``, ``constraints``,
            ``box_dimension``, ``minimize``, ...).

        Returns
        -------
        topo.core.system
            The protein beads come first; ``rna_start`` is the index of the first RNA bead,
            and ``rna`` holds the :class:`~topo.core.rna.rna_system` it was built from.
        """
        check_idr_model(rna_model, protein_options.get('domain_def'))
        if sequence is not None and has_rna(structure_file):
            raise ValueError(f"{structure_file} already contains RNA; remove the RNA sequence, or "
                             f"the RNA from the file.")
        rna = make_rna(rna_model, sequence, temperature, seed=seed,
                       phosphate_charge=phosphate_charge, terminal_charge=terminal_charge,
                       structure_file=structure_file if sequence is None else None)
        start = ('coordinates from the structure file' if sequence is None
                 else f'seed = {rna.seed}, {rna_distance:g} nm from the protein')
        print(f'Adding RNA: {describe_rna(rna, temperature)}, {start}')
        print(f'  protein-RNA lambda: {rna.lambda_table.source}')
        model = models.buildCoarseGrainModel(structure_file, rna=rna, rna_temperature=temperature,
                                             rna_distance=rna_distance, **protein_options)
        model.rna = rna
        return model
