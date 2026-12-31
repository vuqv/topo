r"""
Bead types, and the parameters of the Ashbaugh-Hatch force for each pair of them.

A particle has a **name**, which gives its mass, charge and Rmin/2, and a **kind**, its role in
the system: ``folded``, ``idr``, ``rna``, ``ribosome`` or ``other``. An amino acid has one name in
every role. The RNA beads of the ribosome have names of their own (``RIBO_P``, ``RIBO_R``,
``RIBO_BR``), because they can be in one system with the beads of an RNA model.

The parameters of a pair come from the first of these that gives them:

1. an entry for the two names, from an RNA model or a bead file;
2. :data:`KIND_TABLE`, by the kinds of the two beads. ``MODEL`` stands for the lambda table of the
   chosen IDR or RNA model;
3. the default: R = sum of the two Rmin/2, epsilon = :data:`EPSILON_KJ`, lambda = 0.

A new bead needs a YAML file and no code::

    beads:
      X: {mass: 95.0, charge: -1.0, Rmin_2: 0.35}    # Da, e, nm; optional kind: other
    pairs:                                           # optional
      X-LYS: {lambda: 0.30}
      X-Y:   {Rmin: 0.32, epsilon_kj: 0.8368}        # nm, kJ/mol

All energies are in kJ/mol and all lengths in nm.
"""
import math
import warnings
from pathlib import Path
from typing import NamedTuple, Optional

import numpy as np
import yaml

from .model_parameters import parameters, protein_list

# 0.2 kcal/mol, the epsilon of the IDR and RNA models.
EPSILON_KJ = 0.8368
# Excluded volume of folded non-native pairs and of the ribosome. Their radii (Karanicolas-Brooks,
# O'Brien) were made for the 12-10-6 with epsilon = 0.000132 kcal/mol. This epsilon gives lambda = 0
# the same second virial coefficient at the same R, at 298 K.
EPSILON_SOFT_KJ = 0.00387

# The lambda of the IDR and RNA models lies between -0.19 and 1.18; a value beyond this limit is
# more likely a typing error (30 for 0.30).
LAMBDA_LIMIT = 2.0

KINDS = ("folded", "idr", "rna", "ribosome", "other")
MODEL = "model"
_KIND_RULES = {
    ("idr", "idr"): (EPSILON_KJ, MODEL),
    ("idr", "folded"): (EPSILON_KJ, MODEL),
    ("rna", "rna"): (EPSILON_KJ, MODEL),
    ("rna", "idr"): (EPSILON_KJ, MODEL),
    ("rna", "folded"): (EPSILON_KJ, MODEL),
    ("folded", "folded"): (EPSILON_SOFT_KJ, 0.0),
    **{("ribosome", kind): (EPSILON_SOFT_KJ, 0.0) for kind in KINDS},
}
#: ``{(kind, kind): (epsilon, lambda)}``, in both orders. Kinds that are not listed take the default.
KIND_TABLE = {pair: rule for (a, b), rule in _KIND_RULES.items() for pair in ((a, b), (b, a))}

RIBOSOME_RNA = ("RIBO_P", "RIBO_R", "RIBO_BR")


class Bead(NamedTuple):
    """One bead type."""
    mass: float               # Da
    charge: float             # e
    rmin_2: float             # nm
    kind: Optional[str]       # None for an amino acid: the kind depends on the residue
    source: str


class _UniqueKeyLoader(yaml.SafeLoader):
    """YAML loader that stops at a key given twice; the standard one keeps the last value."""

    def construct_mapping(self, node, deep=False):
        keys = [self.construct_object(key, deep=True) for key, _ in node.value]
        for k, key in enumerate(keys):
            if key in keys[:k]:
                raise ValueError(f"{key} is given twice (line {node.value[k][0].start_mark.line + 1}).")
        return super().construct_mapping(node, deep)


class BeadRegistry:
    """The bead types of one system, and the entries for pairs of names.

    Starts with the amino acids and the ribosome beads. The beads of the one RNA model in the
    system are added with :meth:`add`, and the user's with :meth:`load`.
    """

    def __init__(self):
        self.beads, self.pairs = {}, {}
        table = parameters["topo"]
        for name in list(protein_list) + list(RIBOSOME_RNA):
            p = table[name]
            self.add(name, p["mass"], p["charge"], p["Rmin_2"],
                     "ribosome" if name in RIBOSOME_RNA else None, "TOPO")

    def add(self, name, mass, charge, rmin_2, kind="other", source="TOPO") -> None:
        """Add a bead type. ``ValueError`` if the name exists or a value makes no sense."""
        if not isinstance(name, str) or not name or "-" in name:
            raise ValueError(f"{source}: {name!r} cannot be a bead name; use text without '-', "
                             f"in quotes if YAML reads it as something else (Y, N, ON).")
        if name in self.beads:
            raise ValueError(f"{source}: bead {name} is already defined in "
                             f"{self.beads[name].source}.")
        if kind is not None and kind not in KINDS:
            raise ValueError(f"{source}: bead {name} has kind {kind!r}; expected one of "
                             f"{', '.join(KINDS)}.")
        mass, charge, rmin_2 = (_number(source, f"bead {name}", label, value) for label, value in
                                (("mass", mass), ("charge", charge), ("Rmin_2", rmin_2)))
        if mass <= 0 or rmin_2 <= 0:
            raise ValueError(f"{source}: bead {name} needs a mass and an Rmin_2 above zero.")
        self.beads[name] = Bead(mass, charge, rmin_2, kind, source)

    def add_pair(self, a, b, rmin=None, epsilon_kj=None, lam=None, source="TOPO") -> None:
        """Set R (nm), epsilon (kJ/mol) or lambda for two bead names, whatever their kinds."""
        for name in (a, b):
            if name not in self.beads:
                raise ValueError(f"{source}: pair {a}-{b} names an unknown bead, {name}.")
        if (a, b) in self.pairs and self.pairs[a, b]["source"] == source:
            raise ValueError(f"{source}: pair {a}-{b} is given twice.")
        what = f"pair {a}-{b}"
        rmin, epsilon_kj, lam = (None if value is None else _number(source, what, label, value)
                                 for label, value in (("Rmin", rmin), ("epsilon_kj", epsilon_kj),
                                                      ("lambda", lam)))
        if rmin is None and epsilon_kj is None and lam is None:
            raise ValueError(f"{source}: {what} gives none of Rmin, epsilon_kj and lambda.")
        for label, value in (("Rmin", rmin), ("epsilon_kj", epsilon_kj)):
            if value is not None and value <= 0:
                raise ValueError(f"{source}: {what} needs {label} above zero.")
        if lam is not None and abs(lam) > LAMBDA_LIMIT:
            warnings.warn(f"{source}: {what} has lambda = {lam:g}. The models use values between "
                          f"-0.19 and 1.18; is this a typing error?", stacklevel=2)
        entry = {"rmin": rmin, "epsilon": epsilon_kj, "lambda": lam}
        # A later file overrides an earlier entry value by value.
        old = self.pairs.get((a, b), {})
        entry = {k: old.get(k) if v is None else v for k, v in entry.items()}
        self.pairs[a, b] = self.pairs[b, a] = dict(entry, source=source)

    def load(self, path) -> None:
        """Read a bead file (format in the module description)."""
        path = Path(path)
        with open(path) as handle:
            try:
                data = yaml.load(handle, Loader=_UniqueKeyLoader) or {}
            except ValueError as error:
                raise ValueError(f"{path}: {error}") from None
        unknown = set(data) - {"beads", "pairs"}
        if unknown:
            raise ValueError(f"{path}: unknown section(s) {', '.join(map(str, unknown))}; "
                             f"expected beads and pairs.")
        for name, values in (data.get("beads") or {}).items():
            _check_keys(path, f"bead {name}", values, ("mass", "charge", "Rmin_2"), ("kind",))
            self.add(name, values["mass"], values["charge"], values["Rmin_2"],
                     values.get("kind", "other"), str(path))
        for pair, values in (data.get("pairs") or {}).items():
            names = str(pair).split("-")
            if len(names) != 2:
                raise ValueError(f"{path}: pair {pair!r} should be two bead names joined by '-'.")
            _check_keys(path, f"pair {pair}", values, (), ("Rmin", "epsilon_kj", "lambda"))
            self.add_pair(*names, values.get("Rmin"), values.get("epsilon_kj"),
                          values.get("lambda"), str(path))


def make_registry(rna=None, bead_files=None) -> BeadRegistry:
    """Registry of one system: TOPO's beads, those of its RNA model, and the user's files.

    ``rna`` is a :class:`topo.core.rna.rna_system` or None, and ``bead_files`` a path or a list
    of paths.
    """
    registry = BeadRegistry()
    if rna is not None:
        source = f"RNA model {rna.rna_model}"
        for name, (mass, charge, rmin_2) in rna.bead_table().items():
            registry.add(name, mass, charge, rmin_2, "rna", source)
        for a, b, rmin in rna.pair_distances():
            registry.add_pair(a, b, rmin=rmin, source=source)
    if isinstance(bead_files, (str, Path)):
        bead_files = [bead_files]
    for path in bead_files or []:
        registry.load(path)
    return registry


def _number(source, what, label, value) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        number = math.nan
    if not math.isfinite(number):
        raise ValueError(f"{source}: {what} has {label} = {value!r}, which is not a number.")
    return number


def _check_keys(path, what, values, needed, optional) -> None:
    if not isinstance(values, dict):
        raise ValueError(f"{path}: {what} has no values.")
    missing = [k for k in needed if values.get(k) is None]
    if missing:
        raise ValueError(f"{path}: {what} lacks {', '.join(missing)}.")
    unknown = set(values) - set(needed) - set(optional)
    if unknown:
        raise ValueError(f"{path}: {what} has unknown value(s) {', '.join(map(str, unknown))}.")


class PairTable:
    """Epsilon, lambda and explicit R for each pair of the (name, kind) present in a system.

    Parameters
    ----------
    registry : BeadRegistry
    lambdas : dict
        ``{(name, name): lambda}`` of the chosen IDR and RNA models, in both orders.
    """

    def __init__(self, registry: BeadRegistry, lambdas: dict):
        self.registry, self.lambdas = registry, lambdas
        # True if the force evaluates pairs of fixed ribosome beads (topo.csp.ribosome): their
        # epsilon in the force is then zero, because their energy is a constant.
        self.ribosome_is_fixed = False
        self.types = []
        self._code = {}

    def code(self, name: str, kind: str) -> int:
        """Index of the type in the tables; a new type is added."""
        if (name, kind) not in self._code:
            if name not in self.registry.beads:
                raise ValueError(f"Bead {name!r} is not defined.")
            if kind not in KINDS:
                raise ValueError(f"Unknown kind {kind!r} of bead {name}.")
            self._code[name, kind] = len(self.types)
            self.types.append((name, kind))
        return self._code[name, kind]

    def pair(self, i: int, j: int):
        """``(epsilon, lambda, R or None, sources)`` of types ``i`` and ``j``."""
        (a, kind_a), (b, kind_b) = self.types[i], self.types[j]
        sources = {"R": "sum", "epsilon": "kinds", "lambda": "kinds"}
        if (kind_a, kind_b) in KIND_TABLE:
            epsilon, lam = KIND_TABLE[kind_a, kind_b]
        else:
            epsilon, lam = EPSILON_KJ, 0.0
            sources["epsilon"] = sources["lambda"] = "default"
        if lam == MODEL:
            lam = self.lambdas.get((a, b))
            sources["lambda"] = "model"
            if lam is None:
                lam, sources["lambda"] = 0.0, "default"
        entry, rmin = self.registry.pairs.get((a, b)), None
        if entry is not None:
            if entry["rmin"] is not None:
                rmin, sources["R"] = entry["rmin"], entry["source"]
            if entry["epsilon"] is not None:
                epsilon, sources["epsilon"] = entry["epsilon"], entry["source"]
            if entry["lambda"] is not None:
                lam, sources["lambda"] = entry["lambda"], entry["source"]
        return epsilon, lam, rmin, sources

    def arrays(self):
        """(n x n) epsilon, lambda and explicit R (0 where R is the sum of the two Rmin/2)."""
        n = len(self.types)
        epsilon, lam, rmin = (np.zeros((n, n)) for _ in range(3))
        for i in range(n):
            for j in range(i + 1):
                e, l, r, _ = self.pair(i, j)
                if self.ribosome_is_fixed and self.types[i][1] == self.types[j][1] == "ribosome":
                    e = 0.0
                epsilon[i, j] = epsilon[j, i] = e
                lam[i, j] = lam[j, i] = l
                rmin[i, j] = rmin[j, i] = r or 0.0
        return epsilon, lam, rmin

    def rows(self, codes, rmin_2, mobile):
        """One dict for each pair of types present, with R as a range over the particles.

        ``mobile`` tells for each particle whether it can move. Two ribosome types without a mobile
        particle are left out, because the forces skip pairs of fixed beads.
        """
        codes, rmin_2 = np.asarray(codes), np.asarray(rmin_2, dtype=float)
        low = [rmin_2[codes == i].min() for i in range(len(self.types))]
        high = [rmin_2[codes == i].max() for i in range(len(self.types))]
        moves = [bool(np.any(np.asarray(mobile)[codes == i])) for i in range(len(self.types))]
        for i, (a, kind_a) in enumerate(self.types):
            for j, (b, kind_b) in enumerate(self.types[:i + 1]):
                if kind_a == kind_b == "ribosome" and not (moves[i] or moves[j]):
                    continue
                epsilon, lam, r, source = self.pair(i, j)
                yield {"bead_1": b, "kind_1": kind_b, "bead_2": a, "kind_2": kind_a,
                       "R_min_nm": low[i] + low[j] if r is None else r,
                       "R_max_nm": high[i] + high[j] if r is None else r,
                       "epsilon_kj": epsilon, "lambda": lam, "R_source": source["R"],
                       "epsilon_source": source["epsilon"], "lambda_source": source["lambda"]}
