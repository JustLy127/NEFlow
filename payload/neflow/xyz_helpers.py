"""Fixed-atom-mapping geometry tools for NEFlow.

Dependencies: Python standard library and NumPy. Coordinates are in angstrom;
energies in native xTB/Molclus XYZ comments are assumed to be Hartree only when
the comment has no unit or explicitly names Hartree/a.u. No atom permutation,
reflection alignment, clustering, conformer deletion, or energy conversion is
performed by this module.

The structure reference uses the following fields:
atoms use original_id/element/coordinates_A, bonds use a/b/order/distance_A,
and stereocenters use center_original_id/ordered_neighbors/sign.

All public atom-index arguments are ONE-BASED original atom IDs. A bare XYZ
has no independent atom IDs: element order can be checked, but an exchange of
same-element atoms cannot be proven absent from its labels alone. The caller
must preserve the original atom order through all external calculations.
"""

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, TextIO
import math
import re

import numpy as np


class XYZFormatError(ValueError):
    """Malformed XYZ text or nonfinite coordinates."""


class EnergyParseError(ValueError):
    """Ambiguous comment energy or an explicitly incompatible energy unit."""


_FLOAT = r"[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[EeDd][+-]?\d+)?"
_ENERGY = re.compile(
    rf"\b(?:total\s+|electronic\s+|scf\s+)?(?:energy|E)\b"
    rf"(?:\s*\((?P<paren_unit>[^)]*)\)|\s*\[(?P<bracket_unit>[^]]*)\])?"
    rf"\s*[:=]?\s*(?P<value>{_FLOAT})(?![\w.])",
    re.IGNORECASE,
)
_SUFFIX_UNIT = re.compile(
    r"^\s*(?P<unit>hartrees?\b|Eh\b|Ha\b|a\.?\s*u\.?\b|"
    r"atomic\s+units?\b|kcal(?:\s*/\s*mol)?\b|kJ(?:\s*/\s*mol)?\b|eV\b|J\s*/\s*mol\b)",
    re.IGNORECASE,
)
_BARE_ENERGY = re.compile(
    rf"^\s*(?P<value>{_FLOAT})\s*(?P<unit>hartrees?|Eh|Ha|a\.?\s*u\.?|atomic\s+units?)?\s*$",
    re.IGNORECASE,
)
_COMMENT_INDEX = re.compile(
    r"(?<!\w)#?\b(?P<kind>Structure|Cluster|Frame|Geom|Step)\b\s*[:=#]?\s*(?P<value>\d+)\b",
    re.IGNORECASE,
)
_ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
_VALID_SYMBOLS = set(_ELEMENTS[1:])

# Single-bond covalent radii (angstrom), used as conservative geometry screens,
# not bond-order perception. The actual reference bond length also constrains
# every accepted bond. Unknown elements fall back to reference lengths.
COVALENT_RADII_A: dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84,
    "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58,
    "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07,
    "S": 1.05, "Cl": 1.02, "Ar": 1.06, "K": 2.03, "Ca": 1.76,
    "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20,
    "Kr": 1.16, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "Sn": 1.39,
    "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40, "Pt": 1.36,
    "Au": 1.36, "Hg": 1.32, "Pb": 1.46,
}


def _symbol(token: str) -> str:
    """Normalize a chemical symbol or an atomic-number XYZ label."""
    if token.isdigit():
        number = int(token)
        if not 1 <= number < len(_ELEMENTS):
            raise XYZFormatError(f"Invalid atomic number: {token!r}")
        return _ELEMENTS[number]
    value = token[:1].upper() + token[1:].lower()
    if value not in _VALID_SYMBOLS:
        raise XYZFormatError(f"Unsupported element label: {token!r}")
    return value


def _number(token: str) -> float:
    value = float(token.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise XYZFormatError(f"Nonfinite number: {token!r}")
    return value


def _hartree_unit(unit: str | None) -> bool:
    if unit is None or not unit.strip():
        return True
    normalized = re.sub(r"[.\s]", "", unit).lower()
    return normalized in {"hartree", "hartrees", "eh", "ha", "au", "atomicunit", "atomicunits"}


def parse_energy_hartree(comment: str, *, strict_units: bool = True) -> float | None:
    """Read a labeled native XYZ energy without confusing it with frame IDs.

    Handles ``Energy = -22.60 a.u.``, ``Structure: 1 Energy: -22.60``,
    ``Energy (Hartree): -2.260D+1`` and a bare numeric-energy comment.
    An explicitly non-Hartree unit raises EnergyParseError by default; with
    strict_units=False it returns None. Multiple unequal labeled energies are
    rejected rather than silently selecting one. Original comments are untouched.
    """
    text = comment.replace("\N{MINUS SIGN}", "-")
    values: list[float] = []
    matches = list(_ENERGY.finditer(text))
    for match in matches:
        declared = match.group("paren_unit") or match.group("bracket_unit")
        trailing = _SUFFIX_UNIT.match(text[match.end():])
        units = [u for u in [declared, trailing.group("unit") if trailing else None] if u]
        if any(not _hartree_unit(u) for u in units):
            if strict_units:
                raise EnergyParseError(f"Comment energy is not declared in Hartree: {comment!r}")
            return None
        values.append(_number(match.group("value")))
    if not matches:
        bare = _BARE_ENERGY.fullmatch(text)
        if bare:
            values.append(_number(bare.group("value")))
    if not values:
        return None
    if any(not math.isclose(v, values[0], rel_tol=0.0, abs_tol=1e-10) for v in values[1:]):
        raise EnergyParseError(f"Multiple unequal labeled energies in comment: {comment!r}")
    return values[0]


def parse_comment_indices(comment: str) -> dict[str, int]:
    """Return explicit structure/cluster/frame/geom/step IDs, independently."""
    result: dict[str, int] = {}
    for match in _COMMENT_INDEX.finditer(comment):
        key = match.group("kind").lower()
        value = int(match.group("value"))
        if key in result and result[key] != value:
            raise XYZFormatError(f"Conflicting {key} IDs in comment: {comment!r}")
        result[key] = value
    return result


@dataclass
class XYZFrame:
    """One XYZ frame; source_ordinal is its 1-based position in the input."""

    symbols: tuple[str, ...]
    coordinates: np.ndarray
    comment: str = ""
    source_ordinal: int = 1
    energy_hartree: float | None = None
    comment_indices: dict[str, int] = field(default_factory=dict)
    extra_columns: tuple[tuple[str, ...], ...] = ()

    def __post_init__(self) -> None:
        self.symbols = tuple(_symbol(str(s)) for s in self.symbols)
        self.coordinates = np.array(self.coordinates, dtype=float, copy=True)
        if self.coordinates.shape != (len(self.symbols), 3):
            raise XYZFormatError("Coordinate shape must be (number of symbols, 3)")
        if not np.isfinite(self.coordinates).all():
            raise XYZFormatError("Coordinates contain NaN or infinity")
        if self.source_ordinal < 1:
            raise XYZFormatError("source_ordinal must be one-based")
        if self.energy_hartree is None:
            self.energy_hartree = parse_energy_hartree(self.comment)
        elif not math.isfinite(self.energy_hartree):
            raise XYZFormatError("energy_hartree must be finite or None")
        if not self.comment_indices:
            self.comment_indices = parse_comment_indices(self.comment)
        else:
            self.comment_indices = dict(self.comment_indices)
        if self.extra_columns and len(self.extra_columns) != len(self.symbols):
            raise XYZFormatError("extra_columns must have one entry per atom")
        self.extra_columns = tuple(tuple(x) for x in self.extra_columns)

    @property
    def atom_count(self) -> int:
        return len(self.symbols)

    @property
    def source_index(self) -> int:
        """Most specific comment ID; source_ordinal remains separately available."""
        for key in ["structure", "cluster", "frame"]:
            if key in self.comment_indices:
                return self.comment_indices[key]
        return self.source_ordinal

    def with_coordinates(self, coordinates: Any, *, comment: str | None = None) -> "XYZFrame":
        """Copy the frame without reordering atoms; a new comment is reparsed."""
        changed_comment = self.comment if comment is None else comment
        return XYZFrame(
            self.symbols, coordinates, changed_comment, self.source_ordinal,
            self.energy_hartree if comment is None else None,
            self.comment_indices if comment is None else {}, self.extra_columns,
        )


def iter_xyz(source: TextIO | Iterable[str]) -> Iterator[XYZFrame]:
    """Stream multi-frame XYZ from an opened text stream/iterable of lines."""
    iterator = iter(source)
    line_number = 0
    ordinal = 0
    while True:
        for raw in iterator:
            line_number += 1
            if raw.strip():
                break
        else:
            return
        header = raw.strip()
        if not re.fullmatch(r"\d+", header):
            raise XYZFormatError(f"Line {line_number}: expected atom count, got {header!r}")
        count = int(header)
        if count < 1:
            raise XYZFormatError(f"Line {line_number}: atom count must be positive")
        ordinal += 1
        try:
            comment = next(iterator).rstrip("\r\n")
            line_number += 1
        except StopIteration as exc:
            raise XYZFormatError(f"Frame {ordinal}: missing comment line") from exc
        symbols: list[str] = []
        coordinates: list[list[float]] = []
        extras: list[tuple[str, ...]] = []
        for atom_index in range(1, count + 1):
            try:
                raw_atom = next(iterator)
                line_number += 1
            except StopIteration as exc:
                raise XYZFormatError(f"Frame {ordinal}: truncated at atom {atom_index}/{count}") from exc
            tokens = raw_atom.split()
            if len(tokens) < 4:
                raise XYZFormatError(f"Line {line_number}: expected element and three coordinates")
            try:
                symbols.append(_symbol(tokens[0]))
                coordinates.append([_number(t) for t in tokens[1:4]])
            except (ValueError, OverflowError) as exc:
                raise XYZFormatError(f"Line {line_number}: {exc}") from exc
            extras.append(tuple(tokens[4:]))
        yield XYZFrame(tuple(symbols), np.array(coordinates), comment, ordinal, extra_columns=tuple(extras))


def parse_xyz(text: str) -> list[XYZFrame]:
    return list(iter_xyz(text.splitlines(keepends=True)))


def read_xyz(path: str | Path) -> list[XYZFrame]:
    with Path(path).open("r", encoding="utf-8-sig") as stream:
        return list(iter_xyz(stream))


def format_xyz(frames: Iterable[XYZFrame], *, precision: int = 10, include_extra_columns: bool = True) -> str:
    """Serialize frames, preserving their original comment text and atom order."""
    if not 1 <= precision <= 17:
        raise ValueError("precision must be between 1 and 17")
    lines: list[str] = []
    for frame in frames:
        lines.extend([str(frame.atom_count), frame.comment])
        for i, (symbol, xyz) in enumerate(zip(frame.symbols, frame.coordinates)):
            line = symbol + " " + " ".join(f"{value:.{precision}f}" for value in xyz)
            if include_extra_columns and frame.extra_columns and frame.extra_columns[i]:
                line += " " + " ".join(frame.extra_columns[i])
            lines.append(line)
    return "\n".join(lines) + ("\n" if lines else "")


def write_xyz(path: str | Path, frames: Iterable[XYZFrame], *, precision: int = 10, include_extra_columns: bool = True) -> None:
    Path(path).write_text(format_xyz(frames, precision=precision, include_extra_columns=include_extra_columns), encoding="utf-8", newline="\n")


@dataclass(frozen=True)
class GeometryThresholds:
    """Explicit, configurable geometry-screening thresholds, not an energy test.

    Each reference bond is bounded by both its original distance and the sum
    of covalent radii. Hydrogen-parent bonds have a tighter upper stretch
    limit. Nonbonded heavy contacts inside the estimated covalent range and
    a hydrogen becoming closer to a new covalent partner are rejected.
    Nonbonded pairs involving hydrogen also have a severe-overlap cutoff.
    """

    bond_min_reference_ratio: float = 0.70
    bond_max_reference_ratio: float = 1.35
    bond_min_covalent_ratio: float = 0.65
    bond_max_covalent_ratio: float = 1.45
    hydrogen_max_reference_ratio: float = 1.25
    bond_length_slack_A: float = 0.04
    absolute_min_bond_A: float = 0.50
    new_heavy_bond_covalent_ratio: float = 1.10
    proton_new_partner_covalent_ratio: float = 1.20
    proton_transfer_margin_A: float = 0.10
    stereocenter_min_abs_volume_A3: float = 0.10
    stereocenter_min_reference_volume_ratio: float = 0.05
    nonbonded_hydrogen_min_distance_A: float = 0.90

    def __post_init__(self) -> None:
        for key, value in asdict(self).items():
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid geometry threshold {key}={value}")
        if self.bond_min_reference_ratio >= self.bond_max_reference_ratio:
            raise ValueError("Reference lower bond ratio must be below its upper ratio")


@dataclass
class StructureReference:
    symbols: tuple[str, ...]
    coordinates: np.ndarray
    bonds: tuple[dict[str, Any], ...]
    stereocenters: tuple[dict[str, Any], ...]

    @classmethod
    def from_mapping(cls, source: Mapping[str, Any]) -> "StructureReference":
        atoms = sorted(source["atoms"], key=lambda a: int(a["original_id"]))
        ids = [int(a["original_id"]) for a in atoms]
        if ids != list(range(1, len(atoms) + 1)):
            raise ValueError("Reference original_id values must be unique and contiguous from 1")
        symbols = tuple(_symbol(a["element"]) for a in atoms)
        coords = np.array([a["coordinates_A"] for a in atoms], dtype=float)
        if coords.shape != (len(atoms), 3) or not np.isfinite(coords).all():
            raise ValueError("Invalid reference coordinates")
        bonds: list[dict[str, Any]] = []
        seen: set[tuple[int, int]] = set()
        for original in source["bonds"]:
            b = dict(original)
            a_id, b_id = int(b["a"]), int(b["b"])
            if not 1 <= a_id <= len(atoms) or not 1 <= b_id <= len(atoms) or a_id == b_id:
                raise ValueError("Reference bond has an invalid atom ID")
            key = tuple(sorted([a_id, b_id]))
            if key in seen:
                raise ValueError(f"Duplicate reference bond {key}")
            seen.add(key)
            distance = float(b.get("distance_A", np.linalg.norm(coords[a_id - 1] - coords[b_id - 1])))
            if not math.isfinite(distance) or distance <= 0:
                raise ValueError("Invalid reference bond distance")
            b.update(a=a_id, b=b_id, distance_A=distance)
            bonds.append(b)
        centers: list[dict[str, Any]] = []
        for original in source.get("stereocenters", []):
            center = dict(original)
            atom_id = int(center["center_original_id"])
            neighbors = list(map(int, center["ordered_neighbors"]))
            if not 1 <= atom_id <= len(atoms) or len(neighbors) != 4 or len(set(neighbors)) != 4:
                raise ValueError("Invalid stereocenter atom IDs")
            if atom_id in neighbors or any(not 1 <= i <= len(atoms) for i in neighbors):
                raise ValueError("Invalid stereocenter neighbor IDs")
            if any(tuple(sorted([atom_id, i])) not in seen for i in neighbors):
                raise ValueError("Stereocenter neighbors must be bonded to its center")
            reference_volume = signed_tetrahedral_volume(coords, neighbors)
            sign = int(center.get("sign", 1 if reference_volume > 0 else -1))
            if sign not in [-1, 1] or abs(reference_volume) < 1e-12 or sign * reference_volume <= 0:
                raise ValueError("Reference stereocenter sign disagrees with reference coordinates")
            center.update(center_original_id=atom_id, ordered_neighbors=neighbors, sign=sign,
                          signed_volume_A3=reference_volume)
            centers.append(center)
        return cls(symbols, coords.copy(), tuple(bonds), tuple(centers))


def load_structure_reference(source: str | Path | Mapping[str, Any] | StructureReference) -> StructureReference:
    if isinstance(source, StructureReference):
        return source
    if isinstance(source, Mapping):
        return StructureReference.from_mapping(source)
    import json
    return StructureReference.from_mapping(json.loads(Path(source).read_text(encoding="utf-8-sig")))


def signed_tetrahedral_volume(coordinates: Any, ordered_neighbor_ids: Iterable[int]) -> float:
    """Signed determinant in cubic angstroms, equal to six times the signed tetrahedral volume."""
    xyz = np.asarray(coordinates, dtype=float)
    ids = list(ordered_neighbor_ids)
    if len(ids) != 4 or len(set(ids)) != 4:
        raise ValueError("Exactly four distinct ordered neighbor IDs are required")
    if xyz.ndim != 2 or xyz.shape[1:] != (3,) or any(not 1 <= i <= len(xyz) for i in ids):
        raise ValueError("Coordinates and one-based neighbor IDs are inconsistent")
    points = xyz[np.array(ids, dtype=int) - 1]
    return float(np.linalg.det(np.array([points[i] - points[3] for i in range(3)])))


def validate_coordinates(
    coordinates: Any,
    reference: str | Path | Mapping[str, Any] | StructureReference,
    *,
    symbols: Iterable[str] | None = None,
    thresholds: GeometryThresholds | None = None,
) -> dict[str, Any]:
    """Screen fixed-index coordinates against bonds and original stereo signs.

    Returns a JSON-serializable report; it never reorders or repairs geometry.
    A failed screen is a reason to inspect/reject a candidate, not a method of
    automatically changing bonds, protonation, or stereochemistry.
    """
    ref = load_structure_reference(reference)
    cfg = thresholds or GeometryThresholds()
    xyz = np.asarray(coordinates, dtype=float)
    supplied_symbols = ref.symbols if symbols is None else tuple(_symbol(str(s)) for s in symbols)
    errors: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []
    report: dict[str, Any] = {
        "valid": False, "errors": errors, "warnings": warnings,
        "thresholds": asdict(cfg), "reference_atom_count": len(ref.symbols),
        "element_sequence_ok": supplied_symbols == ref.symbols,
        "fixed_original_index_mapping_assumed": True,
        "bond_checks": [], "stereocenter_checks": [],
    }
    if xyz.shape != (len(ref.symbols), 3):
        errors.append({"type": "atom_count_or_coordinate_shape", "shape": list(xyz.shape)})
    if not np.isfinite(xyz).all():
        errors.append({"type": "nonfinite_coordinates"})
    if supplied_symbols != ref.symbols:
        errors.append({"type": "element_order_mismatch", "mismatches": [
            {"original_id": i + 1, "expected": expected, "observed": observed}
            for i, (expected, observed) in enumerate(zip(ref.symbols, supplied_symbols)) if expected != observed
        ], "observed_atom_count": len(supplied_symbols)})
    if errors:
        return report
    bonded = {tuple(sorted([b["a"], b["b"]])) for b in ref.bonds}
    neighbors: dict[int, list[int]] = {i: [] for i in range(1, len(ref.symbols) + 1)}
    unknown_radii: set[str] = set()
    for bond in ref.bonds:
        a, b = bond["a"], bond["b"]
        neighbors[a].append(b); neighbors[b].append(a)
        sa, sb = ref.symbols[a - 1], ref.symbols[b - 1]
        reference_length = bond["distance_A"]
        if sa in COVALENT_RADII_A and sb in COVALENT_RADII_A:
            radius_sum = COVALENT_RADII_A[sa] + COVALENT_RADII_A[sb]
        else:
            radius_sum = reference_length
            unknown_radii.update(s for s in [sa, sb] if s not in COVALENT_RADII_A)
        maximum_reference_ratio = cfg.hydrogen_max_reference_ratio if "H" in [sa, sb] else cfg.bond_max_reference_ratio
        lower = max(cfg.absolute_min_bond_A,
                    cfg.bond_min_reference_ratio * reference_length - cfg.bond_length_slack_A,
                    cfg.bond_min_covalent_ratio * radius_sum - cfg.bond_length_slack_A)
        upper = min(maximum_reference_ratio * reference_length,
                    cfg.bond_max_covalent_ratio * radius_sum) + cfg.bond_length_slack_A
        length = float(np.linalg.norm(xyz[a - 1] - xyz[b - 1]))
        entry = {"a": a, "b": b, "elements": [sa, sb], "distance_A": length,
                 "reference_distance_A": reference_length, "minimum_A": lower, "maximum_A": upper,
                 "passed": lower <= length <= upper}
        report["bond_checks"].append(entry)
        if not entry["passed"]:
            errors.append({"type": "reference_bond_length", **entry})
    if unknown_radii:
        warnings.append({"type": "covalent_radius_fallback", "elements": sorted(unknown_radii)})

    for h, symbol in enumerate(ref.symbols, start=1):
        if symbol != "H":
            continue
        distances = np.linalg.norm(xyz - xyz[h - 1], axis=1)
        for index in np.flatnonzero(distances < cfg.nonbonded_hydrogen_min_distance_A):
            b = int(index) + 1
            if b == h or b in neighbors[h] or (ref.symbols[index] == "H" and b < h):
                continue
            errors.append({"type": "nonbonded_close_contact", "a": h, "b": b,
                           "elements": ["H", ref.symbols[index]], "distance_A": float(distances[index]),
                           "minimum_A": cfg.nonbonded_hydrogen_min_distance_A})

    # Inspect nonbonded heavy atoms separately from hydrogen bonds. A short
    # O...H contact by itself is not called a new bond: proton transfer also
    # requires it to become nearer than the original covalent H parent.
    heavy_ids = [i + 1 for i, s in enumerate(ref.symbols) if s != "H"]
    for offset, a in enumerate(heavy_ids):
        for b in heavy_ids[offset + 1:]:
            if tuple(sorted([a, b])) in bonded:
                continue
            sa, sb = ref.symbols[a - 1], ref.symbols[b - 1]
            if sa not in COVALENT_RADII_A or sb not in COVALENT_RADII_A:
                continue
            limit = cfg.new_heavy_bond_covalent_ratio * (COVALENT_RADII_A[sa] + COVALENT_RADII_A[sb])
            length = float(np.linalg.norm(xyz[a - 1] - xyz[b - 1]))
            if length < limit:
                errors.append({"type": "new_heavy_covalent_contact", "a": a, "b": b,
                               "distance_A": length, "covalent_contact_limit_A": limit})
    for h, symbol in enumerate(ref.symbols, start=1):
        if symbol != "H" or len(neighbors[h]) != 1:
            continue
        parent = neighbors[h][0]
        parent_length = float(np.linalg.norm(xyz[h - 1] - xyz[parent - 1]))
        for candidate in heavy_ids:
            if candidate == parent:
                continue
            cs = ref.symbols[candidate - 1]
            if cs not in COVALENT_RADII_A:
                continue
            length = float(np.linalg.norm(xyz[h - 1] - xyz[candidate - 1]))
            limit = cfg.proton_new_partner_covalent_ratio * (COVALENT_RADII_A["H"] + COVALENT_RADII_A[cs])
            if length < limit and length + cfg.proton_transfer_margin_A < parent_length:
                errors.append({"type": "possible_proton_transfer", "hydrogen": h,
                               "original_parent": parent, "new_partner": candidate,
                               "original_parent_distance_A": parent_length,
                               "new_partner_distance_A": length, "new_covalent_limit_A": limit})

    for center in ref.stereocenters:
        volume = signed_tetrahedral_volume(xyz, center["ordered_neighbors"])
        minimum_volume = max(cfg.stereocenter_min_abs_volume_A3,
                             cfg.stereocenter_min_reference_volume_ratio * abs(center["signed_volume_A3"]))
        expected_sign = center["sign"]
        actual_sign = 1 if volume > 0 else (-1 if volume < 0 else 0)
        entry = {"center_original_id": center["center_original_id"],
                 "ordered_neighbors": list(center["ordered_neighbors"]),
                 "expected_sign": expected_sign, "observed_sign": actual_sign,
                 "signed_volume_A3": volume, "minimum_abs_volume_A3": minimum_volume,
                 "passed": actual_sign == expected_sign and abs(volume) >= minimum_volume}
        report["stereocenter_checks"].append(entry)
        if actual_sign != expected_sign:
            errors.append({"type": "stereo_inversion", **entry})
        elif abs(volume) < minimum_volume:
            errors.append({"type": "stereo_near_planar", **entry})
    report["valid"] = not errors
    return report


def validate_frame(frame: XYZFrame, reference: Any, *, thresholds: GeometryThresholds | None = None) -> dict[str, Any]:
    result = validate_coordinates(frame.coordinates, reference, symbols=frame.symbols, thresholds=thresholds)
    result.update(source_ordinal=frame.source_ordinal, source_index=frame.source_index,
                  comment=frame.comment, energy_hartree=frame.energy_hartree,
                  comment_indices=dict(frame.comment_indices))
    return result


# Short aliases used by the phase scripts. Detailed error dictionaries remain
# available under errors; reasons is a compact list suitable for CSV/JSON logs.
energy_from_comment = parse_energy_hartree


def validate(frame: XYZFrame, structure: Any, *, thresholds: GeometryThresholds | None = None) -> dict[str, Any]:
    result = validate_frame(frame, structure, thresholds=thresholds)
    result["reasons"] = [error["type"] for error in result["errors"]]
    return result


def kabsch_rmsd(
    coordinates_a: Any,
    coordinates_b: Any,
    *,
    symbols: Iterable[str] | None = None,
    heavy_only: bool = False,
    include_indices: Iterable[int] | None = None,
    exclude_indices: Iterable[int] = (),
    return_transform: bool = False,
) -> float | tuple[float, dict[str, Any]]:
    """Fixed-correspondence unweighted RMSD using ONLY proper rotations.

    Index arguments are one-based and refer to original atom IDs. No atomic
    permutation is attempted. heavy_only excludes H; exclude_indices can, for
    example, omit only H58/59/60/61/62/63 while retaining the OH atoms. RMSD is
    auxiliary evidence and never automatically merges OH rotamers.
    """
    a = np.asarray(coordinates_a, dtype=float)
    b = np.asarray(coordinates_b, dtype=float)
    if a.ndim != 2 or a.shape[1:] != (3,) or b.shape != a.shape or not len(a):
        raise ValueError("Both coordinate arrays must have the same nonempty (N,3) shape")
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Coordinates must be finite")
    selected = list(range(1, len(a) + 1)) if include_indices is None else list(map(int, include_indices))
    excluded = set(map(int, exclude_indices))
    if len(selected) != len(set(selected)) or any(not 1 <= i <= len(a) for i in selected + list(excluded)):
        raise ValueError("Atom selection must contain valid, nonduplicate one-based indices")
    labels = None if symbols is None else tuple(_symbol(str(s)) for s in symbols)
    if labels is not None and len(labels) != len(a):
        raise ValueError("symbols must have one entry per coordinate")
    if heavy_only and labels is None:
        raise ValueError("symbols are required when heavy_only=True")
    selected = [i for i in selected if i not in excluded and (not heavy_only or labels[i - 1] != "H")]
    if not selected:
        raise ValueError("Atom selection is empty")
    ids = np.array(selected, dtype=int) - 1
    subset_a, subset_b = a[ids], b[ids]
    centroid_a, centroid_b = subset_a.mean(axis=0), subset_b.mean(axis=0)
    centered_a, centered_b = subset_a - centroid_a, subset_b - centroid_b
    u, singular_values, vt = np.linalg.svd(centered_a.T @ centered_b)
    correction = np.eye(3)
    if np.linalg.det(u @ vt) < 0:
        correction[2, 2] = -1.0
    rotation = u @ correction @ vt
    determinant = float(np.linalg.det(rotation))
    if determinant < 0.999999:
        raise ArithmeticError("Kabsch rotation must have determinant +1")
    residual = centered_a @ rotation - centered_b
    rmsd = float(np.sqrt(np.sum(residual * residual) / len(selected)))
    if not return_transform:
        return rmsd
    translation = centroid_b - centroid_a @ rotation
    return rmsd, {"rotation": rotation.tolist(), "translation": translation.tolist(),
                  "rotation_determinant": determinant, "original_atom_ids": selected,
                  "singular_values": singular_values.tolist()}


def mapped_atom_rmsd(frame_a: XYZFrame, frame_b: XYZFrame, *, heavy_only: bool = False,
                     include_indices: Iterable[int] | None = None, exclude_indices: Iterable[int] = ()) -> float:
    if frame_a.symbols != frame_b.symbols:
        raise ValueError("Frame element sequences differ; fixed atom correspondence is unavailable")
    return float(kabsch_rmsd(frame_a.coordinates, frame_b.coordinates, symbols=frame_a.symbols,
                            heavy_only=heavy_only, include_indices=include_indices,
                            exclude_indices=exclude_indices))


def heavy_atom_rmsd(frame_a: XYZFrame, frame_b: XYZFrame, *, exclude_indices: Iterable[int] = ()) -> float:
    return mapped_atom_rmsd(frame_a, frame_b, heavy_only=True, exclude_indices=exclude_indices)
