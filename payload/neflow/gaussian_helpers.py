"""Parse Gaussian output into JSON-serializable records.

Native Gaussian text is authoritative for SCF
energies, frequencies, normal/error termination, and isotropic shieldings.
If native orientation tables are absent, parse_gaussian may use cclib only as
a coordinate/atom-order fallback; cclib cannot override failure detection.

The final accepted SCF energy is None on failure/incomplete termination. Raw
observed data remain available for diagnosis with explicit validity flags.
All atom IDs and line numbers are one-based. Coordinate arrays are lists in
angstrom, energy is Hartree, frequencies are cm^-1, and shieldings are ppm.
"""

from pathlib import Path
from typing import Any
import math
import re


class GaussianParseError(ValueError):
    """A requested parsed quantity cannot be interpreted safely."""



_FLOAT = r"[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[EeDd][+-]?\d+)?"
_ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
_SCF = re.compile(
    rf"^\s*SCF Done:\s+E\((?P<method>[^)]+)\)\s*=\s*(?P<energy>{_FLOAT})\s+A\.?U\.?",
    re.IGNORECASE,
)
_NORMAL = re.compile(r"^\s*Normal termination of Gaussian\b", re.IGNORECASE)
_ERROR = re.compile(
    r"^\s*(?:Error termination\b|Convergence failure\s*--\s*run terminated\b|"
    r"Erroneous write\b|No space left on device\b|Disk quota exceeded\b)", re.IGNORECASE,
)
_JOB_START = re.compile(
    r"^\s*(?:Entering Gaussian System\b|Link1:\s*Proceeding to internal job step number\b|--Link1--\s*$)",
    re.IGNORECASE,
)
_ORIENTATION = re.compile(r"^\s*(?P<kind>Standard|Input) orientation:\s*$", re.IGNORECASE)
_COORDINATE = re.compile(
    rf"^\s*(?P<id>\d+)\s+(?P<atomic_number>\d+)\s+(?P<atomic_type>-?\d+)\s+"
    rf"(?P<x>{_FLOAT})\s+(?P<y>{_FLOAT})\s+(?P<z>{_FLOAT})\s*$"
)
_DASH = re.compile(r"^\s*-{5,}\s*$")
_NATOMS = re.compile(r"\bNAtoms\s*=\s*(\d+)\b")
_CHARGE_MULTIPLICITY = re.compile(r"\bCharge\s*=\s*(?P<charge>[+-]?\d+)\s+Multiplicity\s*=\s*(?P<multiplicity>\d+)\b", re.IGNORECASE)
_FREQUENCY = re.compile(r"^\s*Frequencies\s+--\s*(?P<values>.*?)\s*$", re.IGNORECASE)
_HARMONIC_HEADER = re.compile(r"^\s*Harmonic frequencies\b", re.IGNORECASE)
_NMR_HEADER = re.compile(r"\bmagnetic shielding tensor\s*\(ppm\)", re.IGNORECASE)
_ISOTROPIC = re.compile(
    rf"^\s*(?P<id>\d+)\s+(?P<element>[A-Za-z]{{1,3}})\s+Isotropic\s*=\s*"
    rf"(?P<isotropic>{_FLOAT})(?![\w.])(?:\s+Anisotropy\s*=\s*(?P<anisotropy>{_FLOAT})(?![\w.]))?",
    re.IGNORECASE,
)
_TIMING = re.compile(
    rf"^\s*(?P<kind>Job cpu time|Elapsed time):\s*(?P<days>\d+)\s+days?\s+"
    rf"(?P<hours>\d+)\s+hours?\s+(?P<minutes>\d+)\s+minutes?\s+"
    rf"(?P<seconds>{_FLOAT})\s+seconds?\.?", re.IGNORECASE,
)


def _float(token: str) -> float:
    value = float(token.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise GaussianParseError(f"Nonfinite Gaussian number: {token!r}")
    return value


def _symbol(atomic_number: int) -> str:
    if not 0 <= atomic_number < len(_ELEMENTS):
        raise GaussianParseError(f"Unsupported atomic number {atomic_number}")
    return _ELEMENTS[atomic_number]


def _orientation_tables(lines: list[str]) -> tuple[list[dict[str, Any]], list[str]]:
    tables: list[dict[str, Any]] = []
    warnings: list[str] = []
    for index, line in enumerate(lines):
        header = _ORIENTATION.match(line)
        if not header:
            continue
        cursor = index + 1
        separators = 0
        while cursor < len(lines) and cursor <= index + 12:
            if _DASH.match(lines[cursor]):
                separators += 1
                if separators == 2:
                    cursor += 1
                    break
            cursor += 1
        if separators != 2:
            warnings.append(f"Incomplete orientation header at line {index + 1}")
            continue
        rows: list[dict[str, Any]] = []
        complete = False
        while cursor < len(lines):
            if _DASH.match(lines[cursor]):
                complete = bool(rows)
                break
            match = _COORDINATE.fullmatch(lines[cursor])
            if not match:
                break
            number = int(match.group("atomic_number"))
            rows.append({"atom_id": int(match.group("id")), "atomic_number": number,
                         "element": _symbol(number),
                         "coordinates_A": [_float(match.group(axis)) for axis in ["x", "y", "z"]]})
            cursor += 1
        if not complete or [r["atom_id"] for r in rows] != list(range(1, len(rows) + 1)):
            warnings.append(f"Incomplete/noncontiguous orientation table at line {index + 1}")
            continue
        tables.append({"kind": header.group("kind").lower(), "line_number": index + 1,
                       "end_line_number": cursor + 1, "rows": rows})
    return tables, warnings


def _archive_line_mask(lines: list[str]) -> tuple[set[int], list[dict[str, Any]]]:
    """Locate archive text without hiding a later native job in corrupt input."""
    masked: set[int] = set()
    errors: list[dict[str, Any]] = []
    start = None
    archive_tail = ""
    for index, line in enumerate(lines):
        archive_start = bool(re.match(r"^\s*\d+\\\d+\\GINC", line, re.IGNORECASE))
        boundary = ("normal termination" if _NORMAL.match(line) else
                    "new Gaussian job" if _JOB_START.match(line) else
                    "another archive" if archive_start else None)
        if start is not None and boundary:
            errors.append({"line_number": start, "boundary_line_number": index + 1,
                           "message": f"Unterminated Gaussian archive at line {start} before {boundary} at line {index + 1}"})
            start = None
            archive_tail = ""
        if archive_start:
            start = index + 1
        if start is None:
            continue
        masked.add(index)
        archive_tail = (archive_tail + line.strip())[-3:]
        if archive_tail.endswith("\\\\@") or "The archive entry for this job was punched" in line:
            start = None
            archive_tail = ""
    if start is not None:
        errors.append({"line_number": start, "boundary_line_number": len(lines) + 1,
                       "message": f"Unterminated Gaussian archive at line {start} before end of log"})
    return masked, errors


def _route_sections(lines: list[str], *, archive_lines: set[int] | None = None) -> list[dict[str, Any]]:
    sections: list[dict[str, Any]] = []
    if archive_lines is None:
        archive_lines, _ = _archive_line_mask(lines)
    for index, line in enumerate(lines):
        # Gaussian's archive repeats the route between backslash-delimited
        # fields. Line wrapping may place that repeat at column one, so a
        # leading '#' alone does not identify a new native Gaussian job.
        if index in archive_lines:
            continue
        if not re.match(r"^\s*#", line):
            continue
        # In a Gaussian log the route card is bounded by a dashed separator.
        # Restrict continuations to a short bounded block to avoid swallowing
        # the molecular title after a truncated/malformed card.
        parts = [line.strip()]
        cursor = index + 1
        closed = False
        while cursor < len(lines) and cursor <= index + 40:
            current = lines[cursor]
            if _DASH.match(current):
                closed = True
                break
            if not current.strip():
                break
            if not current[:1].isspace():
                break
            parts.append(current.strip())
            cursor += 1
        previous = index - 1
        while previous >= 0 and not lines[previous].strip():
            previous -= 1
        opened = previous >= 0 and bool(_DASH.match(lines[previous]))
        after_start = previous >= 0 and bool(_JOB_START.match(lines[previous]))
        # Retain a truncated real echo (opening separator or explicit job
        # start) as a boundary. An older normal footer must never validate it.
        # The closing separator also supports native abbreviated/legacy echoes
        # which do not include an opening separator in the captured log.
        if not (closed or opened or after_start):
            continue
        sections.append({"line_number": index + 1, "route": " ".join(parts)})
    return sections


def parse_gaussian_text(text: str, *, source_name: str = "<text>") -> dict[str, Any]:
    """Parse text without file I/O or a cclib fallback (useful for unit checks).

    The final route card / explicit Link1 or new Gaussian start determines the
    final job boundary. The success flag additionally requires no fatal error
    anywhere in the log and no calculation output after the final normal footer.
    Thus an earlier normal footer cannot validate a later failed/truncated run.
    """
    lines = text.splitlines()
    normal = [{"line_number": i + 1, "message": line.strip()}
              for i, line in enumerate(lines) if _NORMAL.match(line)]
    errors: list[dict[str, Any]] = []
    for i, line in enumerate(lines):
        if _ERROR.match(line):
            errors.append({"line_number": i + 1, "message": line.strip(),
                           "preceding_lines": [s.rstrip() for s in lines[max(0, i - 3):i]]})
    archive_lines, archive_errors = _archive_line_mask(lines)
    routes = _route_sections(lines, archive_lines=archive_lines)
    explicit_starts = [i + 1 for i, line in enumerate(lines) if i not in archive_lines and _JOB_START.match(line)]
    final_start = max([1, *explicit_starts, *[r["line_number"] for r in routes]])
    tables, warnings = _orientation_tables(lines)
    warnings.extend(error["message"] for error in archive_errors)
    scf: list[dict[str, Any]] = []
    declared_atom_counts: list[dict[str, int]] = []
    charge_multiplicity: list[dict[str, int]] = []
    timing: list[dict[str, Any]] = []
    progress_lines = [t["line_number"] for t in tables]
    frequency_sets: list[dict[str, Any]] = []
    current_frequencies: dict[str, Any] | None = None
    nmr_blocks: list[dict[str, Any]] = []
    current_nmr: dict[str, Any] | None = None

    for i, line in enumerate(lines):
        number = i + 1
        match = _SCF.match(line)
        if match:
            scf.append({"line_number": number, "method": match.group("method"),
                        "energy_hartree": _float(match.group("energy"))})
            progress_lines.append(number)
        count = _NATOMS.search(line)
        if count:
            declared_atom_counts.append({"line_number": number, "atom_count": int(count.group(1))})
        electronic = _CHARGE_MULTIPLICITY.search(line)
        if electronic:
            charge_multiplicity.append({"line_number": number, "charge": int(electronic.group("charge")),
                                        "multiplicity": int(electronic.group("multiplicity"))})
        if _HARMONIC_HEADER.match(line):
            current_frequencies = {"line_number": number, "frequencies_cm1": [], "row_line_numbers": []}
            frequency_sets.append(current_frequencies)
        match = _FREQUENCY.match(line)
        if match:
            if current_frequencies is None:
                current_frequencies = {"line_number": number, "frequencies_cm1": [], "row_line_numbers": []}
                frequency_sets.append(current_frequencies)
            # A new final job cannot inherit a frequency group from an older job.
            if current_frequencies["line_number"] < final_start <= number:
                current_frequencies = {"line_number": number, "frequencies_cm1": [], "row_line_numbers": []}
                frequency_sets.append(current_frequencies)
            tokens = match.group("values").split()
            if not tokens or any(not re.fullmatch(_FLOAT, token) for token in tokens):
                warnings.append(f"Unparseable frequency values at line {number}: {match.group('values')!r}")
            else:
                current_frequencies["frequencies_cm1"].extend(_float(token) for token in tokens)
                current_frequencies["row_line_numbers"].append(number)
            progress_lines.append(number)
        if _NMR_HEADER.search(line):
            current_nmr = {"line_number": number, "header": line.strip(), "rows": []}
            nmr_blocks.append(current_nmr)
        match = _ISOTROPIC.match(line)
        if match:
            atom_id = int(match.group("id"))
            if current_nmr is None or (current_nmr["rows"] and atom_id <= current_nmr["rows"][-1]["atom_id"]):
                current_nmr = {"line_number": number, "header": "", "rows": []}
                nmr_blocks.append(current_nmr)
            if current_nmr["line_number"] < final_start <= number:
                current_nmr = {"line_number": number, "header": "", "rows": []}
                nmr_blocks.append(current_nmr)
            label = match.group("element")
            label = label[:1].upper() + label[1:].lower()
            anisotropy = match.group("anisotropy")
            current_nmr["rows"].append({"atom_id": atom_id, "element": label,
                                        "isotropic_ppm": _float(match.group("isotropic")),
                                        "anisotropy_ppm": _float(anisotropy) if anisotropy else None,
                                        "line_number": number})
            progress_lines.append(number)
        match = _TIMING.match(line)
        if match:
            seconds = (int(match.group("days")) * 86400 + int(match.group("hours")) * 3600
                       + int(match.group("minutes")) * 60 + _float(match.group("seconds")))
            timing.append({"line_number": number, "kind": "cpu" if match.group("kind").lower().startswith("job") else "elapsed",
                           "seconds": float(seconds), "raw": line.strip()})

    final_normal = [n for n in normal if n["line_number"] >= final_start]
    final_errors = [e for e in errors if e["line_number"] >= final_start]
    last_normal_line = normal[-1]["line_number"] if normal else None
    last_progress_line = max(progress_lines, default=0)
    final_job_success = bool(final_normal) and not final_errors and final_normal[-1]["line_number"] >= last_progress_line
    success = final_job_success and not errors and not archive_errors
    final_scf = [s for s in scf if s["line_number"] >= final_start]
    final_tables = [t for t in tables if t["line_number"] >= final_start]
    chosen_table = final_tables[-1] if final_tables else (tables[-1] if tables else None)
    atoms = chosen_table["rows"] if chosen_table else []
    final_frequencies = [f for f in frequency_sets if f["line_number"] >= final_start and f["frequencies_cm1"]]
    frequencies = list(final_frequencies[-1]["frequencies_cm1"]) if final_frequencies else []
    final_nmr = [n for n in nmr_blocks if n["line_number"] >= final_start and n["rows"]]
    nmr_rows = [dict(r) for r in final_nmr[-1]["rows"]] if final_nmr else []
    final_declared = [n for n in declared_atom_counts if n["line_number"] >= final_start]
    declared_count = final_declared[-1]["atom_count"] if final_declared else (declared_atom_counts[-1]["atom_count"] if declared_atom_counts else None)
    final_electronic = [entry for entry in charge_multiplicity if entry["line_number"] >= final_start]
    electronic = final_electronic[-1] if final_electronic else (charge_multiplicity[-1] if charge_multiplicity else {})
    atom_count = len(atoms) if atoms else declared_count
    geometry_belongs_to_final = bool(chosen_table) and chosen_table["line_number"] >= final_start
    geometry_consistent = bool(atoms) and (declared_count is None or len(atoms) == declared_count)
    if atoms and declared_count is not None and len(atoms) != declared_count:
        warnings.append(f"Final complete orientation has {len(atoms)} rows but NAtoms reports {declared_count}")
    nmr_ids = [r["atom_id"] for r in nmr_rows]
    nmr_complete = bool(nmr_rows) and atom_count is not None and nmr_ids == list(range(1, atom_count + 1))
    nmr_element_order_ok: bool | None = None
    if atoms and nmr_rows:
        nmr_element_order_ok = all(1 <= row["atom_id"] <= len(atoms)
                                  and row["element"] == atoms[row["atom_id"] - 1]["element"] for row in nmr_rows)
        if not nmr_element_order_ok:
            warnings.append("NMR atom labels do not match the final orientation atom order")
    negative = [value for value in frequencies if value < 0.0]
    if success:
        status = "normal"
    elif errors or archive_errors:
        status = "error"
    else:
        status = "incomplete"
    final_timing = [t for t in timing if t["line_number"] >= final_start]
    final_cpu = [t["seconds"] for t in final_timing if t["kind"] == "cpu"]
    final_elapsed = [t["seconds"] for t in final_timing if t["kind"] == "elapsed"]

    return {
        "source": source_name, "line_count": len(lines), "success": bool(success),
        "status": status, "final_job_success": bool(final_job_success),
        "final_job_start_line": final_start,
        "normal_termination_count": len(normal),
        "error_termination_count": sum(bool(re.match(r"^\s*Error termination\b", e["message"], re.I)) for e in errors),
        "normal_terminations": normal, "errors": errors, "parse_warnings": warnings,
        "archive_structure_errors": archive_errors,
        "last_normal_termination_line": last_normal_line,
        "normal_termination_is_after_last_calculation_output": bool(normal and normal[-1]["line_number"] >= last_progress_line),
        "route": routes[-1]["route"] if routes else None, "routes": routes,
        "atom_count": atom_count, "declared_atom_count": declared_count,
        "charge": electronic.get("charge"), "multiplicity": electronic.get("multiplicity"),
        "atom_ids": [r["atom_id"] for r in atoms],
        "elements": [r["element"] for r in atoms],
        "atomic_numbers": [r["atomic_number"] for r in atoms],
        "final_coordinates_A": [list(r["coordinates_A"]) for r in atoms],
        "coordinate_source": chosen_table["kind"] + " orientation" if chosen_table else None,
        "coordinate_line_number": chosen_table["line_number"] if chosen_table else None,
        "coordinates_belong_to_final_job": geometry_belongs_to_final,
        "coordinates_complete": geometry_consistent,
        "coordinates_usable_as_completed_result": bool(success and geometry_belongs_to_final and geometry_consistent),
        "final_scf_energy_hartree": final_scf[-1]["energy_hartree"] if success and final_scf else None,
        "last_observed_scf_energy_hartree": scf[-1]["energy_hartree"] if scf else None,
        "last_observed_scf_method": scf[-1]["method"] if scf else None,
        "scf_records": scf,
        "frequencies_cm1": frequencies, "frequency_count": len(frequencies),
        "imaginary_frequencies_cm1": negative, "imaginary_frequency_count": len(negative),
        "minimum_frequency_cm1": min(frequencies) if frequencies else None,
        "frequency_sets": frequency_sets,
        "frequencies_usable_as_completed_result": bool(success and frequencies),
        "nmr_isotropic_rows": nmr_rows, "nmr_isotropic_count": len(nmr_rows),
        "nmr_complete_for_all_atoms": nmr_complete,
        "nmr_element_order_ok": nmr_element_order_ok,
        "nmr_usable_as_completed_result": bool(success and nmr_complete and nmr_element_order_ok is not False),
        "nmr_blocks": nmr_blocks,
        "cpu_time_seconds": final_cpu[-1] if final_cpu else None,
        "elapsed_time_seconds": final_elapsed[-1] if final_elapsed else None,
        "cpu_time_seconds_total": sum(t["seconds"] for t in timing if t["kind"] == "cpu") if any(t["kind"] == "cpu" for t in timing) else None,
        "elapsed_time_seconds_total": sum(t["seconds"] for t in timing if t["kind"] == "elapsed") if any(t["kind"] == "elapsed" for t in timing) else None,
        "timing_records": timing,
    }


def parse_gaussian(path: str | Path, *, cclib_fallback: bool = True) -> dict[str, Any]:
    """Read one Gaussian log and return only JSON-serializable Python values."""
    location = Path(path)
    text = location.read_text(encoding="utf-8", errors="replace")
    result = parse_gaussian_text(text, source_name=str(location))
    result["file_bytes"] = location.stat().st_size
    if not result["final_coordinates_A"] and cclib_fallback:
        try:
            from cclib.io import ccread
            data = ccread(str(location), loglevel=40)
            if data is None or not hasattr(data, "atomcoords") or not hasattr(data, "atomnos"):
                raise GaussianParseError("cclib did not provide atomcoords and atomnos")
            coordinates = data.atomcoords[-1].tolist()
            numbers = [int(v) for v in data.atomnos]
            if len(coordinates) != len(numbers) or any(len(row) != 3 for row in coordinates):
                raise GaussianParseError("cclib coordinate and element counts disagree")
            if any(not math.isfinite(float(value)) for row in coordinates for value in row):
                raise GaussianParseError("cclib coordinates contain nonfinite values")
            result.update(atom_count=len(numbers), atom_ids=list(range(1, len(numbers) + 1)),
                          elements=[_symbol(z) for z in numbers], atomic_numbers=numbers,
                          final_coordinates_A=[[float(v) for v in row] for row in coordinates],
                          coordinate_source="cclib fallback", coordinate_line_number=None)
            # cclib's merged model cannot reliably prove which concatenated
            # job supplied geometry. Only a single-route log is accepted here.
            single_job = len(result["routes"]) <= 1 and len(result["normal_terminations"]) <= 1
            count_ok = result["declared_atom_count"] in [None, len(numbers)]
            result["coordinates_belong_to_final_job"] = single_job
            result["coordinates_complete"] = count_ok
            result["coordinates_usable_as_completed_result"] = bool(result["success"] and single_job and count_ok)
            if result["nmr_isotropic_rows"]:
                labels_ok = all(1 <= row["atom_id"] <= len(numbers)
                                and row["element"] == result["elements"][row["atom_id"] - 1]
                                for row in result["nmr_isotropic_rows"])
                result["nmr_element_order_ok"] = labels_ok
                result["nmr_complete_for_all_atoms"] = [r["atom_id"] for r in result["nmr_isotropic_rows"]] == list(range(1, len(numbers) + 1))
                result["nmr_usable_as_completed_result"] = bool(result["success"] and labels_ok and result["nmr_complete_for_all_atoms"])
        except Exception as exc:
            result["parse_warnings"].append("cclib coordinate fallback unavailable: " + type(exc).__name__ + ": " + str(exc))
    return result



if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path)
    options = parser.parse_args()
    if options.path:
        print(json.dumps(parse_gaussian(options.path), ensure_ascii=False, indent=2, allow_nan=False))
    else:
        parser.print_help()
