#!/usr/bin/env python3
"""Convert TBKOSTER NRL Slater-Koster parameter files to hierarchical JSON.

The raw format is documented by ``element_tb%read_file_nrl`` in
``src/element_tb.f90``.  The first seven lines carry metadata (several of
which the Fortran reader currently skips); the rest is a flat ``p(1:97)``
array:

    1        lambda
    2:16     a, b1, b2, b3, b4 for s, p, d
    17       unused
    18:57    hopping integrals, 10 bonds x (e, f, fbar, g)
    58:97    overlap integrals, same layout

Bond order: ss_sigma, sp_sigma, pp_sigma, pp_pi, sd_sigma, pd_sigma,
pd_pi, dd_sigma, dd_pi, dd_delta.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

N_PARAMETERS = 97
BONDS = (
    "ss_sigma",
    "sp_sigma",
    "pp_sigma",
    "pp_pi",
    "sd_sigma",
    "pd_sigma",
    "pd_pi",
    "dd_sigma",
    "dd_pi",
    "dd_delta",
)
NRL_NAMES = {
    "NN00000": "old",
    "NN00001": "new",
    "NN00002": "cyr",
    "power": "pow",
}
SKIP_SUFFIXES = {".py", ".json", ".md"}


def to_float(token: str) -> float:
    """Parse a Fortran-style real (``D`` exponents included)."""
    return float(token.replace("D", "E").replace("d", "e"))


def first_token(line: str) -> str:
    parts = line.split()
    return parts[0] if parts else ""


def parse_header(lines: list[str]) -> dict:
    header: dict = {}

    match = re.match(r"\s*(\S+)\s*\((.*)\)\s*$", lines[0]) if lines else None
    code = match.group(1) if match else first_token(lines[0]) if lines else ""
    description = match.group(2).strip() if match else ""
    nrl_type = "power" if code == "power" else "nrl"
    header["nrl"] = {
        "type": nrl_type,
        "code": code,
        "description": description,
        "name": NRL_NAMES.get(code),
    }

    element: dict = {
        "name": None,
        "symbol": None,
        "mass": None,
        "n_orbitals": None,
        "valence_occupancy": None,
    }
    if len(lines) > 1:
        match = re.match(r"\s*(.*?)\s*\((.*)\)\s*$", lines[1])
        if match:
            element["name"] = match.group(1).strip()
            element["symbol"] = match.group(2).strip()
        else:
            element["name"] = lines[1].strip()

    if len(lines) > 2:
        try:
            header["declared_n_atom_types"] = int(first_token(lines[2]))
        except ValueError:
            header["declared_n_atom_types"] = None

    cutoff: dict = {"r_0": None, "r_c": None, "r_l": None}
    if len(lines) > 3:
        tokens = lines[3].split()
        try:
            cutoff["r_0"], cutoff["r_c"], cutoff["r_l"] = (
                to_float(t) for t in tokens[:3]
            )
        except (ValueError, IndexError):
            cutoff["raw"] = lines[3].strip()
    if None not in cutoff.values():
        cutoff["identity"] = "r_c = r_0 + 5*r_l"
    header["cutoff"] = cutoff

    if len(lines) > 4:
        try:
            element["n_orbitals"] = int(first_token(lines[4]))
        except ValueError:
            element["n_orbitals"] = None
    if len(lines) > 5:
        try:
            element["mass"] = to_float(first_token(lines[5]))
        except ValueError:
            element["mass"] = None
    if len(lines) > 6:
        tokens = lines[6].split()
        try:
            s, p, d = (to_float(t) for t in tokens[:3])
            element["valence_occupancy"] = {"s": s, "p": p, "d": d}
        except (ValueError, IndexError):
            element["valence_occupancy"] = None

    header["element"] = [element]
    return header


def parse_parameters(lines: list[str]) -> tuple[list[float | None], list[str]]:
    values: list[float] = []
    unparsed: list[str] = []
    for line in lines[7:]:
        parts = line.split()
        if not parts:
            continue
        try:
            values.append(to_float(parts[0]))
        except ValueError:
            unparsed.append(line.strip())
    return list(values), unparsed


def quad(values: list[float | None], base: int) -> dict:
    out = {}
    for i, bond in enumerate(BONDS):
        entry = {}
        for j, key in enumerate(("e", "f", "fbar", "g")):
            idx = base + 4 * i + j
            entry[key] = values[idx] if idx < len(values) else None
        out[bond] = entry
    return out


def get(values: list[float | None], idx: int):
    return values[idx] if idx < len(values) else None


def convert(path: Path, root: Path | None = None) -> dict:
    lines = path.read_text(errors="replace").splitlines()
    header = parse_header(lines)
    values, unparsed = parse_parameters(lines)

    if len(values) < N_PARAMETERS:
        values = values + [None] * (N_PARAMETERS - len(values))

    onsite = {
        "lambda": get(values, 0),
        "s": dict(zip(("a", "b1", "b2", "b3", "b4"), values[1:6])),
        "p": dict(zip(("a", "b1", "b2", "b3", "b4"), values[6:11])),
        "d": dict(zip(("a", "b1", "b2", "b3", "b4"), values[11:16])),
    }

    doc = {
        "format": "TBKOSTER/Slater-Koster NRL parameter set",
        "source_file": str(path.relative_to(root)) if root else str(path),
        "header": header,
        "onsite": onsite,
        "hopping": quad(values, 17),
        "overlap": quad(values, 57),
        "unused_parameter": {"p_index_17": get(values, 16)},
        "trailing_values_ignored_by_reader": values[N_PARAMETERS:],
        "reader_notes": {
            "reader": "element_tb%read_file_nrl (src/element_tb.f90)",
            "n_parameter_slots": N_PARAMETERS,
            "legacy_flag_column": "ignored (only the first value of each line is read)",
            "ry_to_ha_conversion": {
                "applied_to": [
                    "onsite.*.a..b4",
                    "hopping.*.e",
                    "hopping.*.f",
                    "hopping.*.fbar",
                ],
                "not_applied_to": ["onsite.lambda", "hopping.*.g", "overlap.*"],
            },
        },
    }
    if unparsed:
        doc["unparsed_lines"] = unparsed
    return doc


def iter_files(paths: list[Path]):
    for path in paths:
        if path.is_dir():
            for candidate in sorted(path.rglob("*")):
                if candidate.is_file() and candidate.suffix not in SKIP_SUFFIXES:
                    yield candidate, path
        elif path.is_file():
            yield path, None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "paths", nargs="+", type=Path, help="parameter files or directories to convert"
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="write <name>.json files below this directory",
    )
    args = parser.parse_args()

    files = list(iter_files(args.paths))
    failures = 0
    for path, root in files:
        try:
            doc = convert(path, root)
        except Exception as exc:  # keep going so one bad file doesn't hide the rest
            failures += 1
            print(f"FAILED {path}: {exc}")
            continue
        if args.out_dir is None:
            print(json.dumps(doc, indent=2))
        else:
            relative = path.relative_to(root) if root else Path(path.name)
            out = args.out_dir / relative.parent / (path.name + ".json")
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(json.dumps(doc, indent=2) + "\n")
    print(f"converted {len(files) - failures}/{len(files)} files")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
