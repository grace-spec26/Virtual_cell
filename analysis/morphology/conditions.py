"""Validate static extracellular medium overrides locally, without starting 4DWCM."""

import argparse
from collections import defaultdict
from contextlib import closing
import csv
from dataclasses import dataclass
import math
from pathlib import Path
import re
from xml.etree import ElementTree
from zipfile import BadZipFile

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[2]
HEADER = ["condition_id", "met_id", "conc_mM"]
RANDOM_BINDING = ("Central", "Nucleotide", "Lipid", "Cofactor", "Transport")


@dataclass(frozen=True)
class Entry:
    name: str
    reference_mM: float
    rows: tuple[int, ...]
    reactions: tuple[str, ...]


def _rows(book, sheet, fields):
    """Yield original Excel row numbers and values from the named columns."""
    values = book[sheet].values
    header = next(values, ())
    for key in fields:
        if header.count(key) != 1:
            raise ValueError(f"{sheet} requires one {key!r} column")
    indices = [header.index(key) for key in fields]
    for n, row in enumerate(values, 2):
        if any(x is not None for x in row):
            yield n, tuple(row[i] for i in indices)


def _bindings(data: Path) -> dict[str, set[str]]:
    """Mirror Rxns_ODE.defineRxns. Static candidates still need runtime verification."""
    sbml = ElementTree.parse(data / "Syn3A_updated.xml")
    by_name = {}
    for rx in sbml.findall(".//{*}reaction"):
        # getSpecIDs uses the first matching reaction name and excludes water and H+.
        by_name.setdefault(rx.get("name"), rx)
    bindings = defaultdict(set)
    with closing(load_workbook(data / "kinetic_params.xlsx", read_only=True, data_only=True)) as book:
        names = {name for sheet in RANDOM_BINDING
                 for _, (name,) in _rows(book, sheet, ["Reaction Name"])}
        for name in names:
            if not name or name not in by_name:
                raise ValueError(f"Missing SBML reaction {name!r}")
            for ref in by_name[name].findall(".//{*}speciesReference"):
                species = ref.attrib["species"]
                if species.endswith("_e") and species not in {"M_h_e", "M_h2o_e"}:
                    bindings[species].add(name)

        fields = ["Reaction Name", "Parameter Type", "Value"]
        for _, (name, kind, value) in _rows(book, "Non-Random-Binding Reactions", fields):
            if str(kind).startswith(("Sub", "Prod")) and str(value).endswith("_e"):
                bindings[value].add(name)
    return bindings


def _concentration(raw, location):
    text = str(raw).strip()
    message = f"{location}: conc_mM must be a finite nonnegative number"
    if not re.fullmatch(r"[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?", text):
        raise ValueError(message)
    value = float(text)
    # A very small positive input must never silently become an explicit zero.
    if not math.isfinite(value) or (value == 0 and re.search("[1-9]", text.lower().split("e")[0])):
        raise ValueError(message + " within floating-point range")
    return value


def catalog(root: Path) -> dict[str, Entry]:
    """Index the repository Simulation Medium sheet by its unprefixed IDs."""
    data = root / "input_data"
    bindings = _bindings(data)
    entries = {}
    with closing(load_workbook(data / "initial_concentrations.xlsx",
                               read_only=True, data_only=True)) as book:
        fields = ["Metabolite name", "Met ID", "Conc (mM)"]
        for n, (name, key, raw) in _rows(book, "Simulation Medium", fields):
            if not isinstance(key, str) or not key.endswith("_e") or key.startswith("M_"):
                raise ValueError(f"Invalid Simulation Medium ID on row {n}")
            rows = entries[key].rows if key in entries else ()
            # Match initializeMedium's last-row rule, while retaining duplicate evidence.
            entries[key] = Entry(name, _concentration(raw, f"Simulation Medium row {n}"),
                                 rows + (n,), tuple(sorted(bindings.get("M_" + key, ()))))
    missing = bindings.keys() - {"M_" + key for key in entries}
    if not entries or missing:
        raise ValueError(f"Missing Simulation Medium entries: {sorted(missing)}")
    return entries


def reference_medium(entries: dict[str, Entry]) -> dict[str, float]:
    return {"M_" + key: row.reference_mM for key, row in entries.items()}


def resolve_conditions(path: Path, baseline: dict[str, float],
                       catalog: dict[str, Entry]) -> dict[str, dict[str, float]]:
    """Resolve each condition independently into the model's M_-prefixed namespace."""
    if baseline != reference_medium(catalog):
        raise ValueError("baseline does not match the reference catalog")
    resolved = {"reference": baseline.copy()}
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        try:
            if next(reader, None) != HEADER:
                raise ValueError(f"expected CSV header {','.join(HEADER)}")
            for row in reader:
                if not row:
                    continue
                where = f"{path}, line {reader.line_num}"
                if len(row) != 3:
                    raise ValueError(f"{where}: expected three columns")
                label, key, raw = (field.strip() for field in row)
                if not re.fullmatch(r"[A-Za-z0-9_-]+", label):
                    raise ValueError(f"{where}: invalid condition_id {label!r}")
                if label == "reference":
                    raise ValueError(f"{where}: reference is reserved")
                if key.startswith("M_"):
                    raise ValueError(f"{where}: omit the M_ prefix for {key!r}")
                if key not in catalog:
                    raise ValueError(f"{where}: unknown medium met_id {key!r}")
                entry = catalog[key]
                if len(entry.rows) != 1:
                    raise ValueError(f"{where}: ambiguous {key!r} in workbook rows {entry.rows}")
                if not entry.reactions:
                    raise ValueError(f"{where}: unmapped medium met_id {key!r}")
                if (label, key) in seen:
                    raise ValueError(f"{where}: duplicate {label!r}, {key!r}")
                seen.add((label, key))
                if label not in resolved:
                    resolved[label] = baseline.copy()
                resolved[label]["M_" + key] = _concentration(raw, where)
        except csv.Error as exc:
            raise ValueError(f"{path}, line {reader.line_num}: {exc}") from exc

    for label, medium in resolved.items():
        if label == "identity_check" and medium != baseline:
            raise ValueError("identity_check must reproduce the reference")
        if label not in {"reference", "identity_check"} and medium == baseline:
            raise ValueError(f"{label!r} is identical to reference, use identity_check for testing")
    return resolved


def _write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def export_reports(output: Path, entries: dict[str, Entry],
                   resolved: dict[str, dict[str, float]]) -> None:
    """Write validated, sorted tables to a new directory without replacing earlier reports."""
    output = output.resolve()
    inputs = ROOT / "input_data"
    # samefile also catches case variants on case-insensitive Mac volumes.
    if any(p.exists() and p.samefile(inputs) for p in (output, *output.parents)):
        raise ValueError("report directory must be outside input_data")
    output.mkdir(parents=True, exist_ok=False)
    support = []
    for key, entry in sorted(entries.items()):
        status = "candidate" if entry.reactions else "unmapped"
        if len(entry.rows) > 1:
            status = "ambiguous"
        support.append((key, entry.name, entry.reference_mM, "|".join(map(str, entry.rows)),
                        status, "|".join(entry.reactions)))
    _write(output / "medium_support.csv",
           ["met_id", "name", "reference_mM", "sheet_rows", "mapping_status",
            "candidate_reactions"], support)
    rows = []
    changes = []
    for label, medium in sorted(resolved.items()):
        for key, entry in sorted(entries.items()):
            value = medium["M_" + key]
            rows.append((label, key, value))
            if value != entry.reference_mM:
                review = "explicit_zero" if value == 0 else "verify_binding"
                changes.append((label, key, entry.reference_mM, value, review))
    _write(output / "resolved_medium.csv", HEADER, rows)
    _write(output / "differences.csv",
           ["condition_id", "met_id", "reference_mM", "conc_mM", "review"], changes)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("conditions", type=Path, help="UTF-8 CSV of medium overrides")
    parser.add_argument("--output", required=True, type=Path, help="new report directory")
    args = parser.parse_args(argv)
    try:
        entries = catalog(ROOT)
        baseline = reference_medium(entries)
        resolved = resolve_conditions(args.conditions, baseline, entries)
        export_reports(args.output, entries, resolved)
    except (OSError, ValueError, KeyError, BadZipFile, ElementTree.ParseError) as exc:
        parser.error(str(exc))

    print(f"{len(entries)} medium IDs, {sum(bool(e.reactions) for e in entries.values())} "
          "static candidates. Phase 3B verifies bindings during the first ODE build.")
    for key, entry in entries.items():
        if len(entry.rows) > 1:
            print(f"Duplicate {key} on rows {entry.rows}. Reference keeps {entry.reference_mM} mM.")
    for label, medium in sorted(resolved.items()):
        changed = [key for key in medium if medium[key] != baseline[key]]
        print(f"{label}: {len(changed)} effective changes")
        for key in changed:
            if medium[key] == 0:
                print(f"Review explicit zero for {key[2:]} before simulation.")
    print(f"Reports in {args.output}")


if __name__ == "__main__":
    main()
