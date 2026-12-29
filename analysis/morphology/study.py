"""Prepare a fresh Phase 3B run and verify its first ODE model."""
import argparse
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess

from . import conditions as medium_csv

FIELDS = ("run_id", "condition_id", "replicate", "duration_s", "dna_seed", "source_ref")
INPUTS = ("initial_concentrations.xlsx", "kinetic_params.xlsx", "Syn3A_updated.xml",
          "protein_metabolites.xlsx", "LargeSubunit.xlsx", "syn3A.gb",
          "oneParamMulder-local_min.json", "loop_params.txt", "in_BD_lengths_LAMMPS_test.txt")


def _validated(row, maps):
    row = dict(row)
    if set(row) != set(FIELDS) or any(v is None for v in row.values()):
        raise ValueError("incomplete or extra run fields")
    if not re.fullmatch(r"[A-Za-z0-9_]+", row["run_id"]):
        raise ValueError("run_id requires letters, digits or underscores")
    if row["condition_id"] not in maps:
        raise ValueError(f"unknown condition_id {row['condition_id']!r}")
    for field in ("replicate", "duration_s", "dna_seed"):
        if not re.fullmatch(r"[0-9]+", str(row[field])):
            raise ValueError(f"invalid {field}")
        row[field] = int(row[field])
        if not row[field] and field != "dna_seed":
            raise ValueError(f"{field} must be positive")
    if not row["source_ref"].strip():
        raise ValueError("missing source_ref")
    return row


def validate_runs(path: Path, conditions: dict) -> list[dict]:
    """Check the whole study even when launching a single row."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if reader.fieldnames != list(FIELDS):
            raise ValueError(f"expected CSV header {','.join(FIELDS)}")
        rows = [_validated(row, conditions) for row in reader]
    if not rows or len({r["run_id"] for r in rows}) != len(rows):
        raise ValueError("empty study or duplicate run_id")
    return rows


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def _checksum(mapping):
    data = json.dumps(mapping, sort_keys=True, allow_nan=False, default=float)
    return hashlib.sha256(data.encode()).hexdigest()


def _update(folder, **fields):
    path = folder / "manifest.json"
    record = json.loads(path.read_text()) if path.exists() else {}
    record.update(fields)
    temp = folder / "manifest.tmp"
    temp.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temp.replace(path)


def _protect_inputs(output, inputs):
    target = output.resolve()
    if any(p.exists() and p.samefile(inputs) for p in (target, *target.parents)):
        raise ValueError("output must be outside input_data")


def prepare_run(row: dict, conditions: dict, root: Path) -> Path:
    """Reserve a new directory under the output root. Never reuse a prior run."""
    row = _validated(row, conditions)
    folder = root / row["run_id"]
    _protect_inputs(root, medium_csv.ROOT / "input_data")
    folder.mkdir(parents=True, exist_ok=False)
    label = row["condition_id"]
    medium = conditions[label]
    with (folder / "resolved_medium.csv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["condition_id", "met_id", "conc_mM"])
        writer.writerows((label, key[2:], value) for key, value in sorted(medium.items()))
    _update(folder, **row, medium_sha256=_checksum(medium), binding_status="pending",
            prepared_utc=datetime.now(timezone.utc).isoformat())
    return folder


def solver_record(dna_dir):
    """Exercise the installed Phase 2 topology regression and identify the linked binaries."""
    dna = Path(dna_dir).resolve()
    check = dna.parent / "build/check_btree_angles"
    binary = dna / "btree_chromo/build/apps/btree_chromo"
    result = subprocess.run([check], text=True, capture_output=True, check=True)
    if "Chromosome angle regression passed" not in result.stdout:
        raise ValueError("Phase 2 chromosome topology check failed")
    libs = subprocess.run(["ldd", binary], text=True, capture_output=True, check=True)
    match = re.search(r"liblammps\.so(?:\.\d+)*\s+=>\s+(/\S+)", libs.stdout)
    if not match:
        raise ValueError("cannot identify the linked LAMMPS library")
    return {"topology": "passed", "btree_sha256": digest(binary),
            "lammps_sha256": digest(Path(match[1]))}


def add_arguments(parser):
    opts = parser.add_argument_group("Phase 3B fresh runs", argument_default=argparse.SUPPRESS)
    opts.add_argument("--conditions-file", type=Path, help="validated sparse CSV")
    opts.add_argument("--condition-id", help="one label from the CSV or reference")
    source = opts.add_mutually_exclusive_group()
    source.add_argument("--runs-file", type=Path, help="study CSV matched by -od")
    source.add_argument("--source-ref", help="source or scenario rationale for one cell")


def _select(args, maps):
    label = args.condition_id
    row = dict(run_id=args.outputDir, condition_id=label, duration_s=args.simTime,
               dna_seed=args.dnaRngSeed)
    if getattr(args, "runs_file", None):
        runs = validate_runs(args.runs_file, maps)
        selected = next((r for r in runs if r["run_id"] == args.outputDir), None)
        if not selected:
            raise ValueError("run_id missing from runs file")
        for field in row:
            if selected[field] != row[field]:
                raise ValueError(f"{field} disagrees with runs file")
        return selected
    if label not in maps:
        raise ValueError(f"unknown condition_id {label!r}")
    source = getattr(args, "source_ref", None)
    if source is None and label in ("reference", "identity_check"):
        source = "Simulation Medium, initial_concentrations.xlsx"
    return _validated(dict(row, replicate=1, source_ref=source or ""), maps)


def _code_identity():
    root = medium_csv.ROOT
    revision = "unknown"
    if (root / ".git").exists():
        result = subprocess.run(["git", "-C", root, "rev-parse", "HEAD"],
                                capture_output=True, text=True)
        if result.returncode == 0:
            revision = result.stdout.strip()
    elif (root / "WCM_REVISION").is_file():
        revision = (root / "WCM_REVISION").read_text().strip()
    # File hashes also identify deployed snapshots and locally modified checkouts.
    sources = [*root.glob("*.py"), Path(__file__), Path(medium_csv.__file__)]
    return dict(wcm_revision=revision,
                code_sha256={str(p.relative_to(root)): digest(p) for p in sources})


def run_directory(root: Path, name: str) -> Path:
    # The legacy simulator concatenates the output name onto Data/ even for /name.
    return root / ("Data/" + name)


def start(args, root: Path):
    """Resolve the same workbooks that the simulator will load, before importing jLM."""
    path = getattr(args, "conditions_file", None)
    label = getattr(args, "condition_id", None)
    root = root.resolve()
    target = run_directory(root, args.outputDir)
    if path is None and label is None:
        if hasattr(args, "runs_file") or hasattr(args, "source_ref"):
            raise ValueError("study metadata requires --conditions-file and --condition-id")
        if (target / "manifest.json").exists():
            raise ValueError("cannot overwrite a Phase 3B run")
        return None
    if path is None or label is None:
        raise ValueError("--conditions-file and --condition-id must be used together")
    files = {name: root / "input_data" / name for name in INPUTS}
    files["conditions.csv"] = path
    if getattr(args, "runs_file", None):
        files["runs.csv"] = args.runs_file
    hashes = {name: digest(p) for name, p in files.items()}
    entries = medium_csv.catalog(root)
    baseline = medium_csv.reference_medium(entries)
    maps = medium_csv.resolve_conditions(path, baseline, entries)
    row = _select(args, maps)
    if target.exists():
        raise FileExistsError(f"run directory already exists: {target}")
    if not args.dnaSoftwareDirectory.endswith("/"):
        raise ValueError("DNA software directory must end with /")
    _protect_inputs(root / "Data", root / "input_data")
    solver = solver_record(args.dnaSoftwareDirectory)
    folder = prepare_run(row, maps, root / "Data")
    for name in ("conditions.csv", "runs.csv"):
        if name in files:
            snapshot = folder / name
            snapshot.write_bytes(files[name].read_bytes())
            if digest(snapshot) != hashes[name]:
                raise ValueError(f"{name} changed during validation")
    medium = maps[label]
    changes = {k: v for k, v in medium.items() if baseline[k] != v}
    _update(folder, solver=solver, input_sha256=hashes, overrides_mM=changes,
            zero_overrides=[k for k, v in changes.items() if v == 0],
            python=platform.python_version(), gpu_index=args.cudaDevices, membrane=args.membrane,
            other_random_seeds="unrecorded", **_code_identity())
    return dict(folder=str(folder), baseline_sha256=_checksum(baseline),
                medium_sha256=_checksum(medium), overrides=changes, bindings=[],
                expected={"M_" + k: e.reactions for k, e in entries.items() if e.reactions},
                files={str(files[n]): hashes[n] for n in INPUTS})


def apply_medium(state, medium):
    if _checksum(medium) != state["baseline_sha256"]:
        raise ValueError("loaded reference medium differs from validated workbook")
    medium.update(state["overrides"])
    if _checksum(medium) != state["medium_sha256"]:
        raise ValueError("resolved medium checksum mismatch")


def verify_bindings(state, model):
    """Read active keys back from ODECell after both reaction builders finish."""
    folder = Path(state["folder"])
    expected = {(key, rxn) for key, names in state["expected"].items() for rxn in names}
    observed = set()
    with (folder / "resolved_medium.csv").open(encoding="utf-8") as src:
        medium = {"M_" + r["met_id"]: float(r["conc_mM"]) for r in csv.DictReader(src)}
    problems = []
    if _checksum(medium) != state["medium_sha256"]:
        problems.append("medium checksum mismatch")
    for path, value in state["files"].items():
        if digest(Path(path)) != value:
            problems.append(f"{Path(path).name} changed")
    with (folder / "bindings.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["met_id", "reaction", "parameter", "conc_mM", "verified"])
        for key, name, param in state["bindings"]:
            reaction = model.getReaction(name)
            actual = reaction.getKeysVals().get(param)
            valid = param in reaction.getKeys() and key in medium and actual == medium[key]
            writer.writerow([key[2:], name, param, actual, valid])
            if not valid:
                problems.append(f"{name}.{param} for {key}")
            observed.add((key, name))
    if expected != observed:
        problems.append(f"unexpected or missing reactions {sorted(expected ^ observed)}")
    _update(folder, binding_status="failed" if problems else "verified", binding_errors=problems)
    if problems:
        raise ValueError("medium binding check failed: " + ", ".join(problems))
    del state["bindings"]


@contextmanager
def track_simulation(state, counts):
    """A normal simulator return is insufficient if the first ODE build was skipped."""
    if state is None:
        yield
        return
    folder = Path(state["folder"])
    _update(folder, initial_counts_sha256=_checksum(counts), simulation_status="running")
    status = "failed"
    try:
        yield
        if "bindings" in state:
            raise RuntimeError("Simulation ended without verified medium bindings")
        status = "returned"
    finally:
        fields = {"binding_status": "failed"} if "bindings" in state else {}
        _update(folder, **fields, simulation_status=status,
                stopped_utc=datetime.now(timezone.utc).isoformat())
