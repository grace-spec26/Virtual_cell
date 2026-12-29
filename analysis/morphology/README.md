# Replay one Syn3A cell

Run from the repository root with Python 3.11, NumPy, SciPy and Matplotlib.
The viewer runs locally without CUDA or the WCM solvers. It uses the spherical
and two-lobe geometry from `run_morphology_demo.py` and reads the trajectory
from disk. The original demo can stay separate.

## Try a small synthetic example

```bash
conda activate /opt/anaconda3/envs/cell_morph
mkdir -p outputs
cat > outputs/example_geometry.csv <<'CSV'
time_s,area_nm2,volume_nm3,division_started,radius_nm,half_separation_nm,source
0,502654.825,33510321.638,0,200,0,fixture
3000,798014.799,67033243.158,0,252,0,fixture
4200,837335.512,67033243.158,1,213.633028,98.271193,fixture
6000,986105.451,67033243.158,1,200.091533,192.087872,fixture
CSV
python analysis/morphology/replay.py outputs/example_geometry.csv --show
```

Open `outputs/example_geometry.png` for curves and up to five sections
sampled by frame index. Drag the slider in the separate window to inspect
each frame at its original time. The frame index starts at zero.
Omit `--show` for PNG export only. Specify a unique output path with
`-o outputs/cell_01.png` to avoid replacing a previous plot with the same name.

## Read your own file

Pass a single trajectory, with strictly increasing times and no duplicate
timestamps. A run can end at any stage. The viewer never adds future frames.
The two formats use different volume units.

* **Geometry CSV** uses the header above. Use seconds, nm², nm³ and nm.
  `division_started` accepts 0/1 or false/true. Before division use one
  sphere and zero half-separation. During division use the radius of one
  lobe and half the distance between centers, with 0 ≤ h ≤ R. Use the same
  source in every row, e.g. `fixture` for synthetic examples or `recorded`
  for a geometry log. This compact format is planned for the WCM logger.
* **4DWCM counts CSV** uses the existing wide output from `FileSaving.py`.
  Run e.g. `python analysis/morphology/replay.py Data/cell_01/counts_and_fluxes.csv -o outputs/cell_01.png --show`.
  The first header cell is `Time`, followed by seconds. Required rows are
  `SA_total`, `SA_lipid`, `SA_ptn` (nm²) and `Volume` (10⁻²¹ L, or 1,000 nm³).
  The lipid and protein areas must sum to the total. The viewer estimates
  the shape from area and volume, including the integer truncation in
  `Communicate.updateSA`. Early constriction below that resolution may
  appear spherical. Inconsistent or non-overlapping shapes are rejected.

The area plot uses µm² and volume uses attoliters (1 aL = 10⁶ nm³).
Sections show the continuous outline at true aspect ratio with a 200 nm
scale bar. They omit the discrete lattice, molecular positions and shell
thickness. A narrow neck alone cannot establish completed division.
The viewer does not read medium workbooks or simulate environmental responses.

## Phase 3A — Check a medium CSV on the Mac

From the repository root, use the `cell_morph` environment with Python 3.11
and `openpyxl` 3.1.5. Only the validator needs the Excel reader.

```bash
conda activate /opt/anaconda3/envs/cell_morph
python -m analysis.morphology.conditions analysis/morphology/examples/identity.csv --output outputs/phase3a_check
```

Choose a new output directory each time. Both `reference` and
`identity_check` should report zero effective changes. The command
reads the repository workbooks and SBML file locally. It leaves the original
files and solver alone and does not start a simulation.

For a new input, copy the [identity example](examples/identity.csv) and
keep its exact UTF-8 header, `condition_id,met_id,conc_mM`. Replace the
example row with your own condition label, case-sensitive sheet ID without
the `M_` prefix, and absolute concentration in mM. Use letters, digits,
underscores or hyphens for labels. Repeat a label for different IDs in
one condition. Each label starts from the original reference independently.

- A header alone selects the implicit `reference`. Omitted IDs inherit their
  values. Blank concentrations are invalid. Explicit zero requires review.
- The reserved `identity_check` must match the reference. Every other supplied
  label must change at least one value. Duplicate overrides are errors.
- The workbook contains two `ac_e` entries. The loader keeps the final
  value, 0.3 mM. Overrides of this ambiguous ID are blocked.

The output directory contains three CSVs.

| File | Contents |
| --- | --- |
| `medium_support.csv` | Reference values, Excel row numbers, candidate reactions and override eligibility. Only `candidate` IDs are accepted. |
| `resolved_medium.csv` | Full medium per label, including the reference, for inspection. |
| `differences.csv` | Effective changes sorted by label and ID. An identity check produces only the header. |

These are review reports. Keep the sparse input CSV for use with the
validator and the full simulator. Static mapping alone cannot establish
that a concentration reaches the running model.

## Phase 3B

Use the [corrected Phase 2 installation](../../scripts/phase2/README.md)
on the L40S. Run preflight first. From the repository root in the activated
environment, this example requests a fresh identity check for nine simulated
seconds. It uses GPU time and creates `Data/identity_01/`.

```bash
python Whole_Cell_Minimal_Cell.py -od identity_01 -t 9 -cd 0 -drs 13 \
  -dsd "$WCM_HOME/dna/" \
  --conditions-file analysis/morphology/examples/identity.csv \
  --condition-id identity_check
```

- Omit both condition flags for the original simulation path. Use
  `--condition-id reference` with the same sparse file for an unmodified
  reference with the new audit records. Every row in the file must be valid.
- For a changed medium, select its label and supply `--source-ref` with a
  source location or scenario rationale. A single run defaults to replicate 1.
  Review zero overrides in Phase 3A before launch. An explicit zero stays zero.
- For a series, use `--runs-file runs.csv` in place of `--source-ref`. The
  exact UTF-8 header is `run_id,condition_id,replicate,duration_s,dna_seed,source_ref`.
  Use a unique run ID containing letters, digits and underscores. Replicate
  and duration must be positive integers. The DNA seed must be a nonnegative
  integer. The row selected by `-od` must agree with `--condition-id`, `-t`
  and `-drs`. One invocation runs one cell. No other rows are scheduled.
- The original workbook supplies all omitted values. Only the selected
  extracellular differences are applied in memory. Neither the workbook
  nor intracellular initialization, kinetics or chromosome parameters are
  edited. Matching DNA seeds do not synchronize the other random streams.
  Use a new output name for each cell. Phase 3B does not support restarts.

### Inspect a run

`manifest.json` records the selected row, code revision, source and input hashes,
effective overrides,
initial count checksum, device index and solver hashes. The launcher runs
the installed chromosome angle regression before allocating the simulator.
Compare `btree_sha256` and `lammps_sha256` with the archived fix02
`runtime.sha256` before pooling runs. Investigate any mismatch. A rebuilt
binary may differ even when the topology check passes.

The run directory includes the sparse input, optional runs file and a full
`resolved_medium.csv`. The first ODE build reads back each extracellular
parameter from the active rate law and writes `bindings.csv`. Check
`binding_status` in the manifest. Only `verified` indicates all mappings
and values passed. A missing or inactive key, changed workbook, mismatched
value or skipped ODE build invalidates the check. Later builds reuse the
same medium. A simulation status of `returned` only records control returning
from the simulator. Check the actual end time and solver logs independently.
Use the existing `counts_and_fluxes.csv` for replay.
