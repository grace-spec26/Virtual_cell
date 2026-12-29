# Phase 3 implementation plan for Syn3A growth across file-defined media

> **For agentic workers** — Use `superpowers:executing-plans` or `superpowers:subagent-driven-development` for implementation. Check off each step after verification.

**Goal** — Compare individual simulated cells exposed to different static extracellular compositions while retaining the corrected chromosome solver and original 4DWCM model parameters.

**Architecture** — Validate a small CSV against the reference workbook and active reaction definitions. Resolve one condition in memory for each fresh simulation on the L40S. Export auditable single-cell trajectories for synchronized replay and comparison on the Mac.

**Tech stack** — Existing Python 4DWCM environment, pandas, openpyxl, SBML, CSV, JSON, NumPy, Matplotlib and unittest. The Phase 1 viewer remains independent of CUDA.

**Spec** — [Original morphology design, Task 3](2026-12-21-syn3a-morphology.md#task-3--compare-file-defined-conditions), [Phase 1 replay contract](../../../analysis/morphology/README.md) and [Phase 2 solver setup](../../../scripts/phase2/README.md). This plan supersedes the original proposal to benchmark hardware. The L40S baseline is now available.

## Global constraints

- Use the corrected `fix02` chromosome configuration from commit `ee34d1c04494`. Verify the Phase 2 topology check and record the actual btree and LAMMPS binary hashes. Investigate mismatches against the archived `runtime.sha256` before combining runs.
- Keep `input_data/` read-only. Preserve intracellular initialization distributions, kinetics, chromosome topology correction, FENE settings, time steps, membrane selection and geometry rules. Only declared extracellular concentrations may vary between conditions.
- Start each cell fresh. Do not switch medium via restart. A future restart feature must verify the saved condition hash. Depletion, changing media over time, pH, temperature, new transport reactions and arbitrary membrane deformation are outside this design.
- Treat `baseline_900s_fix02` as a historical regression fixture. Generate a fresh reference with the same Phase 3 software as each comparison. Keep `fix01` out of the biological comparison.
- Run local validation first. Scheduling and spending are separate decisions. Keep generated runs under ignored output paths and exclude credentials from all artifacts.

## Review focus

1. A metabolite present in Excel may never reach an active rate law. Reject unsupported overrides and verify consumption during model construction.
2. The workbook has duplicate acetate rows. Preserve the reference loader's last-row behavior and reject ambiguous overrides.
3. A blank, an explicit zero and an omitted row have different meanings. Preserve that distinction throughout the pipeline.
4. Random initial states can differ even with equal DNA seeds. Preserve each cell and distinguish independent samples from paired designs.
5. A missing frame, a genuinely absent expansion and a failed chromosome update require separate outcomes.

---

## Study design

**Primary endpoint** — Percent change in modeled membrane area at 900 simulated seconds, `100 × (A900 / A0 − 1)`. Use the exact sample at each endpoint. This measures modeled surface growth, not biomass or a complete generation.

**Secondary endpoints** — Absolute area and volume, continuous radius, first increase in integer grid radius confirmed by a changed membrane mask, and first recorded constriction if observed. Report the first changed frame and the preceding unchanged frame as the observation interval. Track lipid and protein area contributions, replication onset and FENE diagnostics separately. The sphere and two-lobe geometry constrain what the model can show.

| Stage | Cells and duration | Decision |
| --- | --- | --- |
| Local validation | Archived fix02 plus synthetic fixtures | Require baseline identity, a one-field difference for a valid contrast, and rejection of invalid files. |
| Input check | One fresh reference and one contrast, 12 simulated seconds each | Verify the first ODE parameter bindings, geometry and at least two complete chromosome loads. Do not infer a growth effect. |
| Pilot | One new 900 s reference and one new 900 s contrast | Compare the full trajectories and quality reports. A single pair demonstrates the pipeline only. |
| Variability | If the pilot passes, extend to three independent cells per condition, including eligible pilot cells | Plot every cell, median and range. Estimate spread before choosing sample size for inference. Add one new single-variable contrast at a time, then consider multi-component profiles. |

Use the original medium as `reference`. For the first contrast, select one measured or explicitly supplied extracellular value with a verified active mapping. Glucose is a candidate. No experimental concentration has been chosen. Block the real contrast if its value or provenance is missing. Keep the reference distribution of intracellular metabolites unchanged. A multi-component profile measures the combined response and cannot isolate individual contributions.

The archived corrected baseline had 227 trajectory rows, an area change from 506,551 to 556,643 nm² (+9.89%), first grid expansion at 856 s and no recorded constriction by 900 s. Use these numbers to test archived replay only. A fresh stochastic reference can legitimately differ.

**Planning estimate** — The corrected 900 s run took 8 h 6 min and used about 4 GB of raw storage. At the earlier ¥3.08/h rate, two sequential 900 s runs would use about 16.2 GPU hours and ¥50. Six total would use about 48.6 hours and ¥150. Recheck the rate, storage and available budget before execution. Allow separately for startup, input checks, transfers, idle time, retries and slower conditions. Save and verify each backup before releasing compute.

## Input and output contracts

Use a UTF-8 `conditions.csv` with the exact header below. This example checks that reasserting the reference value has no effect. Reject it as a distinct research condition.

```csv
condition_id,met_id,conc_mM
identity_check,glc__D_e,42.78
```

The reserved `reference` is implicit and has no override rows. Real comparisons replace the example with the chosen condition ID and absolute mM value. Multiple rows with the same condition ID change different fields. No row order or full appendix layout is required.

Use a separate `runs.csv` with `run_id,condition_id,replicate,duration_s,dna_seed,source_ref`. One row identifies one cell. Record a source document and location or scenario rationale in `source_ref`. Use unique run IDs containing only letters, digits and underscores. The same DNA seed does not fix NumPy initialization, CME and RDME random streams. Record available seeds, missing seed information and initial state hashes. Balance run order across conditions and log it. Never treat time points as independent cells.

Each run produces `manifest.json`, `resolved_medium.csv`, `bindings.csv`, `trajectory.csv`, `quality.json`, raw solver logs and masks. Archive inputs, file hashes, software versions, device, duration, replicate, timestamps and exit status. Keep raw files separate from derived summaries. Use a unique directory per run and fail on reuse.

## Task 1 — Validate condition files locally

**Files** — Create `analysis/morphology/conditions.py`, `tests/test_morphology_conditions.py` and `analysis/morphology/examples/identity.csv`.

**Interfaces** — `catalog(root: Path) -> dict` returns workbook entries and candidate reactions. `resolve_conditions(path: Path, baseline: dict[str, float], catalog: dict) -> dict[str, dict[str, float]]` returns independent mappings by condition. Use workbook IDs externally and prefix once with `M_` internally.

- [ ] Write failures for header-only reference, order independence, reference immutability, unknown or prefixed IDs, unsupported IDs, duplicate keys, duplicate acetate, blank, NaN, infinity, negative and explicit zero. Zero must survive parsing and be flagged for model compatibility review.
- [ ] Run `python -m unittest tests.test_morphology_conditions -v` and confirm missing implementation.
- [ ] Read `Simulation Medium` from `input_data/initial_concentrations.xlsx`. Match the loader in `ImportInitialConditions.initializeMedium`. Preserve the last `ac_e` value of 0.3 mM and report both source rows. Reject duplicate overrides and any attempt to override `reference`.
- [ ] Mirror the enabled paths in `Rxns_ODE.defineRxns`. Match Central, Nucleotide, Lipid, Cofactor and Transport reaction names to `Syn3A_updated.xml` using the exclusions in `getSpecIDs`. Include external substrate/product parameters from Non-Random-Binding Reactions. Exclude the disabled Other-Random-Binding path. Keep workbook dependencies out of the viewer.
- [ ] Export `medium_support.csv` and a sorted per-condition diff. This revision has 53 rows, 52 unique IDs and 43 static candidates. Confirm `glc__D_e` maps to `GLCpts4`. Reject unmapped `chsterol_e` and intracellular `atp_c`. Intracellular cholesterol contributes to membrane area, which alone does not establish uptake from the medium.
- [ ] Repeat the suite. Require exactly zero effective differences for the identity fixture, exactly the declared differences for valid synthetic contrasts and identical hashes for all original workbooks. Commit the tested reader and fixture.

## Task 2 — Apply one condition per fresh run

**Files** — Modify `Whole_Cell_Minimal_Cell.py`, `ImportInitialConditions.py` and `Rxns_ODE.py`. Create `analysis/morphology/study.py` and `tests/test_morphology_study.py`.

**Interfaces** — `validate_runs(path: Path, conditions: dict) -> list[dict]` validates the study manifest. `prepare_run(row: dict, conditions: dict, root: Path) -> Path` writes the resolved run record without launching a process.

- [ ] Test legacy CLI equivalence, missing flag pairs, repeated run IDs, unknown conditions, nonpositive durations, invalid replicates, missing provenance, directory reuse and two sequential runs without state leakage. Test a declared field that never reaches the ODE builder.
- [ ] Run `python -m unittest tests.test_morphology_study -v` and confirm the failures.
- [ ] Add paired optional `--conditions-file` and `--condition-id` flags. Reject invalid inputs before simulator allocation. With neither flag, preserve the original path. In `initializeMedium`, apply only validated in-memory differences after loading the reference. Compare the resulting mapping with the prepared checksum.
- [ ] During the first ODE build, record external parameter bindings at the existing `model.addParameter` calls in both enabled paths. Assert the requested IDs and values actually bind. Fail the input check for a missing or mismatched binding. Avoid a second model build or any extra RNG draws.
- [ ] Repeat the suite and verify a fixture cannot change solver flags, seed settings, internal counts or workbook files through the condition CSV. Commit after tests pass.

## Task 3 — Capture geometry and check numerical quality

**Files** — Modify `FileSaving.py`, `Whole_Cell_Minimal_Cell.py` and `Hook.py`. Create `analysis/morphology/audit.py` and `tests/test_morphology_audit.py`.

**Interfaces** — `write_morphology(properties: dict, time_s: float) -> None` records existing state. `audit_run(run_dir: Path) -> dict` emits completion, geometry and chromosome status separately.

- [ ] Test sphere, two lobes, missing mask, no expansion, truncated run, conflicting timestamps, transient warning, missing chromosome output and a saved over-limit bond. Run `python -m unittest tests.test_morphology_audit -v` and confirm failure.
- [ ] Log time zero and every completed architecture update using existing state. Never call `updateSA` again to log. Export `time_s,area_nm2,volume_nm3,radius_nm,grid_radius,division_started,half_separation_nm,source`. Use `SA_total`, `volume * 1e27`, `cyto_radius_nm * 1e9` before division and `divR`, `divH` in nm during constriction. Keep actual timestamps including the early fractional update. Record membrane masks at baseline and changes.
- [ ] Verify area against the lipid and protein sum. Cross-check continuous versus grid expansion and keep measured masks distinct from reconstructed geometry. Use Phase 2's saved-edge audit logic for every loaded frame. Check finite coordinates, complete loads, correct fork angles, solver exits, rescues and duplicate outputs.
- [ ] Count printed FENE warnings, affected updates and suppression flags separately. Keep transient events visible and report sensitivity to flagged runs. Send a saved bond above `51 × sqrt(0.9)` Å for review. Quarantine any saved bond at or above 51 Å, solver failure, rescue or incomplete trajectory from the primary summary pending review. Preserve every run and report exclusions by condition.
- [ ] Repeat the suite. Require correct classification of archived fix02 and the known fix01 failure at 576 s when archives are available. Commit the tested logger and audit.

## Task 4 — Compare cells on the Mac and gate the pilot

**Files** — Create `analysis/morphology/compare.py` and `tests/test_morphology_compare.py`. Reuse `analysis/morphology/replay.py` and update `analysis/morphology/README.md`.

**Interface** — `compare_runs(run_dirs: list[Path], output: Path) -> None` writes per-cell metrics, condition summaries, quality flags and synchronized plots.

- [ ] Test unequal end times, missing 900 s observation, unobserved expansion, mixed source labels, duplicate cell IDs, incomplete runs and flagged runs. Run `python -m unittest tests.test_morphology_compare -v` and confirm failure.
- [ ] Use `replay.read_frames` and `draw_slice`. Plot all individual curves and equal-scale sections at common observed times. Show membrane masks separately. Avoid smoothing over missing samples. Record an unobserved event as censored at the last valid sample. Leave the primary metric missing if its exact endpoint is absent.
- [ ] Export `cells.csv`, `conditions_summary.csv` and `comparison.png`. Include attempted, valid, flagged and excluded counts, effect size in percentage points relative to reference and the individual values behind each summary. Report timing both by elapsed simulation time and, where useful, replication age. Same-age observations are a secondary analysis.
- [ ] Run `python -m unittest discover -s tests` in the relevant environments. Verify the archived fix02 facts above and inspect synchronized plots. Commit the tested comparison tools and guide.
- [ ] Review the validated medium diff and budget before any paid run. Complete the short input check first. Advance to the pilot only if bindings, solver identity, masks and outputs agree. Decide on further replication after inspecting variability and numerical quality.

**Definition of done** — A single input record can be traced to a verified extracellular mapping, a fresh cell, the corrected solver, raw logs, a quality decision and a synchronized morphology trajectory. Every reported contrast shows its underlying cells and uncertainty.
