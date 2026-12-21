# Single-cell Syn3A morphology across media — implementation plan

**Goal** — Follow one simulated JCVI-syn3A cell per trajectory from its initial sphere through growth and any observed constriction. Compare elapsed time, size and shape across file-defined media. Retain every replicate as an individual cell.

**Architecture** — Generate new trajectories with the full 4DWCM on a Linux NVIDIA GPU host. Read the resulting compact geometry files on a Mac for synchronized cross-sections and plots. Existing trajectories can also support local replay if their fields and units are known.

**Tech stack** — Python, the existing 4DWCM solvers, CSV, NumPy, SciPy and Matplotlib. The [local replay guide](../../../analysis/morphology/README.md) covers Phase 1. Server logging and condition management remain planned.

**Design assumptions** — One static extracellular composition per fresh run, with the same reference intracellular initialization and kinetic parameters. This models a response starting from a common reference distribution. It does not establish long-term adaptation, nutrient depletion, pH or temperature effects. A time-varying environment requires a separate design.

**Local readiness** — The Apple M3 host has 16 GiB unified memory. The Python 3.11 `cell_morph` environment successfully ran the local geometry demo headlessly. It lacks Lattice Microbes, odecell, pycvodes, libSBML, Biopython and openpyxl. The demo supplies a polynomial area curve and can only verify rendering. No complete `counts_and_fluxes.csv` trajectory was found in the checkout.

## What the model can show

The [paper](https://doi.org/10.1016/j.cell.2026.02.009) connects growth to membrane components. In this checkout, `Communicate.updateSA` computes area from lipid and membrane protein counts. The model grows a sphere, caps the modeled volume at the division threshold, then fits two symmetric overlapping spherical lobes. `Hook.py` calls `Growth.py` or `Division.py` to update the lattice. Changes in medium can affect the timing and extent of these modeled transitions. Arbitrary asymmetric shapes, mechanical deformation and completed physical separation cannot be inferred from this geometry alone.

Three approaches have different uses.

| Approach | What it establishes |
|---|---|
| Prescribed surface-area curve | Checks the local renderer. Every medium would follow the same curve. |
| Replay of recorded area and volume | Approximates the geometry of an existing run. Rounded values omit some details of lattice updates. |
| Full WCM with geometry logging | Recommended for new conditions. Captures the model's actual shape updates and their timing. |

## Requirements checked against revision 08f5f20

| Component | Requirement or check |
|---|---|
| Compute | The entry point selects `IntMpdRdmeSolver` and passes CUDA device IDs. Apple Metal cannot run that path directly. Prefer a Linux GPU node with two NVIDIA GPUs available for benchmarking. Verify actual placement of the chromosome and RDME workloads. |
| Software | Follow the [upstream requirements](https://github.com/Luthey-Schulten-Lab/Minimal_Cell_4DWCM). Build Lattice Microbes with Python bindings, then install odecell in that same environment. Verify `lm`, `jLM`, `pyLM`, `pySTDLM`, `odecell`, `pycvodes`, `libsbml`, Biopython, pandas, an XLSX reader such as openpyxl, NumPy and SciPy. FreeDTS is optional for this geometry. |
| External binaries | Check [btree_chromo_gpu](https://github.com/Luthey-Schulten-Lab/btree_chromo_gpu) with its matching Kokkos-enabled LAMMPS and required additions. Verify LAMMPS on PATH and the actual paths under the DNA software root for `btree_chromo/build/apps/btree_chromo`, `btree_chromo/LAMMPS_DNA_model_kk` and `sc_chain_generation/fortran/gen_sc_chain`. The current path concatenation expects a trailing slash. |
| Files | Retain the repository's complete `input_data/` and scripts. The entry point expects a unique output name without periods, simulated seconds, a CUDA index and the DNA software root. `-wd` controls the root for both inputs and `Data/`. The CME subprocess uses `python` on PATH and `Run_CME.py` under that root. |
| Budget | [Illinois reports](https://news.illinois.edu/team-simulates-a-living-cell-that-grows-and-divides/) about six days on two GPUs for 105 simulated minutes. This is a reference measurement. No verified minimum VRAM, RAM, disk size or guarantee of dual-GPU placement follows from it. Measure resource use on the intended host before scheduling a batch. |

## Input contract and review priorities

Use the repository's `input_data/initial_concentrations.xlsx` as the reference. The local supplement of the same name lacks `Comparative Proteomics`. Its medium has 55 unique IDs versus 52 in the repository. The shared effective values agree using the loader's last-row rule. Both files repeat `ac_e`. The repository loader overwrites the first value with the last. Preserve that behavior for baseline reproduction and flag the discrepancy for review.

1. Reject unrecognized IDs, duplicate overrides, missing values and unsupported units. Verify a changed ID is actually used by the active reaction model.
2. Keep the reference workbook immutable. A different condition starts fresh because a restart restores saved medium state.
3. Preserve time and units across restarts. Detect conflicting duplicate timestamps.
4. Distinguish continuous geometry, the discretized lattice and inferred shapes. Record an explicit source label.
5. Keep incomplete trajectories and failed jobs distinguishable. A run ending before constriction is a valid observation if it reached its requested end time.

## Task 1 — Prove local replay on one cell

**Proposed files** — `analysis/morphology/replay.py` and `tests/test_morphology_replay.py`.

- [ ] Write tests for a sphere, a symmetric constriction with known lobe centers, missing fields, impossible geometry and an unfinished trajectory. First run `python -m unittest discover -s tests -p 'test_morphology_replay.py'` and confirm the missing implementation fails.
- [ ] Implement `read_frames(path: Path) -> list[Frame]` and `render_frames(frames: list[Frame], output: Path) -> None`. Read the geometry schema below and draw central slices on one physical scale. Use synthetic geometry for testing. Label this output as a fixture.
- [ ] For existing `counts_and_fluxes.csv`, read species down the first column and seconds across the header. Extract `SA_total`, `SA_lipid`, `SA_ptn` in nm² and `Volume` in units of 10⁻²¹ L. Multiply the stored volume by 10³ for nm³ because 1 L = 10²⁴ nm³. Treat any fitted radii or center spacing as estimates. Reject invalid fits and never extrapolate missing frames.
- [ ] Repeat the tests. Require correct dimensions, time ordering and labels. Save a sample plot with an equal aspect ratio and scale bar. Commit the tested reader and renderer.

## Task 2 — Verify the server and capture a baseline

**Proposed files** — `analysis/morphology/preflight.py`, `FileSaving.py`, `Whole_Cell_Minimal_Cell.py`, `Hook.py`, `Restart_Hook.py`, `tests/test_morphology_log.py`.

- [ ] Test missing binaries, a missing workbook tab, unit conversion and a repeated timestamp at restart. Run `python -m unittest discover -s tests -p 'test_morphology_log.py'` and confirm failure before implementation.
- [ ] Implement `check_runtime(root: Path, dna_root: Path) -> list[str]` for the checks above. Record versions, device visibility, free space and source revision. Verify each subprocess sees the same runtime.
- [ ] Add `write_morphology(properties: dict, time_s: float) -> None` at initialization and after architecture updates in both hooks. Write a separate ordered `morphology.csv` per run. Do not call `updateSA` a second time for logging. It mutates model state. Avoid relying on `restart_files/*.npy` for history since those masks are overwritten.
- [ ] Use columns `time_s,area_nm2,volume_nm3,division_started,radius_nm,half_separation_nm,source`. Use `SA_total` and unrounded `volume * 1e27`. Before division, convert `cyto_radius_nm` from meters to nm and set separation to zero. During division, `divR` and `divH` are already in nm as used in `Division.py`. Plot center spacing as twice the half-separation. Log a small set of timestamped membrane slices to check the lattice independently.
- [ ] Re-run tests and a short unchanged reference job through multiple architecture updates and one checkpoint resume. Verify area equals the lipid plus protein contributions, absolute times increase, and the final slice agrees with the corresponding lattice mask. Record peak memory, disk growth and elapsed time. Commit once checks pass.
- [ ] Complete a reference trajectory before expanding the study. Compare growth and onset of constriction with the paper's reference behavior. Document deviations and distinguish a successful run from physical validation.

## Task 3 — Compare file-defined conditions

**Proposed files** — `Whole_Cell_Minimal_Cell.py`, `ImportInitialConditions.py`, `analysis/morphology/conditions.py`, `analysis/morphology/compare.py`, `tests/test_morphology_conditions.py`.

- [ ] Test a reference-only case, two isolated conditions, duplicate and unknown IDs, inactive IDs, a blank versus an explicit zero, invalid numbers and mismatched restart metadata. Run `python -m unittest discover -s tests -p 'test_morphology_conditions.py'` and confirm failure first.
- [ ] Define `conditions.csv` with `condition_id,met_id,conc_mM` for explicitly supplied overrides. Reserve `reference` for an unchanged run. Each omitted ID inherits its baseline value. Implement `resolve_conditions(path: Path, baseline: dict[str, float]) -> dict[str, dict[str, float]]`. Check the resolved mapping against the active model. Report unsupported inputs before allocating a GPU.
- [ ] Add paired optional arguments `--conditions-file` and `--condition-id` to the fresh-run entry point. With neither supplied, preserve current behavior. In `ImportInitialConditions.initializeMedium`, apply the selected overrides in memory after baseline loading and before reaction construction. Map sheet IDs to internal names by adding the existing `M_` prefix once. Log the effective mapping and a checksum. Keep separate run folders and record condition, replicate, available seeds, software revision, workbook hashes, requested duration and completion status. The DNA seed alone does not control every stochastic process.
- [ ] Implement `compare_runs(run_dirs: list[Path], output: Path) -> None` using the shared frame reader. Run the new test suite with `python -m unittest discover -s tests`. Require an empty override set to match the unmodified baseline mapping and verify that no file or state leaks between conditions. Commit the tested condition reader and comparison tools.
- [ ] Pilot one additional supplied condition. Compare individual time courses on synchronized axes, with no interpolation beyond each run. Report area, volume, radius, center spacing and first recorded onset of division. Mark absent events as unobserved by the end of the run. Use independent single-cell replicates to estimate variability before attributing differences to medium. Choose further replication based on observed variability and available compute.

**Definition of done** — For each input condition, a user can trace one cell's time-labeled slices and quantitative curves to its input record and job status. A comparison figure shows the reference alongside the other trajectories, distinguishes recorded and reconstructed shapes, and identifies incomplete runs. No synthetic demonstration is presented as an environmental prediction.
