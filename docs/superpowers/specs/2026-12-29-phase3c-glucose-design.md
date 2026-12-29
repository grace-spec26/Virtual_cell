# Phase 3C — Syn3A growth and membrane expansion at two glucose levels

**Study question.** Over 900 simulated seconds, how does halving extracellular glucose change the modeled membrane area of a single cell and the timing of its first visible grid expansion? Either outcome can change independently. This is an exploratory model comparison. It cannot establish a physiological glucose threshold, biomass growth or doubling time.

## Approaches and scope

The selected approach varies glucose alone. This isolates one input and limits the first pilot to two fresh runs. A measured medium would answer a different question about a particular environment and needs its composition and provenance. A multi-factor screen would cost more and complicate attribution. Defer both until the single-factor comparison passes its checks.

The proposed half-reference level is a simple sensitivity test. It has no experimental calibration. Keep each medium static throughout one fresh run.

| Condition | Extracellular D-glucose | Other 51 values | Source |
| --- | ---: | --- | --- |
| `reference` | 42.78 mM | Original | Implicit workbook reference |
| `glucose_half` | 21.39 mM | Original | Exploratory 0.5 × reference |

Use separate study copies of [the configuration files](../../../config/README.md). The entire sparse conditions file for the proposed comparison is shown below. Preserve the identity fixture separately.

```csv
condition_id,met_id,conc_mM
glucose_half,glc__D_e,21.39
```

Use the existing runs file schema. Give every attempt a distinct run ID, condition, replicate number, duration, DNA seed and source reference. Choose and record distinct DNA seeds before launching, alternate condition order across replicate blocks and save initial count hashes. Other random streams remain uncontrolled. Treat cells as independent observations. No restart, medium switch or tuning based on observed growth.

## Execution and decisions

1. **Local checks.** Require exactly the glucose difference above. Verify the nine model inputs against [fix02](../../../config/fix02.json). Keep kinetics, intracellular initialization rules, timestep, membrane model, FENE settings and corrected topology unchanged. Freeze one software revision for both conditions. Require the topology test and both solver binary hashes on the server.
2. **Short check.** Run one fresh cell per condition for 12 simulated seconds. Require the first ODE build to verify all 62 bindings across 43 extracellular IDs. Compare by metabolite, reaction and parameter. Only `glc__D_e / GLCpts4 / Sub1` should differ. Require complete counts, readable membrane grids, at least two completed chromosome loads and finished solver jobs. The previous nine-second identity check covered the reference concentration only.
3. **Pilot.** Run one new 900-second cell per condition. Use the same code, GPU environment and output schedule. Archive the manifest, resolved medium, bindings, logs, counts, lattice data and chromosome files with checksums. The archived corrected run serves as a regression test. Exclude it from the comparison.
4. **Variability.** If both pilots pass quality review, extend to three independent cells per condition, including valid pilots. Address technical failures before proceeding. Retain and report all attempts, including failures. Select further replication from observed variability and a scientifically meaningful effect size. Treat the first six cells as descriptive.

## Measurements and quality checks

- **Primary outcome.** For each cell compute `100 × (SA_total[900] / SA_total[0] − 1)` at the exact recorded times. Report the difference in percentage points, lower glucose minus reference. Use individual values in the pilot and group medians and ranges with replication. Leave missing endpoints missing.
- **Visible expansion.** Extract time-stamped membrane masks from the existing `MinCell.lm` site frames. Require both an increased integer grid radius in the architecture log and a changed mask. Report the last unchanged and first changed times. Record no event through 900 s as right-censored. Mark missing evidence separately. Preserve observed masks apart from estimates reconstructed from counts.
- **Secondary outcomes.** Plot area, lipid and protein contributions, volume and continuous radius. Check that the area components sum to the total. Track replication onset and any constriction separately. Use common timestamps and equal spatial scales for cross-sections. Avoid interpreting pre-division radius and volume as independent confirmation of growth because they derive from area.
- **Numerical quality.** Follow the [Phase 3 audit rules](../plans/2026-12-29-phase3-file-driven-media.md#task-3--capture-geometry-and-check-numerical-quality). Separate routine configuration messages from bond overstretch, count affected updates and suppression, and inspect saved bonds. Flag transient warnings and show whether conclusions depend on flagged cells. Quarantine solver failures, rescue events, invalid saved geometry, incomplete trajectories and failed input checks. Never discard a valid cell solely because its membrane did not expand.

Regression targets from local archives are 10 unchanged membrane frames for Phase 3B and a change from 9,026 to 9,842 membrane sites between 855 and 856 s for the corrected baseline. The baseline area rose from 506,551 to 556,643 nm² (+9.89%). Fresh cells may differ.

## Outputs and cost

Produce `cells.csv`, `conditions_summary.csv`, a quality report and synchronized trajectories with side-by-side membrane masks. Show every cell and report attempted, valid, flagged and excluded counts by condition. Keep generated data outside Git.

At the historical ¥3.08/hour and 8.1 hours per 900-second run, the pilot needs about 16.2 GPU hours (¥50). Six runs including the pilots need about 48.6 hours (¥150). These are compute estimates. Budget separately for short checks, startup, transfers, storage and slow runs. Plan for roughly 4 GB raw per full run and verify available local space before copying a batch.

Obtain a fresh spending limit before rental. Verify the provider shutdown timer before each simulation, reserve transfer time, check backups and confirm shutdown after each session. This design authorizes no compute or server changes.
