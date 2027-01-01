# Simulation configuration

The archived baseline and the identity check use **one extracellular medium**.
Both resolve to the same 52 values. Phase 3C has a separate exploratory
comparison file. The existing run templates still select the original medium.

| File | Purpose |
| --- | --- |
| [reference_medium.csv](reference_medium.csv) | All effective extracellular concentrations in mM, source rows, override eligibility and candidate reactions. Use this table for inspection. |
| [conditions.csv](conditions.csv) | Sparse input for `--conditions-file`. The implicit `reference` inherits every workbook value. The existing `identity_check` explicitly repeats one value and inherits the rest. |
| [phase3c_conditions.csv](phase3c_conditions.csv) | Exploratory `glucose_half` condition. Only extracellular D-glucose changes from 42.78 to 21.39 mM. The reference is implicit. |
| [phase3d_draft.csv](phase3d_draft.csv) | [Local preview](../analysis/morphology/README.md#phase-3d) of proposed sensitivity scenarios. No run schedule. Phase 3C.5 uses its existing inputs. |
| [runs.csv](runs.csv) | Two fresh-run templates for `--runs-file`. One reproduces the corrected baseline duration and DNA seed. The other uses the documented nine-second identity check. These rows do not schedule jobs. |
| [fix02.json](fix02.json) | Settings from the archived 900-second baseline, observed runtime versions and SHA-256 hashes for both solver binaries and the nine model inputs. Use for comparison with a new run manifest. |

The [original workbook](../input_data/initial_concentrations.xlsx) is the
source of truth. Its **Simulation Medium** sheet contains 53 rows.
The loader uses the last acetate entry, giving 52 distinct IDs. The
`sheet_rows` and `candidate_reactions` columns use `|` to separate entries.

- **42 eligible** IDs have a unique source row and a mapped reaction.
- **1 ambiguous** ID, `ac_e`, is retained at its reference value.
- **9 unmapped** IDs, including `chsterol_e`, remain in the reference table.
  The current reaction builder has no supported override for these entries.

Only the sparse file is accepted as a conditions input. The full table includes
rows that cannot be overridden. Intracellular starting values and kinetics
remain in the [original model inputs](../input_data/).

## Check locally

From the repository root, run the following with a new output directory.

```bash
python -m analysis.morphology.conditions config/conditions.csv --output outputs/config_check
```

Both labels should report zero effective changes. The [Phase 3B guide](../analysis/morphology/README.md#phase-3b)
explains how to select one row for a fresh simulation. The run ID, duration,
condition ID and DNA seed must match that row. Other random streams can vary.

The [Phase 2 installer](../scripts/phase2/README.md) and [Conda specification](../scripts/phase2/conda.txt)
define the GPU software environment. The JSON file records the historical
configuration and is not loaded by the simulator.

For Phase 3C, run `python -m analysis.morphology.audit` from the repository
root. See the [study design](../docs/superpowers/specs/2026-12-29-phase3c-glucose-design.md)
and [analysis guide](../analysis/morphology/README.md#phase-3c). The half-reference
value is a sensitivity scenario with no experimental calibration.
