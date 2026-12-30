# Phase 2 installation on a single NVIDIA L40S

The scripts target Linux x86_64, CUDA Toolkit 12.4.1 (nvcc V12.4.131), compute capability 8.9 and Python 3.10. They prepare the software for the repository's default geometry. They do not launch the whole-cell model or install optional FreeDTS.

## Check the prepared server

In a fresh Bash session on the server, run the following from the data disk.

```bash
cd /root/gpufree-data/wcm-phase2/project
source scripts/phase2/activate.sh
python analysis/morphology/preflight.py --host
python analysis/morphology/preflight.py
```

The host check reports free space, driver, GPU and compiler. It compiles and executes a small CUDA kernel. The full check also verifies Python imports, the child interpreter used by the CME process, model files, workbook tabs, shared libraries, Lattice Microbes device visibility and custom LAMMPS styles. It runs a three-particle LAMMPS force check on the GPU. Two zero-step evaluations check group membership, sphere inclusion and additive forces before and after moving particles. Exit code 1 means at least one check failed. A pass establishes software readiness. A separate benchmark is needed to measure memory, storage, runtime and trajectory quality.

The default DNA software directory is `$WCM_HOME/dna/`. Preserve the trailing slash for the model's path concatenation. Keep the environment, build trees and source trees on disk because the runtime links to them. Use a fresh shell to return to the provider's original Python.

## Install on a fresh instance

Use a dedicated data directory outside the repository. Check that the parent is mounted, writable and allows executables. The image must provide Bash, Git, GNU patch, Make, GCC/G++ (tested with 11.4), Conda, the CUDA development toolkit and a compatible NVIDIA driver. The installer uses GitHub and conda-forge. It does not update the driver, system packages or the provider's Python environment.

From a checkout containing the model and its input_data directory, run the following in Bash.

```bash
export WCM_HOME=/root/gpufree-data/wcm-phase2
export CONDA_EXE=/opt/conda/bin/conda
export CUDA_HOME=/usr/local/cuda
bash scripts/phase2/install.sh all
```

The default build uses eight parallel jobs. Override with `JOBS` if needed. The installer pins source revisions and uses version ranges in `conda.txt`. It refuses to replace an unrecognized environment or one created with a different specification. Choose a new dedicated directory if the specification changes.

To resume after a failed stage, run individual stages in this order. Each takes the same form as `bash scripts/phase2/install.sh lm`.

| Stage | Result |
| --- | --- |
| `env` | Isolated Python and build tools under `$WCM_HOME/env` |
| `sources` | Five upstream Git checkouts under `src/` |
| `chain` | Fortran executable linked under `dna/sc_chain_generation/fortran/` |
| `lm` | CUDA Lattice Microbes with Python bindings and global reaction and transition matrices |
| `odecell` | ODECell built against the same interpreter |
| `lammps` | LAMMPS with btree extensions, MPI, OpenMP and Kokkos CUDA for Ada |
| `btree` | Newly linked executable and model directory under `dna/btree_chromo/` |

The optional `configure-lammps` stage checks CMake configuration without compiling LAMMPS. The installer copies the chromosome extensions into its dedicated LAMMPS checkout. It links against the local shared library and ignores the binary bundled with btree. Run the full preflight after individual stages.

## Updating an existing Phase 2 build

For a host with the sphere correction already installed, the chromosome topology correction only needs the `btree` stage followed by the full preflight. Run it with the solver stopped. The stage applies `btree-angles.patch` to the build copy, restores the penultimate interior angle on the daughter strand, and reserves space for both junctions. It checks the unreplicated ring and the replication state from the original 576 s frame before linking the driver. No medium, seed or force coefficients change.

Use a fresh run directory. Check the topology and actual backbone distances in each saved frame, including the update launched at 572 s and loaded at 576 s. Report transient FENE warnings separately from saved bonds at or above the 51 Å limit.

With the solver stopped and the pinned sources available, run these commands from the project root on the GPU host.

```bash
bash scripts/phase2/install.sh lammps
bash scripts/phase2/install.sh btree
source scripts/phase2/activate.sh
python analysis/morphology/preflight.py
```

The pinned LAMMPS sphere has no Kokkos region interface. The installer patches the custom `addforce/kk` extension to evaluate membership using the host region when that interface is absent. The force kernel still runs on the GPU. The standalone btree driver also finalizes Kokkos before MPI shutdown. The installer works from pristine extensions and a build copy of the driver so that a repeat installation applies each change once.

The force check exercises the region matcher in isolation. For a trajectory, also check for solver errors, rescue copies and missing chromosome outputs. A running main process alone cannot confirm that the chromosome helper completed.

## Isolated fork-aware anchor build

On a prepared Phase 2 host, run this from the project root. Keep the existing `input_data` directory available for the seeded regression.

```bash
JOBS=3 bash scripts/phase2/install.sh btree-guard
```

The stage prints a fresh driver path under `$WCM_HOME/build/fork-guard-*/btree/apps/`. It retains the angle and shutdown fixes, runs the topology and placement regressions, and leaves the installed driver and symlinks alone. The standard `btree` and `all` stages still build the reference solver. Record the isolated binary hash as a distinct solver version for any new study.

The guard uses the pinned model's angle-dependent pair exclusions. At a branch in the type-1 backbone, it identifies pairs of neighbors without a connecting angle. Either endpoint would expose the other to the large anchor interaction. After the normal seeded draws, the guard moves only conflicting initial anchors. It translates each anchor and hinge together to the nearest available sites in the same binding region, preferring the extrusion direction on ties. It preserves the initial spacing and consumes no random draws. If no placement fits, the driver raises an error. Check for missing outputs and rescue copies in any whole-cell run.

This changes the placement rule, so later trajectories can diverge even with identical seeds and coefficients. Keep original outputs intact and compare conditions using the same solver version.

### Reference replay at 404 s

The L40S replay used the saved input to the update launched at 400 s (step 8,000,000), seed 823 and the original loop and Brownian parameters. The initial pair 29746–29752 shifted to 29747–29753. All other 102 initial pairs matched. All ten cycles and both 5,000-step topoisomerase intervals completed with matching bond and angle tables.

| Endpoint check | Archived | Fork-aware |
|---|---:|---:|
| Printed overstretch warnings | 89 before suppression | 0 without suppression |
| Saved bonds at or above 51 Å | 2 | 0 |
| Longest of 59,489 backbone bonds | 67.94 Å | 44.00 Å |

The replay still emitted 36 special-bonds configuration advisories. GPU coordinates diverged during initial relaxation, before anchor placement. This result validates one update. A full trajectory needs its own quality audit, and the original failed frame remains flagged.

## Compatibility notes

ODECell ships generated C that references a Python API removed before 3.10. The installer rebuilds that extension from the supplied Cython source in a separate build directory. It uses Cython 0.29.37 on the tested host and PyCVODES 0.15.0. The Python dependencies for this runtime come from Conda. The ODECell wheel is installed with `--no-deps`, so `pip check` reports its legacy Cython 0.29.4 pin and missing Jupyter, jupyter-contrib-nbextensions, Escher, Markdown, plotnine and SBtab. The preflight tests the imports used by the model. ODECell tutorial notebooks are outside this setup.
