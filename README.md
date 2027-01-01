# Virtual Cell · Syn3A 4DWCM

This repository builds on the [Luthey-Schulten Lab's Minimal Cell 4DWCM](https://github.com/Luthey-Schulten-Lab/Minimal_Cell_4DWCM).
It includes the original model inputs, a single-cell morphology viewer, a local
medium-file validator and a Linux installer for the corrected chromosome solver.

| Goal | Environment | Start here |
| --- | --- | --- |
| View a synthetic cell or replay a saved trajectory | Python 3.11 on macOS, CPU only | [Local setup](#local-setup) |
| Check a Phase 3A medium CSV against the reference inputs | Same local environment | [Validate a medium file](#validate-a-medium-file) |
| Audit and compare archived cells | Same local environment with h5py | [Phase 3C analysis](analysis/morphology/README.md#phase-3c) |
| Preview Phase 3D media and review pilot ATP trajectories | Same local environment with pandas and h5py | [Phase 3D local preparation](analysis/morphology/README.md#phase-3d) |
| Generate a new 4DWCM trajectory | Linux x86_64, NVIDIA L40S, CUDA 12.4.1, Python 3.10 | [GPU setup](#gpu-setup) |

Clone the repository on the machine you plan to use. Run the commands from the
repository root so the scripts can find [input_data](input_data/).

```bash
git clone https://github.com/grace-spec26/Virtual_cell.git
cd Virtual_cell
```

## Simulation configuration

[All 52 extracellular concentrations](config/reference_medium.csv) are listed in
mM with their workbook rows and override eligibility. The [configuration guide](config/README.md)
links the Phase 3B inputs, the corrected baseline settings and the software environment.

## Local setup

Use a Python 3.11 Conda environment. NumPy and SciPy support the geometry
calculations, Matplotlib draws the plots, and openpyxl reads the reference
workbooks. No CUDA installation or remote server is needed.

```bash
conda create -n cell_morph -c conda-forge python=3.11 numpy scipy matplotlib pandas h5py openpyxl=3.1.5
conda activate cell_morph
python -m unittest discover -s tests
```

If you already have this environment, skip creation. With multiple Conda
installations, use `conda info --envs` and activate the full environment path
if its name is missing. The loader tests use pandas. Integration tests skip when
Lattice Microbes (`pySTDLM`) or ODECell and libSBML are unavailable.

### View cell morphology

Run `python run_morphology_demo.py` in a graphical session for a **synthetic**
growth and division example. For a saved 4DWCM run, copy its
`counts_and_fluxes.csv` to the path below or substitute your own file.

```bash
mkdir -p outputs
python analysis/morphology/replay.py Data/cell_01/counts_and_fluxes.csv -o outputs/cell_01.png
```

Add `--show` for an interactive slider. The viewer estimates a continuous
outline from surface area and volume. It cannot establish when a discrete
membrane grid first expanded. See the [viewer guide](analysis/morphology/README.md)
for a self-contained CSV example, units and supported formats.

### Validate a medium file

```bash
python -m analysis.morphology.conditions analysis/morphology/examples/identity.csv --output outputs/phase3a_check
```

Choose a new output directory each time. The identity check should report
zero effective changes for both conditions. The validator reads the original
workbooks and SBML model and writes CSV reports. Phase 3A does **not** pass
overrides into a running simulation. The [CSV guide](analysis/morphology/README.md)
describes the required fields, units and validation rules.

### Compare archived cells

Run `python -m analysis.morphology.audit` to check the nine original input
hashes and the one-field glucose contrast. The [Phase 3C guide](analysis/morphology/README.md#phase-3c)
covers numerical quality checks, per-cell results and synchronized plots.
These commands run locally and never start simulations.

## GPU setup

The [Phase 2 installer](scripts/phase2/README.md) targets a single NVIDIA
L40S (48 GB, compute capability 8.9) on Linux x86_64. The host needs the following.

- A compatible NVIDIA driver, `nvidia-smi` and CUDA Toolkit 12.4.1 including
  `nvcc` V12.4.131. A CUDA runtime alone lacks the compiler.
- Bash, Git, GNU patch, Make, GCC and G++ (tested with 11.4), Conda with
  libmamba, and access to GitHub and conda-forge.
- A persistent writable disk that permits execution. Use a dedicated absolute
  `WCM_HOME` outside the checkout with an existing parent and no spaces, dots
  or symlinks. Keep the source and build directories for runtime linking.

The installer creates a separate Python 3.10 environment. The
[Conda specification](scripts/phase2/conda.txt) lists the scientific packages
and build tools, including NumPy 1.23, SciPy 1.10, pandas 1.5, HDF5, PyCVODES,
libSBML, CMake, Open MPI and GNU Fortran. The [build script](scripts/phase2/install.sh)
pins Lattice Microbes, ODECell, sc_chain_generation, LAMMPS with Kokkos CUDA,
and btree_chromo_gpu. It applies the chromosome topology and runtime fixes
in the build tree and leaves the original 4DWCM parameter files unchanged.
[FreeDTS](https://github.com/weria-pezeshkian/FreeDTS) is optional and excluded
from the default geometry setup.

In a fresh Bash shell, adapt these example paths to your server. Run
`install.sh all` once for a new build. It runs host and full preflight checks.

```bash
export WCM_HOME=/root/gpufree-data/wcm-phase2
export CONDA_EXE=/opt/conda/bin/conda
export CUDA_HOME=/usr/local/cuda
bash scripts/phase2/install.sh all
```

For each working session, set the same `WCM_HOME` and `CUDA_HOME`, then run

```bash
source scripts/phase2/activate.sh
python analysis/morphology/preflight.py
```

Preflight checks Python imports, model inputs, CUDA execution and custom
LAMMPS forces. It does not launch a whole-cell simulation. See the
[Phase 2 guide](scripts/phase2/README.md) for individual build stages,
existing installations and known ODECell package metadata warnings.

### Run the model

After preflight passes, use a fresh output name without dots. This example
runs on GPU 0 and writes to `Data/cell_01/`. Preserve the trailing slash in
the DNA software path.

```bash
python Whole_Cell_Minimal_Cell.py -od cell_01 -t 1200 -cd 0 -drs 13 -dsd "$WCM_HOME/dna/"
```

| Argument | Meaning |
| --- | --- |
| `-od`, `--outputDir` | Run directory name under `Data/` |
| `-t`, `--simTime` | Simulated time in seconds |
| `-cd`, `--cudaDevices` | GPU index for Lattice Microbes |
| `-dsd`, `--dnaSoftwareDirectory` | Parent of `btree_chromo/` and `sc_chain_generation/` |
| `-drs`, `--dnaRngSeed` | Chromosome random seed modifier |
| `-wd`, `--workingDirectory` | Project root, defaults to the current directory |

For **Phase 3B**, append the following pair of flags to a fresh run with a
unique output name to check the reference through the file-driven path.

```bash
--conditions-file analysis/morphology/examples/identity.csv --condition-id identity_check
```

A changed medium also needs a source or a study manifest. See the
[Phase 3B instructions](analysis/morphology/README.md#phase-3b) for the
complete command, solver checks and binding reports. File-driven runs
require a fresh start and cannot be restarted.

For legacy runs, keep the entire run directory for restarts. Use
[Restart_Whole_Cell_Minimal_Cell.py](Restart_Whole_Cell_Minimal_Cell.py) with
the existing run name and matching solver settings. For a completed run,
`-t` specifies additional simulated seconds. Back up `Data/` and `outputs/`
separately since Git ignores both directories.

## Descriptions of Simulation Files

| File Name | Description |
|-----------|-------------|
|```input_data/``` | Directory containing initial conditions, kinetic parameters, and other data used to initialize the whole-cell model. |
| ``` Communicate.py ``` | Procedures used to communicate counts of molecules between different methodologies. For example, extraction of enzyme counts from RDME to use in rates of ODE reactions. |
| ``` Diffusion.py ``` | Sets the diffusion rules for all molecules that are put into the RDME lattice. |
| ``` Division.py ``` | Updates cell morphology and particle positions on the RDME lattice during cell division. |
| ``` FileSaving.py ``` | Records the cell state and generates restart files. |
| ```FreeDTS_functions.py``` | Defines set of functions used to interpret output files of membrane shapes from FreeDTS. |
| ``` GIP_rates.py ``` | Contains functions for rate equations of genetic information processing reactions. |
| ``` Growth.py  ``` | Updates cell morphology and particle positions on the RDME lattice as the cell grows spherically. |
| ``` Hook.py ``` | IMPORTANT Defines main algorithm used when interrupting the RDME solver. Includes executing all other simulations methods and calling functions to communicate between the methods. |
| ``` ImportInitialConditions.py ``` | Loads initial condition data into initialize the system. |
| ``` InitRdmeDna.py ``` | Creates an initial condition chromosome configuration using ```sc_chain_generation``` and communicates the structure to the RDME lattice. |
| ``` Integrate.py ``` | Runs the ODE integrator for metabolism. |
| ``` LatticeFunctions.py ``` | Defines functions used in communication to manipulate the RDME lattice. |
| ``` MC_CME.py ``` | Creates and runs the global CME simulation for tRNA charging and transcription. |
| ``` MC_RDME_initialization.py ``` | Initializes RDME simulation including site types and reactions. |
| ``` RegionsAndComplexes.py ``` | Initializes shapes of cell regions (e.g. membrane and cytoplasm) onto the RDME lattice. |
| ```Restart_Hook.py``` | Modified version of ```Hook.py``` that is used for simulations that have been restarted. |
| ```Restart_MC_RDME_initialization.py``` | Constructs a whole-cell simulation from the last recorded cell state of a preexisting simulation. |
| ```Restart_Whole_Cell_Minimal_Cell.py``` | Executable for restarting simulations. |
| ``` RibosomesRDME.py ``` | Updates excluded volume of ribosomes so that the ribosomes lattice sites follow the center of mass particle. |
| ``` Run_CME.py ``` | Executable file for global CME. |
| ``` Rxns_CME.py ``` | Defines set of reactions simulated in the global CME. |
| ``` Rxns_ODE.py ``` | Defines set of reactions simulated using deterministic ODEs. |
| ``` Rxns_RDME.py ``` | Defines set of reactions simulated on the RDME lattice. |
| ``` SpatialDnaDynamics.py ``` | Procedures for running ```btree_chromo``` and updating the chromosome state on the RDME lattice. |

## Simulation Files and Input Data by Model Component

| Model Component | Simulation Files | Input Data |
|---------------|-------------|-------------|
|RDME - Reaction-Diffusion Master Equation| ``` MC_RDME_initialization.py ```, ``` Rxns_RDME.py ```, ``` Diffusion.py ```, ```RegionsAndComplexes.py```, ```RibosomesRDME.py```, ```InitRdmeDna.py``` | ``` oneParamMulder-local_min.json ```, ``` LargeSubunit.xlsx ```|
|CME - Chemical Master Equation|``` MC_CME.py ```, ``` Run_CME.py ```, ``` Rxns_CME.py ``` | ``` kinetic_params.xlsx ```|
|ODE - Ordinary Differential Equations| ``` Rxns_ODE.py ```, ```Integrate.py```| ``` kinetic_params.xlsx ```, ``` protein_metabolites.xlsx ```, ``` Syn3A_updated.xml ```|
|BD (DNA) - Brownian Dynamics of DNA| ``` InitRdmeDna.py ```, ``` SpatialDnaDynamics.py ```| ``` in_BD_lengths_LAMMPS_test.txt ```, ``` loop_params.txt ```, ``` syn3A.gb ```|


## Connectivity of 4DWCM Python Modules

![plot](./4DWCM_Dependency.png)
