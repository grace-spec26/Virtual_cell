"""Check the Phase 2 runtime without importing the model or starting a trajectory."""

import argparse
from importlib import metadata
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile


ROOT = Path(__file__).resolve().parents[2]
HOME = Path(os.environ.get("WCM_HOME", "/root/gpufree-data/wcm-phase2"))
WORKBOOKS = {
    "initial_concentrations.xlsx": ("Simulation Medium", "Intracellular Metabolites", "Comparative Proteomics"),
    "kinetic_params.xlsx": ("Central", "Cofactor", "Lipid", "Nucleotide", "Transport",
                            "tRNA Charging", "Diffusion Coefficient", "Non-Random-Binding Reactions",
                            "Other-Random-Binding"),
    "protein_metabolites.xlsx": ("protein metabolites",),
    "LargeSubunit.xlsx": ("reactions", "parameters"),
}
INPUTS = ("syn3A.gb", "Syn3A_updated.xml", "oneParamMulder-local_min.json",
          "in_BD_lengths_LAMMPS_test.txt", "loop_params.txt")
MODULES = ("Whole_Cell_Minimal_Cell", "Run_CME", "MC_CME", "MC_RDME_initialization",
           "Communicate", "Diffusion", "Division", "FileSaving", "FreeDTS_functions",
           "GIP_rates", "Growth", "Hook", "ImportInitialConditions", "InitRdmeDna", "Integrate",
           "LatticeFunctions", "RegionsAndComplexes", "RibosomesRDME", "Rxns_CME", "Rxns_ODE",
           "Rxns_RDME", "SpatialDnaDynamics")
IMPORTS = (
    "import numpy, scipy, pandas, Bio, openpyxl, h5py, libsbml, matplotlib.pyplot",
    "from pycvodes import integrate_adaptive, integrate_predefined",
    "from lm import GillespieDSolver, IntMpdRdmeSolver",
    "from jLM.RDME import File, Sim; from jLM.RegionBuilder import RegionBuilder; from jLM.Solvers import makeSolver",
    "from pyLM import CME; import pySTDLM.PostProcessing",
    "from odecell import modelbuilder, solver",
)
KERNEL = """
#include <cuda_runtime.h>
__global__ void test(int *out) { *out = 42; }
int main() {
    int *out, value = 0;
    if (cudaMalloc(&out, sizeof(int)) != cudaSuccess) return 1;
    test<<<1, 1>>>(out);
    if (cudaMemcpy(&value, out, sizeof(int), cudaMemcpyDeviceToHost) != cudaSuccess) return 2;
    cudaFree(out);
    return value == 42 ? 0 : 3;
}
"""


def target_errors(gpu: str, nvcc: str) -> list[str]:
    errors = []
    if not re.fullmatch(r"NVIDIA L40S,\s*8\.9", gpu.strip()):
        errors.append(f"Expected one NVIDIA L40S with compute capability 8.9, saw {gpu!r}")
    if not re.search(r"\bV12\.4\.131\b", nvcc):
        errors.append("Expected CUDA 12.4.1 (nvcc V12.4.131)")
    return errors


def input_errors(root: Path) -> list[str]:
    errors = []
    data = root / "input_data"
    paths = [root / f"{module}.py" for module in MODULES] + [data / name for name in INPUTS]
    for path in paths:
        if not path.is_file() or not path.stat().st_size:
            errors.append(f"Missing or empty file {path}")
    for name, required in WORKBOOKS.items():
        try:
            with ZipFile(data / name) as book:
                xml = ElementTree.fromstring(book.read("xl/workbook.xml"))
            sheets = {sheet.get("name") for sheet in xml.findall(".//{*}sheet")}
            for sheet in required:
                if sheet not in sheets:
                    errors.append(f"{name} missing sheet {sheet!r}")
        except (OSError, KeyError, BadZipFile, ElementTree.ParseError) as exc:
            errors.append(f"Cannot read {name} ({exc})")
    return errors


def probe(errors, *args):
    try:
        result = subprocess.run(args, text=True, capture_output=True, timeout=90, check=True)
        return result.stdout.strip()
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout).strip()[-500:]
        label = args[2] if args[1:2] == ("-c",) else args[0]
        errors.append(f"{label} failed ({exc.returncode}) {detail}")
    except (OSError, subprocess.TimeoutExpired) as exc:
        errors.append(f"{args[0]} unavailable ({exc})")
    return ""


def dna_errors(dna_root: Path) -> list[str]:
    errors = []
    for name in ("sc_chain_generation/fortran/gen_sc_chain", "btree_chromo/build/apps/btree_chromo"):
        exe = dna_root / name
        if not exe.is_file() or not os.access(exe, os.X_OK):
            errors.append(f"Missing executable {exe}")
        elif "not found" in probe(errors, "ldd", str(exe)):
            errors.append(f"Unresolved shared libraries for {exe}")
    model = dna_root / "btree_chromo/LAMMPS_DNA_model_kk"
    if not (model / "lmp.DNA_physical_params").is_file():
        errors.append(f"Missing model files under {model}")
    return errors


def host_errors() -> list[str]:
    errors = []
    print(f"{platform.system()} {platform.machine()} | Python {platform.python_version()} | {sys.executable}")
    if (platform.system(), platform.machine()) != ("Linux", "x86_64"):
        errors.append("Expected Linux x86_64")
    if sys.version_info[:2] != (3, 10):
        errors.append("Expected Python 3.10")
    child = shutil.which("python")
    if not child or Path(child).resolve() != Path(sys.executable).resolve():
        errors.append("The python command for child processes must match this interpreter")
    for tool in ("git", "make", "gcc", "g++"):
        if not shutil.which(tool):
            errors.append(f"Missing {tool}")
    gpu = probe(errors, "nvidia-smi", "--query-gpu=name,compute_cap", "--format=csv,noheader")
    compiler = probe(errors, "nvcc", "--version")
    print(gpu, compiler.split("release")[-1].strip().partition("\n")[0])
    if gpu:
        print("Driver, GPU memory", probe(errors, "nvidia-smi", "--query-gpu=driver_version,memory.total",
                                          "--format=csv,noheader"))
    target = target_errors(gpu, compiler)
    errors.extend(target)
    try:
        print(f"{HOME} | {shutil.disk_usage(HOME).free / 2**30:.1f} GiB free")
        with tempfile.TemporaryDirectory(dir=HOME) as temp:
            if not target:
                source = Path(temp) / "probe.cu"
                binary = Path(temp) / "probe"
                source.write_text(KERNEL)
                before = len(errors)
                probe(errors, "nvcc", "-arch=sm_89", str(source), "-o", str(binary))
                if len(errors) == before:
                    probe(errors, str(binary))
                    if len(errors) == before:
                        print("CUDA kernel passed on device 0")
    except OSError as exc:
        errors.append(f"Cannot use WCM_HOME ({exc})")
    return errors


def lammps_errors(help_text: str) -> list[str]:
    features = set(help_text.split())
    required = ("KOKKOS", "polytorsion", "polytorsionend", "brownian/kk", "addforce/kk")
    return [f"Missing LAMMPS feature {style}" for style in required if style not in features]


def report_versions(root: Path):
    if (root / ".git").exists():
        revision = probe([], "git", "-C", str(root), "rev-parse", "HEAD")
    elif (root / "WCM_REVISION").is_file():
        revision = (root / "WCM_REVISION").read_text().strip()
    else:
        revision = "unknown"
    print(f"Model at {root} | revision {revision}")
    versions = []
    for package in ("jLM", "odecell", "pycvodes", "Cython", "numpy", "pandas", "scipy", "biopython"):
        try:
            versions.append(f"{package} {metadata.version(package)}")
        except metadata.PackageNotFoundError:
            versions.append(f"{package} unavailable")
    print(" | ".join(versions))


def check_runtime(root: Path, dna_root: Path) -> list[str]:
    errors = host_errors() + input_errors(root) + dna_errors(dna_root)
    report_versions(root)
    for statement in IMPORTS:
        probe(errors, sys.executable, "-c", statement)
    devices = probe(errors, "lm", "--list-devices")
    if devices and '0:n="NVIDIA L40S"' in devices:
        print("Lattice Microbes sees the L40S as CUDA device 0")
    elif shutil.which("lm"):
        errors.append("Lattice Microbes did not report the L40S as CUDA device 0")
    help_text = probe(errors, "lammps", "-h")
    if help_text:
        print(help_text.splitlines()[0])
        errors.extend(lammps_errors(help_text))
        # An empty input never reaches the custom addforce/kk region matcher.
        check = ROOT / "scripts/phase2/check_addforce.in"
        output = probe(errors, "lammps", "-k", "on", "g", "1", "-sf", "kk",
                       "-log", "none", "-in", str(check))
        if "Sphere force check passed" not in output:
            errors.append("LAMMPS did not complete the sphere force check")
        else:
            print("Sphere force check passed")
    elif shutil.which("lammps"):
        errors.append("No LAMMPS help output")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--dna-root", type=Path, default=HOME / "dna")
    parser.add_argument("--host", action="store_true", help="Only check the host, Python and CUDA")
    args = parser.parse_args()
    errors = host_errors() if args.host else check_runtime(args.root, args.dna_root)
    for message in errors:
        print(f"FAIL  {message}")
    print(f"{len(errors)} failure(s)" if errors else "PASS  " + ("host" if args.host else "full preflight"))
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
