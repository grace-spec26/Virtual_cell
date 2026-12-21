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
