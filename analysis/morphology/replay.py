"""Replay one Syn3A geometry log or a 4DWCM counts_and_fluxes.csv file."""

import argparse
import csv
from dataclasses import dataclass
from math import acos, isclose, isfinite, pi, sqrt
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class Frame:
    time_s: float
    area_nm2: float
    volume_nm3: float
    division_started: bool
    radius_nm: float
    half_separation_nm: float
    source: str
    lipid_nm2: float | None = None
    protein_nm2: float | None = None
    from_counts: bool = False


def number(value, name):
    try:
        n = float(value)
    except ValueError:
        raise ValueError(f"invalid {name}: {value!r}") from None
    if not isfinite(n) or n < 0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return n


def recorded(row):
    fields = ("time_s", "area_nm2", "volume_nm3", "radius_nm", "half_separation_nm")
    t, area, volume, r, h = (number(row[k], k) for k in fields)
    flag = row["division_started"].lower()
    if flag not in ("true", "false", "1", "0") or not row["source"]:
        raise ValueError("expected a boolean division_started and a nonempty source")
    dividing = flag in ("true", "1")
    if min(area, volume, r) <= 0 or h > r or (h and not dividing):
        raise ValueError("invalid radius or half-separation for the given phase")

    # During constriction updateSA can hold the previous geometry until the
    # next 5e-15 m² (= 5000 nm²) area increment. Preserve the logged shape.
    tolerance = 5000 if dividing else 1
    if not isclose(area, 4*pi*r*(r+h), abs_tol=tolerance, rel_tol=1e-5):
        raise ValueError("area_nm2 disagrees with the logged geometry")
    if not isclose(volume, 2*pi/3*(r+h)**2*(2*r-h), abs_tol=1, rel_tol=1e-5):
        raise ValueError("volume_nm3 disagrees with the logged geometry")
    return Frame(t, area, volume, dividing, r, h, row["source"])


def estimated(t, area, stored_volume, lipid, protein):
    if min(area, stored_volume) <= 0 or not isclose(area, lipid + protein):
        raise ValueError("expected positive Volume and SA_total = SA_lipid + SA_ptn")

    # Communicate.updateSA truncates liters * 1e21. One liter is 1e24 nm³.
    volume = stored_volume * 1000
    sphere_r = sqrt(area / (4*pi))
    sphere_v = area * sphere_r / 3
    if not isfinite(sphere_v) or not isfinite(volume):
        raise ValueError("area or volume outside representable range")

    # At fixed area, with x = h/R, V/V_sphere = (2-x)*sqrt(1+x)/2.
    # This decreases monotonically from 1 to 1/sqrt(2) for touching lobes.
    # Use the simplest shape consistent with truncation of the stored volume.
    if volume > sphere_v or volume + 1000 < sphere_v / sqrt(2):
        raise ValueError("area and volume cannot describe overlapping spheres")
    if volume + 1000 >= sphere_v:
        x = 0.0
    elif volume <= sphere_v / sqrt(2):
        x = 1.0
    else:
        ratio = volume / sphere_v
        x = brentq(lambda u: (2-u)*sqrt(1+u)/2 - ratio, 0, 1)
    r = sphere_r / sqrt(1+x)
    return Frame(t, area, volume, x > 0, r, x*r, "estimated", lipid, protein, from_counts=True)


def counts_frames(header, rows):
    fields = ("SA_total", "Volume", "SA_lipid", "SA_ptn")
    data = {}
    for row in rows:
        if not row or row[0] not in fields:
            continue
        if row[0] in data or len(row) != len(header):
            raise ValueError(f"line {rows.line_num}: duplicate or incomplete {row[0]}")
        data[row[0]] = row
    missing = set(fields) - data.keys()
    if missing:
        raise ValueError(f"missing counts: {', '.join(sorted(missing))}")
    for i, time in enumerate(header[1:], 1):
        try:
            yield estimated(number(time, "time_s"), *(number(data[k][i], k) for k in fields))
        except ValueError as exc:
            raise ValueError(f"column {i+1} ({time} s): {exc}") from exc


def geometry_frames(header, rows):
    required = {"time_s", "area_nm2", "volume_nm3", "division_started",
                "radius_nm", "half_separation_nm", "source"}
    if not required.issubset(header):
        raise ValueError(f"missing fields: {', '.join(sorted(required.difference(header)))}")
    for row in rows:
        if not row:
            continue
        if len(row) != len(header):
            raise ValueError(f"line {rows.line_num}: wrong column count")
        try:
            yield recorded(dict(zip(header, (v.strip() for v in row))))
        except ValueError as exc:
            raise ValueError(f"line {rows.line_num}: {exc}") from exc


def read_frames(path: Path) -> list[Frame]:
    """Accept the compact geometry schema or the wide WCM species-by-time CSV."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        header = [s.strip() for s in next(rows, [])]
        if not header or len(set(header)) != len(header):
            raise ValueError("missing or duplicate CSV headers")
        reader = counts_frames if header[0] == "Time" else geometry_frames
        frames = list(reader(header, rows))
    if not frames:
        raise ValueError("no frames in input")
    for a, b in zip(frames, frames[1:]):
        if b.time_s <= a.time_s:
            raise ValueError(f"times must strictly increase at {b.time_s:g} s")
        if b.source != a.source:
            raise ValueError("mixed sources in one trajectory")
    return frames


INK = "#14334A"
MUTED = "#49667A"
TEAL = "#00796E"
PAPER = "#F5F9FA"


def provenance(frame):
    if frame.from_counts:
        return "Estimated from 4DWCM counts"
    if frame.source.lower() == "fixture":
        return "Synthetic fixture  /  illustrative geometry"
    return f"Geometry CSV  /  {frame.source}"


def draw_slice(ax, frame, extent):
    """Trace the exposed arcs of the two lobes in the central y–z plane."""
    r, h = frame.radius_nm, frame.half_separation_nm
    angle = acos(-h/r)
    theta = np.linspace(-angle, angle, 361)
    z = h + r*np.cos(theta)
    y = r*np.sin(theta)
    ax.fill(np.r_[z, -z], np.r_[y, -y], facecolor="#A5E4DB", edgecolor=TEAL,
            linewidth=2, joinstyle="round")
    ax.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
    ax.set_axis_off()
    ax.plot([-100, 100], [-.83*extent]*2, color=INK, lw=2.2, solid_capstyle="butt")
    ax.text(0, -.87*extent, "200 nm", ha="center", va="top", fontsize=9, color=MUTED)


def field_radius(frames):
    # Reserve room for the scale bar even for an all-spherical trajectory.
    return max(150, max(max(f.radius_nm + f.half_separation_nm, 1.4*f.radius_nm)
                        for f in frames) * 1.10)


def summary_figure(frames):
    fig = plt.figure(figsize=(14, 7.4), facecolor=PAPER)
    fig.text(.05, .91, "Syn3A   /   Single-cell morphology", color=INK, size=21, weight="bold")
    fig.text(.05, .86, provenance(frames[0]), color=TEAL, size=12, parse_math=False)
    fig.text(.95, .91, f"{len(frames)} samples" if len(frames) != 1 else "1 sample",
             ha="right", color=MUTED, size=12)

    times = np.array([f.time_s/60 for f in frames])
    series = [
        ("Surface area", "µm²", [f.area_nm2/1e6 for f in frames], TEAL),
        ("Volume", "aL", [f.volume_nm3/1e6 for f in frames], "#4169A4"),
        ("Lobe radius", "nm", [f.radius_nm for f in frames], "#8553A5"),
        ("Center spacing", "nm", [2*f.half_separation_nm for f in frames], "#BE5626"),
    ]
    charts = fig.add_gridspec(1, 4, left=.065, right=.965, bottom=.52, top=.765, wspace=.37)
    for slot, (title, units, values, color) in enumerate(series):
        ax = fig.add_subplot(charts[slot], facecolor=PAPER)
        ax.set_title(f"{title}  ({units})", loc="left", color=INK, pad=12, weight="bold")
        ax.plot(times, values, color=color, lw=2.2, marker="o" if len(times) <= 40 else None,
                markersize=4)
        ax.set_xlabel("Time (min)", color=MUTED)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=9, pad=5)
        ax.locator_params(nbins=4)
        if len(times) == 1:
            ax.set_xticks(times)
        if min(values) == 0:
            ax.set_ylim(bottom=-0.04 * ax.get_ylim()[1])
        ax.grid(axis="y", color="#D6E4E7")
        ax.set_axisbelow(True)

    fig.text(.05, .39, "Central sections", size=14, weight="bold", color=INK)
    fig.text(.95, .39, "Common spatial scale   /   y–z plane", ha="right", size=11, color=MUTED)
    indices = np.rint(np.linspace(0, len(frames)-1, min(5, len(frames)))).astype(int)
    strips = fig.add_gridspec(1, len(indices), left=.035, right=.965, bottom=.045, top=.33)
    extent = field_radius(frames)
    for j, index in enumerate(indices):
        ax = fig.add_subplot(strips[j])
        frame = frames[index]
        draw_slice(ax, frame, extent)
        ax.set_title(f"{times[index]:g} min", color=INK, fontsize=11, weight="bold")
    return fig


def render_frames(frames: list[Frame], output: Path) -> None:
    if output.suffix.lower() != ".png":
        raise ValueError("the output file must end in .png")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig = summary_figure(frames)
    try:
        fig.savefig(output, dpi=150)
    finally:
        plt.close(fig)


def player(frames):
    """Create a native Matplotlib scrubber. Every slider stop is an input row."""
    fig = plt.figure(figsize=(9, 6), facecolor=PAPER)
    fig.text(.06, .91, "Syn3A   /   Frame inspector", color=INK, fontsize=19, weight="bold")
    fig.text(.06, .85, provenance(frames[0]), color=TEAL, fontsize=11, parse_math=False)
    view = fig.add_axes([.03, .17, .57, .64])
    info = fig.text(.63, .69, "", va="top", linespacing=1.65, fontsize=12, color=INK)
    extent = field_radius(frames)

    def update(index):
        f = frames[int(index)]
        view.clear()
        draw_slice(view, f, extent)
        phase = "Constriction" if f.division_started else "Sphere"
        info.set_text(f"{f.time_s / 60:g} min    /    {phase}\n\n"
                      f"Area      {f.area_nm2 / 1e6:.4f} µm²\n"
                      f"Volume   {f.volume_nm3 / 1e6:.3f} aL\n"
                      f"Radius    {f.radius_nm:.1f} nm\n"
                      f"Spacing  {2*f.half_separation_nm:.1f} nm")
        fig.canvas.draw_idle()

    update(0)
    slider = None
    if len(frames) > 1:
        slider = Slider(fig.add_axes([.13, .08, .74, .045]), "Frame", 0, len(frames)-1,
                        valinit=0, valstep=1, valfmt="%d", color=TEAL)
        slider.on_changed(update)
    return fig, slider


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="morphology.csv or counts_and_fluxes.csv")
    parser.add_argument("-o", "--output", type=Path, help="overview PNG (default: outputs/<stem>.png)")
    parser.add_argument("--show", action="store_true", help="also open the interactive frame inspector")
    args = parser.parse_args(argv)
    output = args.output or Path("outputs") / (args.input.stem + ".png")
    if output.resolve() == args.input.resolve() or (output.exists() and output.samefile(args.input)):
        parser.error("output would overwrite the input")
    try:
        frames = read_frames(args.input)
        render_frames(frames, output)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    print(f"{provenance(frames[0])} | {len(frames)} frames | {output.resolve()}")
    if args.show:
        fig, slider = player(frames)  # Keep a strong reference to the widget during show().
        plt.show()


if __name__ == "__main__":
    main()
