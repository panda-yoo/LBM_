#!/usr/bin/env python3
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle


def parse_step(path: Path) -> int:
    m = re.search(r"field_(\d+)\.dat$", path.name)
    if not m:
        raise ValueError("Input must be named like field_<step>.dat")
    return int(m.group(1))


def load_ez(path: Path):
    data = np.loadtxt(path, skiprows=1)
    x = data[:, 0].astype(int)
    y = data[:, 1].astype(int)
    ez = data[:, 2]

    nx = int(x.max()) + 1
    ny = int(y.max()) + 1

    # Data was written with y outer loop, x inner loop.
    ez2d = ez.reshape(ny, nx)
    return ez2d, nx, ny


def incident_plane(nx: int, ny: int, step: int, e0: float, omega: float):
    x = np.arange(nx, dtype=float)[None, :]
    # Plane wave moving +x, matching left-boundary drive Ez(0,t)=E0*sin(omega*t)
    phase = omega * (step - x)
    ez_inc_1d = e0 * np.sin(phase)
    return np.repeat(ez_inc_1d, ny, axis=0)


def panel(ax, field, title, a, cmap="seismic"):
    vmax = np.nanmax(np.abs(field))
    if not np.isfinite(vmax) or vmax == 0:
        vmax = 1.0

    ny, nx = field.shape
    extent = [0.0, nx / a, 0.0, ny / a]
    im = ax.imshow(
        field,
        origin="lower",
        cmap=cmap,
        vmin=-vmax,
        vmax=vmax,
        extent=extent,
        aspect="equal",
        interpolation="nearest",
    )
    ax.set_title(title)
    ax.set_xlabel(r"$x/a$")
    ax.set_ylabel(r"$y/a$")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)


def main():
    parser = argparse.ArgumentParser(
        description="Create paper-style incident/total/scattered Ez plot from field_*.dat"
    )
    parser.add_argument("input", type=Path, help="Path to field_<step>.dat")
    parser.add_argument("--a", type=float, default=25.0, help="Cylinder radius in LU")
    parser.add_argument("--E0", type=float, default=1.0, help="Incident wave amplitude")
    parser.add_argument(
        "--omega", type=float, default=2.0 * np.pi / 25.0,
        help="Angular frequency in LU (default 2*pi/25 for a/lambda=1, a=25)",
    )
    parser.add_argument("--save", type=Path, default=None, help="Output image path")
    args = parser.parse_args()

    step = parse_step(args.input)
    ez_total, nx, ny = load_ez(args.input)
    ez_inc = incident_plane(nx, ny, step, args.E0, args.omega)
    ez_scat = ez_total - ez_inc

    fig, axs = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)

    panel(axs[0], ez_inc, r"Incident field ($E_z^i$)", args.a)
    panel(axs[1], ez_total, r"Total field ($E_z^{total}$)", args.a)
    panel(axs[2], ez_scat, r"Scattered field ($E_z^s$)", args.a)

    labels = ["(a)", "(b)", "(c)"]
    for i, ax in enumerate(axs):
        ax.text(
            0.03,
            0.95,
            labels[i],
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=10,
            color="black",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=1.5),
        )

    cx = (nx / 2.0) / args.a
    cy = (ny / 2.0) / args.a
    for ax in axs[1:]:
        circ = Circle((cx, cy), radius=1.0, facecolor="none", edgecolor="black", linewidth=1.0)
        ax.add_patch(circ)

    fig.suptitle(f"{args.input.name}  (step={step})")

    if args.save:
        fig.savefig(args.save, dpi=180)
        print(f"Saved: {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
