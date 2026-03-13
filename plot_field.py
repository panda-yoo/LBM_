#!/usr/bin/env python3
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def load_field(path: Path):
    data = np.loadtxt(path, skiprows=1)
    x = data[:, 0].astype(int)
    y = data[:, 1].astype(int)
    ez = data[:, 2]
    hx = data[:, 3]
    hy = data[:, 4]

    nx = int(x.max()) + 1
    ny = int(y.max()) + 1

    # File is written in y-major order (outer loop y, inner loop x).
    ez2d = ez.reshape(ny, nx)
    hx2d = hx.reshape(ny, nx)
    hy2d = hy.reshape(ny, nx)
    return ez2d, hx2d, hy2d


def plot_component(ax, field2d, title: str):
    vmax = np.nanmax(np.abs(field2d))
    if not np.isfinite(vmax) or vmax == 0:
        vmax = 1.0
    im = ax.imshow(
        field2d,
        origin="lower",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
        aspect="auto",
    )
    ax.set_title(title)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)


def main():
    parser = argparse.ArgumentParser(description="Plot Ez/Hx/Hy from a field_*.dat snapshot")
    parser.add_argument("input", type=Path, help="Path to field_*.dat")
    parser.add_argument("--save", type=Path, default=None, help="Output image path (PNG)")
    args = parser.parse_args()

    ez, hx, hy = load_field(args.input)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    plot_component(axes[0], ez, "Ez")
    plot_component(axes[1], hx, "Hx")
    plot_component(axes[2], hy, "Hy")

    fig.suptitle(str(args.input))

    if args.save:
        fig.savefig(args.save, dpi=160)
        print(f"Saved: {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
