#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.9"
# dependencies = ["numpy>=1.24", "matplotlib>=3.7"]
# ///
"""Plots fusion-replay output: roll, pitch, yaw and gyro bias over time.

    uv run tools/scripts/plot.py LOG_mahony.csv [MORE.csv ...] [-o out.png]

Several CSVs (e.g. two filters on one log) are drawn over each other.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    names = open(path).readline().strip().split(",")
    cols = [i for i, n in enumerate(names) if n != "status"]
    data = np.genfromtxt(path, delimiter=",", skip_header=1, usecols=cols)
    return {names[i]: data[:, k] for k, i in enumerate(cols)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+")
    ap.add_argument("-o", "--out", help="PNG path (default: next to the first CSV)")
    args = ap.parse_args()

    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
    for path in args.csv:
        d = load(path)
        t = (d["t_us"] - d["t_us"][0]) * 1e-6
        label = Path(path).stem
        for ax, key in zip(axes[:3], ["roll_deg", "pitch_deg", "yaw_deg"]):
            ax.plot(t, d[key], lw=1, label=label)
            ax.set_ylabel(key.replace("_deg", " (deg)"))
        for axis, ls in zip("xyz", ["-", "--", ":"]):
            axes[3].plot(t, d[f"bias_{axis}_dps"], ls, lw=1, label=f"{label} {axis}")
    axes[3].set_ylabel("gyro bias (deg/s)")
    axes[3].set_xlabel("time (s)")
    for ax in axes:
        ax.grid(alpha=0.3)
    axes[0].legend(loc="upper right", fontsize=8)
    axes[3].legend(loc="upper right", fontsize=7, ncol=3)
    fig.tight_layout()
    out = args.out or str(Path(args.csv[0]).with_suffix(".png"))
    fig.savefig(out, dpi=110)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
