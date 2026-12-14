"""Draw the surface of a pool whose wall of modules fires together or in turn.

Reads what `crates/wavesim/examples/module_row.rs` writes; its header has the commands.
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

INK, MUTED = "#0b0b0b", "#52514e"
WATER = LinearSegmentedColormap.from_list("water", ["#c23a3a", "#efefef", "#1c5cab"])


def main(source: Path, target: Path) -> None:
    about = json.loads((source / "row.json").read_text())
    nx, ny, dx, dy = (about[k] for k in ("nx", "ny", "dx", "dy"))
    length, width, top = nx * dx, ny * dy, 1.5 * about["height_m"]
    plt.rcParams.update({
        "font.size": 9, "text.color": INK, "axes.labelcolor": MUTED, "axes.edgecolor": MUTED,
        "xtick.color": MUTED, "ytick.color": MUTED, "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.6), sharex=True, sharey=True,
                             layout="constrained")
    for ax, picture in zip(axes.flat, about["pictures"], strict=True):
        eta = np.fromfile(source / picture["file"], "<f4").reshape(ny, nx)
        image = ax.imshow(eta, origin="lower", extent=(0, length, 0, width), cmap=WATER,
                          vmin=-top, vmax=top, interpolation="bilinear")
        for m in range(about["modules"]):
            b = width / about["modules"]
            ax.plot([-2, -2], [m * b + 0.6, (m + 1) * b - 0.6], color=INK, lw=2.5,
                    solid_capstyle="butt", clip_on=False)
        together = picture["angle_deg"] == 0
        if not together:
            # Where theory puts a straight crest. A module `y` up the wall has fired `late`
            # seconds after the first, and its piece has gone off at the angle since.
            angle = np.radians(picture["angle_deg"])
            along = np.linspace(0, width, 400)
            late = along * np.sin(angle) / about["speed_m_s"]
            gone = about["speed_m_s"] * (picture["after_s"] - late)
            x, y = gone * np.cos(angle), along + gone * np.sin(angle)
            inside = (gone >= 0) & (y <= width)
            ax.plot(x[inside], y[inside], color=INK, lw=1, ls=(0, (4, 3)))
        ax.set_title("All at once" if together else
                     f"One after another, {picture['delay_s']:.2f} s apart: "
                     f"{picture['after_s']:.0f} s in", fontsize=9, loc="left")
        ax.set_xlim(-3.5, length)
        ax.set_ylim(0, width)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel("distance from the modules (m)")
    for ax in axes[:, 0]:
        ax.set_ylabel("along the wall (m)")
    bar = fig.colorbar(image, ax=axes, shrink=0.6, pad=0.02)
    bar.set_label("surface above still water (m)")
    bar.outline.set_visible(False)
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=150)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
