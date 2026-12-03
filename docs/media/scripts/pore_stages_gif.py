# -*- coding: utf-8 -*-
"""Animated GIF of the three pore-scale stages near the injection well (schematic).

Input: the three 2D drawings in docs/media/pore/ (sand grains, brine, halite, fines), which were made
for the article's slides. Output: docs/media/pore-stages.gif and a static strip pore-stages.png.

Usage (any Python with matplotlib and Pillow):
    python docs/media/scripts/pore_stages_gif.py
"""
import io
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PIL import Image

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "docs/media/pore"
OUT = ROOT / "docs/media"

STAGES = [
    ("stage1_brine.png", "1. Before injection",
     "Brine fills the pore space\nbetween the sand grains."),
    ("stage2_two_phase.png", "2. Two-phase bank",
     "CO$_2$ displaces the brine; residual brine\nstays as films and rings at grain contacts."),
    ("stage3_dryout.png", "3. Dry-out region",
     "The dry gas evaporates the residual brine:\nhalite precipitates and fines are strained at throats."),
]
INK, INK2 = "#0b0b0b", "#52514e"
LEGEND = [Patch(fc="#cfae7e", ec="#9e7f55", label="sand grain"), Patch(fc="#5b9bd5", label="brine"),
          Patch(fc="#f3f5f7", ec="#b0b0b0", label="CO$_2$ (gas)"), Patch(fc="white", ec="#6b7f89", label="halite crystal"),
          Patch(fc="#7a3b1e", label="fines")]


def panel(img, title, text, active=True):
    fig = plt.figure(figsize=(4.6, 5.6), dpi=100, facecolor="white")
    ax = fig.add_axes([0.04, 0.24, 0.92, 0.92 * 4.6 / 5.6])
    ax.imshow(np.asarray(img)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(INK if active else "#cccccc"); s.set_linewidth(1.6 if active else 0.8)
    fig.text(0.04, 0.17, title, fontsize=14, fontweight="bold", color=INK if active else "#aaaaaa")
    fig.text(0.04, 0.03, text, fontsize=10.5, color=INK2 if active else "#bbbbbb", va="bottom", linespacing=1.3)
    buf = io.BytesIO(); fig.savefig(buf, format="png", facecolor="white"); plt.close(fig); buf.seek(0)
    return Image.open(buf).convert("RGB")


def strip(panels, header=True):
    w, h = panels[0].size
    top = 70 if header else 0
    bot = 46
    im = Image.new("RGB", (w * len(panels), h + top + bot), "white")
    for k, p in enumerate(panels):
        im.paste(p, (k * w, top))
    fig = plt.figure(figsize=(im.width / 100, (top + bot) / 100), dpi=100, facecolor="white")
    if header:
        fig.text(0.012, 1 - 0.5 * top / (top + bot) + 0.12, "What happens in the pores near a CO$_2$ injection well",
                 fontsize=16, fontweight="bold", color=INK, va="center")
        fig.text(0.012, 1 - 0.5 * top / (top + bot) - 0.14, "Schematic, not to scale. Read left to right as time at one point near "
                 "the well; in space, from the well outwards, the order is 3 → 2 → 1", fontsize=10.5, color=INK2, va="center")
    fig.legend(handles=LEGEND, loc="lower center", ncol=5, fontsize=10, frameon=False, bbox_to_anchor=(0.5, 0.0),
               handlelength=1.3, columnspacing=1.6)
    buf = io.BytesIO(); fig.savefig(buf, format="png", facecolor="white"); plt.close(fig); buf.seek(0)
    lab = Image.open(buf).convert("RGB")
    im.paste(lab.crop((0, 0, im.width, top)), (0, 0))
    im.paste(lab.crop((0, top, im.width, top + bot)), (0, top + h))
    im.paste((255, 255, 255), (0, im.height - 3, im.width, im.height))   # stray edge row of the label strip
    return im


def main():
    imgs = [Image.open(SRC / f).convert("RGB") for f, _, _ in STAGES]
    act = [panel(i, t, x, True) for i, (_, t, x) in zip(imgs, STAGES)]
    dim = [panel(i, t, x, False) for i, (_, t, x) in zip(imgs, STAGES)]
    frames, dur = [], []
    for k in range(len(STAGES)):        # stage k lights up; earlier stages stay, later ones are dimmed
        frames.append(strip([act[j] if j <= k else dim[j] for j in range(len(STAGES))])); dur.append(2200)
    frames[-1].save(OUT / "pore-stages.png", optimize=True)
    dur[-1] = 5000
    pal = [f.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for f in frames]
    pal[0].save(OUT / "pore-stages.gif", save_all=True, append_images=pal[1:], duration=dur, loop=0, optimize=True)
    print("ok", OUT / "pore-stages.gif", frames[0].size)


if __name__ == "__main__":
    main()
