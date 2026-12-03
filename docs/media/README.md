# docs/media

Images and animations used by the [README](../../README.md) and the
[visual guide](../GALLERY.md). None of them was produced by a generative AI
model: data panels are matplotlib plots of stored results, the 3D scene is a
deterministic path-traced render of procedural geometry, and the pore drawings
are the 2D drawings made for the article's slides.

| file | what it is | how it is made |
|---|---|---|
| `plume-3d.gif`, `plume-3d.png` | 3D block, the fronts x_F and x_D growing from the well (schematic, not to scale) | Blender 5.2 (`bpy`) + Cycles, the author's `co2viz` package (thesis figure toolkit, not part of this repository): `python -m co2viz.animate FRAMES --frames 36 --distance 9.6 --target-z -1.10 --scale 0.32`, then `python -m co2viz.animate gif FRAMES plume-3d.gif`. Radii grow as √t; x_D starts at 18 % of the time and the last frame is the scene of `overview-3d.png` |
| `overview-3d.png` | same block with a pore-scale loupe on the dry-out region | `co2viz build -q final` (Fig. 2.1 of the author's dissertation), downscaled to 1400 px |
| `pore-stages.gif`, `pore-stages.png` | brine-saturated rock → two-phase bank → dry-out, at the pore scale (schematic) | [`scripts/pore_stages_gif.py`](scripts/pore_stages_gif.py) from the three drawings in [`pore/`](pore/) |
| `balance-law.png` | the 1D balance law, its DG0/finite-volume discretisation and the nine fields | matplotlib diagram made for the manuscript (Eq. 1), downscaled to 1600 px |
| `mechanism.gif`, `mechanism.png` | dry-out and salt deposition in the article's base case, 0–10 PVI | [`scripts/mechanism_gif.py`](scripts/mechanism_gif.py) from `reproducibility/09_revisao_artigo/resultados/VISC.{npz,json}` and `reproducibility/article/analise/resultados/skin.json`; no new simulation |
| `article-*.png` | figures of the manuscript (regions, profiles, skin, MRST comparison) | `reproducibility/reproduce_article.sh`, then [`scripts/article_figures.sh`](scripts/article_figures.sh) (pdftoppm, 200 dpi) |

The scripts run with any Python that has numpy, matplotlib and Pillow (the
Firedrake virtual environment has all three). `mechanism_gif.py` checks on
load that the permeability law reproduces the stored `kappa` and that the
porosity rebuilt from the stored fields matches the stored snapshot.
