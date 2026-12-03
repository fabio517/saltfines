# Visual guide

Pictures and animations that explain what `saltfines` models and what its
output looks like. Every data panel is drawn from stored simulation results of
this repository; the 3D scene and the pore drawings are schematic. No image
here was produced by a generative AI model. How each file is made is listed in
[media/README.md](media/README.md).

## 1. The problem

Dry CO₂ injected into a saline aquifer displaces the brine and evaporates the
brine left behind near the well. The salt that was dissolved in that water
precipitates as halite, and fines released from the rock are strained in the
pore throats. Both reduce the permeability next to the well, which shows up as
a skin factor.

![CO₂ injection, schematic 3D block](media/plume-3d.gif)

*The two fronts that `saltfines` tracks: the displacement front x_F (gas
arrives, brine becomes residual) and the evaporation front x_D (the residual
brine is gone). The block, its layers and the radii are not to scale; the
animation only shows that both fronts grow from the well and that x_D lags far
behind x_F. Rendered with Blender/Cycles from procedural geometry.*

![Final state with the pore-scale detail](media/overview-3d.png)

*Final state of the same scene, with a magnified view of the dry-out region:
halite at grain contacts and in throats, fines strained at throats.*

## 2. At the pore scale

![Three pore-scale stages](media/pore-stages.gif)

*At a point near the well: brine-saturated rock, then the two-phase bank with
residual brine as films and pendular rings, then dry-out, where halite and
fines are what remains in the pore space.*

## 3. What the model solves

![Balance law and the nine fields](media/balance-law.png)

*(a) Every field obeys the same 1D balance law, accumulation + advective flux
= source, discretised with piecewise-constant values per cell (DG0, i.e.
cell-centred finite volumes) and implicit Euler. (b) The nine fields and the
rates that move mass between them. Salt and fines follow the same
release → transport → capture chain.*

![Regions and the salt/fines chain](media/article-regions.png)

*(a) The three regions along the flow line and the two fronts, with
v_D ≪ v_F. (b) The release, transport and capture terms for salt and for
fines, and the filtration coefficient that grows with the solids already
retained.*

## 4. The mechanism in the article's base case

![Dry-out and salt deposition, base case](media/mechanism.gif)

*Stored output of the article's base case (run `VISC`, 1000 cells, 10 PVI):
(a) saturation over the whole domain; (b) the two fronts, whose speeds differ
by about three orders of magnitude; (c) drying and deposition near the well,
cell by cell; (d) porosity and permeability; (e) salinity against brine
saturation inside the drying cell, compared with the instantaneous-flash curve
and the equilibrium limit. The caption at the bottom changes with the stage.
A still of the last frame is [media/mechanism.png](media/mechanism.png).*

## 5. Outputs the article reports

These are made by [`reproducibility/reproduce_article.sh`](../reproducibility/README.md)
and rasterised for this page.

![Base-case profiles](media/article-profiles.png)

*Base-case profiles near the well: saturations and salinity, retained salt and
fines, porosity and permeability.*

![Skin](media/article-skin.png)

*(a) Skin from the absolute permeability, split into the salt, fines and
dissolution contributions, with the closed form for the salt term. (b) The
apparent skin at 10 PVI: a negative mobility term (gas replaces brine near the
well) plus a small positive damage term.*

![Comparison with MRST](media/article-mrst-comparison.png)

*Verification against analytical solutions and an independent black-oil
implementation in MRST: displacement, dried radius, retained salt, salt skin,
apparent skin and the speed of the evaporation front.*

## Regenerating the media

```bash
# from the repository root, with the Firedrake venv (numpy, matplotlib, Pillow) active
python docs/media/scripts/mechanism_gif.py
python docs/media/scripts/pore_stages_gif.py
bash reproducibility/reproduce_article.sh && bash docs/media/scripts/article_figures.sh
```

The 3D renders come from a separate Blender package; see
[media/README.md](media/README.md).
