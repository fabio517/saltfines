# -*- coding: utf-8 -*-
"""Versao 2 (revisao cega, rodada 1; a versao 1 e compoe_ga.py e fica no repositorio): textos sem
"benchmarked" e perfis do caso base da versao 0.3.
Graphical abstract do artigo IJGGC (13 x 5 cm): renders do Blender + texto vetorial do Matplotlib.

Leitura da esquerda para a direita:
  1. o sistema: bloco com o poço injetor e as três regiões do aquífero (render novo, render_bloco.py);
  2. o problema na escala de poro: lupa da região de dry-out (render final da tese, reaproveitado);
  3. a resposta do artigo: um modelo, onde os sólidos ficam (perfis do caso base), com que foi
     conferido e ajustado, e o que isso mede (injetividade).

Nada é escrito em thesis/: o co2viz é só importado (classes Render/Placed, tipografia, paleta).

Uso:
    python3 -B compoe_ga.py [final|preview|draft]
Saídas (qualidade final) em ../ : graphical-abstract.pdf, .png (600 dpi) e .tif (600 dpi, LZW). Em
./previews/ ficam duas reduções para conferir a leitura: 1328 px de largura (mínimo da Elsevier) e
491 px (13 cm a 96 dpi, o tamanho de tela). conferencia.json registra corpo mínimo e textos.
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
AQUI = Path(__file__).resolve().parent
FIGS = AQUI.parent
VISUALS = Path(str(RP.CO2VIZ))
sys.path.insert(0, str(VISUALS))

import numpy as np                                             # noqa: E402
from co2viz import compose as C, config                        # noqa: E402  (Agg, sem bpy)
import matplotlib.pyplot as plt                                # noqa: E402
from matplotlib import patheffects                             # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch         # noqa: E402
from PIL import Image                                          # noqa: E402

qualidade = sys.argv[1] if len(sys.argv) > 1 else "final"

# =========================================================================== parâmetros
W, H = 130.0, 50.0                 # mm: tamanho final pedido pela Elsevier (13 x 5 cm)
DPI = 600                          # PNG/TIFF: 3071 x 1181 px (mínimo 1328 x 531; pedido >= 2656 x 1062)
CORPO, CORPO_FORTE = 8.0, 8.5      # pt no tamanho final; nada abaixo de 8 pt
# Número final da calibração (opcional). None = frase qualitativa. Exemplo: "about -4".
NUMERO_FINAL = None

BLOCO = AQUI / "renders" / f"bloco_ga_{qualidade}.png"
PORO = VISUALS / "build" / "pore_final.png"          # render final da tese, 2200 x 2200, 512 amostras
PERFIL = AQUI / "data" / "perfil_caso_base_v2.csv"       # caso base da versao 0.3 (rodada VISC)

T = {   # todo o texto da imagem
    "co2": r"dry CO$_2$",
    "brine": "brine",
    "two": "two-phase region",
    "dry": "dry-out region",
    "fines": "strained fines",
    "halite": "halite at grain contacts",
    "model": "One model for salt and fines",
    "laws": "nine balance laws",
    "front": "evaporation front",
    "salt": "salt",
    "finesc": "fines",
    "ylab": "retained",
    "xlab": "distance from the well",
    "check": "PHREEQC equilibrium constants",
    "fit": "dry-core damage coefficients",
    "out": "skin near one, a lower bound",
}
PROIBIDAS = ("bank", "bridge", "semismooth", "phantom", "column", "hawkins", "graphical abstract")

pal = config.PALETTE
INK, INK2, MUTED = pal["ink"], pal["ink2"], pal["muted"]
AQUA = "#1baf7a"                   # sigma_f nas figuras do artigo (figuras_tese.AQUA); sal em INK
AZUL = pal["bankdark"]
HALO = [patheffects.withStroke(linewidth=2.0, foreground="white", alpha=0.9)]

# =========================================================================== figura
C.style()
plt.rcParams.update({"font.size": CORPO})
fig = plt.figure(figsize=(W * C.MM, H * C.MM))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")

# --------------------------------------------------------------------------- 1. bloco
bloco = C.Render(BLOCO, crop=False)
P = C.Placed(bloco, 0.0, 4.6, 50.0)                 # 50 x 45,4 mm, sangrado à esquerda e no topo
ax.imshow(bloco.resampled(P.w, 1200), extent=P.extent(), interpolation="lanczos", zorder=1)

# gás seco entrando pela cabeça do poço
wh = P.mm("wellhead")
a0 = wh + np.array([-9.0, 5.2])
arr = FancyArrowPatch(a0, wh + np.array([-0.9, 1.0]), arrowstyle="-|>", mutation_scale=7, lw=1.2, color=AZUL,
                      zorder=16, shrinkA=0, shrinkB=0)
arr.set_path_effects([patheffects.withStroke(linewidth=2.4, foreground="white", alpha=0.9)])
ax.add_patch(arr)
ax.text(a0[0] - 0.5, a0[1] - 0.2, T["co2"], ha="right", va="center", color=AZUL, fontsize=CORPO, fontweight="bold",
        zorder=20, path_effects=HALO)
# escoamento radial na face esquerda
for i in range(3):
    C._arrow(ax, P.mm(f"arrow_b{i}_tail"), P.mm(f"arrow_b{i}_head"), lw=0.7, ms=4.5)

cores = {"dry": pal["saltdark"], "two": AZUL, "brine": "#2f5f86"}
itens = [{"text": T["brine"], "anchor": P.mm("brine_b30_r12"), "color": cores["brine"]},
         {"text": T["two"], "anchor": P.mm("two_b30"), "color": cores["two"]},
         {"text": T["dry"], "anchor": P.mm("dry_a30"), "color": cores["dry"]}]
C.label_row(ax, itens, 0.9, 0.6, 51.5, gap=1.6, size=CORPO)

# --------------------------------------------------------------------------- 2. lupa
poro = C.Render(PORO, crop=False)
Cc, R = np.array([67.7, 26.6]), 16.5
m, r_m = P.mm("loupe"), 1.9
for a, b in C.external_tangents(m, r_m, Cc, R):
    ax.plot([a[0], b[0]], [a[1], b[1]], color=INK2, lw=0.5, zorder=9,
            path_effects=[patheffects.withStroke(linewidth=1.5, foreground="white", alpha=0.8)])
ax.add_patch(Circle(m, r_m, fill=False, ec="white", lw=1.8, zorder=10))
ax.add_patch(Circle(m, r_m, fill=False, ec=INK, lw=0.8, zorder=11))

w_px, h_px = poro.size
cu, cv = poro.anchors["centre"]
s = R / (poro.meta["frame_radius_uv"] * w_px)       # mm por pixel dentro da lupa
ext = [Cc[0] - cu * s, Cc[0] + (w_px - cu) * s, Cc[1] - (h_px - cv) * s, Cc[1] + cv * s]
img = ax.imshow(poro.resampled(w_px * s, 1200), extent=ext, interpolation="lanczos", zorder=12)
img.set_clip_path(Circle(Cc, R, transform=ax.transData))
ax.add_patch(Circle(Cc, R, fill=False, ec="white", lw=2.4, zorder=13))
ax.add_patch(Circle(Cc, R, fill=False, ec=INK, lw=0.9, zorder=14))


def pmm(chave):
    px, py = poro.anchors[chave]
    return np.array([ext[0] + px * s, ext[3] - py * s])


C.leader(ax, T["fines"], pmm("fines"), (Cc[0], Cc[1] + R + 1.3), ha="center", va="bottom", color=INK, size=CORPO)
C.leader(ax, T["halite"], pmm("ring"), (Cc[0], 0.9), ha="center", va="bottom", color=INK, size=CORPO)

# --------------------------------------------------------------------------- 3. o artigo
X0, X1 = 86.4, 129.0
ax.text(X0, 47.6, T["model"], ha="left", va="center", fontsize=CORPO_FORTE, fontweight="bold", color=INK)
ax.text(X0, 43.6, T["laws"], ha="left", va="center", fontsize=CORPO, color=INK2)

x, sal, finos = np.loadtxt(PERFIL, delimiter=",", unpack=True)
xd = float(open(PERFIL, encoding="utf-8").readline().split("x_D =")[1])
gx0, gx1, gy0, gy1 = X0 + 4.6, X1 - 1.6, 20.6, 36.4
g = fig.add_axes([gx0 / W, gy0 / H, (gx1 - gx0) / W, (gy1 - gy0) / H])
g.axvspan(0, xd, color=pal["saltlight"], lw=0)                  # mesma cor da região de dry-out no bloco
g.plot(x, 1e3 * finos, color=AQUA, lw=1.5, solid_capstyle="round")
g.plot(x, 1e3 * sal, color=INK, lw=1.5, solid_capstyle="round")
g.axvline(xd, color=INK2, lw=0.7, ls=(0, (3, 2)))
g.set_xlim(0, 8); g.set_ylim(0, 15)
g.set_xticks([]); g.set_yticks([])
for lado in ("top", "right"):
    g.spines[lado].set_visible(False)
for lado in ("left", "bottom"):
    g.spines[lado].set_color(INK2); g.spines[lado].set_linewidth(0.7)
g.text(1.3, 11.3, T["salt"], color=INK, fontsize=CORPO, ha="center", va="bottom")
g.text(5.3, 3.0, T["finesc"], color="#0f7a54", fontsize=CORPO, ha="left", va="bottom")
ax.text(X0 + 1.6, 0.5 * (gy0 + gy1), T["ylab"], rotation=90, ha="center", va="center", fontsize=CORPO, color=INK2)
ax.text(0.5 * (gx0 + gx1), gy0 - 0.9, T["xlab"], ha="center", va="top", fontsize=CORPO, color=INK2)
xf = gx0 + (gx1 - gx0) * xd / 8.0
ax.text(xf + 3.0, gy1 + 0.6, T["front"], ha="center", va="bottom", fontsize=CORPO, color=INK2)

y = 12.6
for chave in ("check", "fit"):
    ax.add_patch(Circle((X0 + 0.9, y), 0.42, fc=INK, ec="none", zorder=5))      # marcador neutro, cor do texto
    ax.text(X0 + 2.4, y, T[chave], ha="left", va="center", fontsize=CORPO, color=INK)
    y -= 3.9
fim = T["out"] if NUMERO_FINAL is None else f"{T['out']}: {NUMERO_FINAL}"
ax.add_patch(FancyArrowPatch((X0 + 0.3, 4.0), (X0 + 3.4, 4.0), arrowstyle="-|>", mutation_scale=7, lw=1.2,
                             color=pal["saltdark"], zorder=6, shrinkA=0, shrinkB=0))
ax.text(X0 + 3.7, 4.0, fim, ha="left", va="center", fontsize=CORPO_FORTE, fontweight="bold", color=pal["saltdark"])

# =========================================================================== conferências
textos = [t for a_ in fig.axes for t in a_.texts if t.get_text().strip()]
menor = min(t.get_fontsize() for t in textos)
tudo = " | ".join(t.get_text().replace("\n", " ") for t in textos)
for p in PROIBIDAS:
    assert p not in tudo.lower(), f"palavra proibida no GA: {p}"
assert menor >= 8.0, menor
rend = fig.canvas.get_renderer()
fig.canvas.draw()
fora = []
for t in textos:                                    # nenhum texto sai da página
    bb = t.get_window_extent(rend)
    if not (bb.x0 >= 0 and bb.y0 >= 0 and bb.x1 <= fig.bbox.x1 + 0.5 and bb.y1 <= fig.bbox.y1 + 0.5):
        fora.append((t.get_text(), [round(v * 25.4 / fig.dpi, 1) for v in (bb.x0, bb.y0, bb.x1, bb.y1)]))
print("textos fora da página:", fora or "nenhum")
assert not (fora and qualidade == "final"), fora

# =========================================================================== saídas
sufixo = "-v2" if qualidade == "final" else f"-v2_{qualidade}"
destino = FIGS if qualidade == "final" else AQUI / "previews"
(AQUI / "previews").mkdir(exist_ok=True)
pdf = destino / f"graphical-abstract{sufixo}.pdf"
png = destino / f"graphical-abstract{sufixo}.png"
fig.savefig(pdf, dpi=1200)
fig.savefig(png, dpi=DPI)
plt.close(fig)
im = Image.open(png).convert("RGB")
im.save(png, dpi=(DPI, DPI), optimize=True)
im.save(destino / f"graphical-abstract{sufixo}.tif", dpi=(DPI, DPI), compression="tiff_lzw")
tela = im.resize((1328, round(1328 * im.height / im.width)), Image.LANCZOS)     # largura mínima da Elsevier
tela.save(AQUI / "previews" / f"ga{sufixo}_1328px.png")
im.resize((491, round(491 * im.height / im.width)), Image.LANCZOS).save(AQUI / "previews" / f"ga{sufixo}_13cm_96dpi.png")
rel = {"qualidade": qualidade, "tamanho_mm": [W, H], "png_px": list(im.size), "dpi": DPI,
       "menor_corpo_pt": menor, "n_palavras": len(tudo.replace("|", " ").split()),
       "textos": [[t.get_text(), t.get_fontsize()] for t in textos], "proibidas_ausentes": list(PROIBIDAS),
       "renders": {"bloco": str(BLOCO), "poro": str(PORO)}, "numero_final": NUMERO_FINAL}
(AQUI / f"conferencia{sufixo}.json").write_text(json.dumps(rel, indent=1, ensure_ascii=False), encoding="utf-8")
print(f"GA: {pdf}  {im.size[0]} x {im.size[1]} px  menor corpo {menor:.1f} pt  {rel['n_palavras']} palavras")
