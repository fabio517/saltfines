# -*- coding: utf-8 -*-
"""Etapa de deslocamento do caso base (figures/displacement-v2.pdf, material suplementar): (a) saturacao de gas e
(b) finos suspensos e retidos, de PVI 0,04 a 0,24. Dados: 09_revisao_artigo/resultados/<BASE>.npz.
A versao 1 (base-case-tc-displacement.pdf, da tese) fica no repositorio.
Uso: OMP_NUM_THREADS=1 python3 fig_displacement_v2.py [BASE]"""
import numpy as np
import comum_v2 as c2
from comum_v2 import cf

plt = cf.estilo()
d, j = c2.rodada()
x = d["x"]
pvs = (0.04, 0.08, 0.12, 0.16, 0.20, 0.24)
fig, axs = plt.subplots(1, 2, figsize=(cf.PAG, 6.0 * cf.CM))
fig.subplots_adjust(left=0.07, right=0.99, top=0.92, bottom=0.17, wspace=0.24)
a, b = axs
for i, pvi in enumerate(pvs):
    c = c2.cheio(d, pvi)
    t = 0.25 + 0.75 * i / (len(pvs) - 1)
    a.plot(x, c["S_g"], color=c2.COR["gas"], alpha=t, linewidth=1.0)
    b.plot(x, 1e3 * c["P"], color=c2.COR["fines"], alpha=t, linewidth=1.0, linestyle="--", label="suspended, $c_f$" if i == len(pvs) - 1 else None)
    b.plot(x, 1e3 * c["Sf"], color=c2.COR["fines"], alpha=t, linewidth=1.0, label=r"retained, $\sigma_f$" if i == len(pvs) - 1 else None)
a.set_xlim(0, 100); a.set_ylim(0, 0.5); a.set_xlabel(c2.XLABEL); a.set_ylabel(r"gas saturation $S_g$")
b.set_xlim(0, 100); b.set_xlabel(c2.XLABEL); b.set_ylabel(r"fines $\times 10^{3}$"); b.set_ylim(0, 4.6)
b.legend(loc="upper right", fontsize=7.0, ncol=2, columnspacing=1.2)
for ax in axs:
    cf.grade(ax)
cf.rotulo(a, "(a) Gas saturation"); cf.rotulo(b, "(b) Suspended and retained fines")
cf.proibidas(fig)
fig.savefig(cf.ART / "displacement-v2.pdf"); fig.savefig(cf.PREV / "displacement-v2.png", dpi=300)
print("displacement-v2.pdf (%s); corpo minimo %.1f pt" % (c2.BASE, cf.corpo_minimo(fig)))
