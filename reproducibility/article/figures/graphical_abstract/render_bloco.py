# -*- coding: utf-8 -*-
"""Render do bloco para o graphical abstract: o mesmo cenário da Figura 2.1 da tese (co2viz), com
enquadramento fechado no poço e na camada armazenadora.

Importa o pacote co2viz de thesis/visuals sem alterá-lo: a configuração é copiada e ajustada em
memória, e as saídas (PNG de 16 bits com alfa e JSON das âncoras) vão só para ./renders/.
Nada é gerado por IA: geometria procedural com sementes fixas e path tracing do Cycles.

Uso (Python do Blender, GPU):
    python3 -B render_bloco.py [draft|preview|final]
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import copy
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True                      # nenhum __pycache__ novo dentro de thesis/
AQUI = Path(__file__).resolve().parent
VISUALS = Path(str(RP.CO2VIZ))
sys.path.insert(0, str(VISUALS))

import numpy as np                                  # noqa: E402
from co2viz import config                           # noqa: E402

qualidade = sys.argv[1] if len(sys.argv) > 1 else "draft"
SAIDA = AQUI / "renders"
SAIDA.mkdir(exist_ok=True)

# --------------------------------------------------------------------------- ajustes em memória
cfg = copy.deepcopy(config.RESERVOIR)
# Sobrecarga mais fina: no GA o assunto é o aquífero, que precisa ocupar a maior parte da altura.
ESPESSURA = {"overburden_1": 0.11, "overburden_2": 0.09, "overburden_3": 0.10, "overburden_4": 0.07,
             "caprock": 0.20, "underburden": 0.14, "basement": 0.08}
cfg["layers"] = [(k, ESPESSURA.get(k, t), m) for k, t, m in cfg["layers"]]
# Câmera: mesma direção da tese (azimute -44, elevação 19), teleobjetiva fechada no corte.
cfg["camera"].update({"lens_mm": 140.0, "target": (0.06, 0.06, -0.64)})
cfg["resolution"] = (2640, 2400)                    # painel de 55 x 50 mm a 1200 dpi
# Lupa um pouco mais alta na região de dry-out da face direita.
cfg["loupe"] = {"zeta": 0.56, "r_frac": 0.52}

# --------------------------------------------------------------------------- cena e âncoras extras
from co2viz.blender import common, reservoir        # noqa: E402  (importa bpy)
from co2viz.geometry.plume import Plume             # noqa: E402
from co2viz.geometry.strata import build_layers, storage_z   # noqa: E402

t0 = time.time()
q = config.QUALITY[qualidade]
scene, anchors = reservoir.build(cfg, q)

layers, ifc = build_layers(cfg)
plume = Plume.from_config(cfg["plume"])
k = [lay.key for lay in layers].index(cfg["storage_layer"])


def face_a(r, zeta):                                # face de corte direita (y = 0, x = r)
    return np.array([r, 0.0, float(storage_z(ifc, k, np.array(r), np.array(0.0), zeta))])


def face_b(r, zeta):                                # face de corte esquerda (x = 0, y = -r)
    return np.array([0.0, -r, float(storage_z(ifc, k, np.array(0.0), np.array(-r), zeta))])


extra = {}
for nome, f in (("a", face_a), ("b", face_b)):
    for z in (0.15, 0.30, 0.50, 0.70, 0.85):
        s = f"{nome}{int(round(100 * z)):02d}"
        extra[f"dry_{s}"] = f(0.55 * plume.r_dry(z), z)
        extra[f"two_{s}"] = f(0.5 * (plume.r_dry(z) + plume.r_front(z)), z)
        extra[f"xD_{s}"] = f(plume.r_dry(z), z)
        extra[f"xF_{s}"] = f(plume.r_front(z), z)
        for r in (1.2, 1.5, 1.8):
            extra[f"brine_{s}_r{int(round(10 * r)):02d}"] = f(r, z)
anchors.update(common.project(scene, scene.camera, extra))

png = SAIDA / f"bloco_ga_{qualidade}.png"
common.render(scene, png, anchors, {"quality": qualidade, "samples": q["samples"],
                                    "camera": cfg["camera"], "layers": cfg["layers"], "loupe": cfg["loupe"],
                                    "co2viz": str(VISUALS)})
print(f"bloco do GA: {png} em {time.time() - t0:.0f} s")
