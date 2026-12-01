import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - b6: erro da interpolacao linear do skin_k a x_dry igual nas rodadas amostradas a cada 0,02 PVI
# (L_S0_N400, L_S1_N400_pvi0.5), usando as repeticoes densas (r_denso.py, amostras a cada 0,002 PVI, mesma marcha).
import json
import numpy as np

D = (RP.CCS_STR + "/07_validacao_saltfines/V12_ponta_a_ponta/resultados")
for nome, tag in (("S0", "L_S0_N400"), ("S1", "L_S1_N400_pvi0.5")):
    d = np.load(f"{D}/auditoria_r2_scripts/denso_{nome}.npz")
    j = json.load(open(f"{D}/saltfines/{tag}.json"))
    # 1) a marcha densa reproduz a original nas amostras comuns
    dm = 0.0
    for a in j["amostras"]:
        k = np.nonzero(np.abs(d["pvi"] - a["pvi"]) < 1e-9)[0]
        if k.size:
            dm = max(dm, abs(d["skin_k"][k[0]] - a["skin_k"]))
    print(f"{nome}: max |skin_k(denso) - skin_k(original)| nas amostras comuns = {dm:.2e}")
    xo = np.array([a["x_dry30"] if a["x_dry30"] is not None and np.isfinite(a["x_dry30"]) else 0.0 for a in j["amostras"]])
    so = np.array([a["skin_k"] for a in j["amostras"]])
    xd, sd = d["x_dry30"], d["skin_k"]
    for alvo in (0.5, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0):
        def interp(xs, ss):
            k = np.nonzero(xs >= alvo)[0]
            if k.size == 0 or k[0] == 0:
                return float("nan")
            k = k[0]
            return ss[k - 1] + (alvo - xs[k - 1]) * (ss[k] - ss[k - 1]) / (xs[k] - xs[k - 1])
        a, b = interp(xo, so), interp(xd, sd)
        print(f"   x_dry {alvo}: grosso {a:.3f} denso {b:.3f} erro {a/b-1:+.4f}")
    # amplitude dos degraus: desvio do skin denso em relacao a reta entre amostras grossas
