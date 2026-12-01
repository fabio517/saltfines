import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# patamar pela definicao literal da matriz: media das celulas secas excluindo as 2 primeiras e a zona de atraso
import numpy as np, json
R = json.load(open("recalc_r2.json"))
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
for tag, r in R.items():
    if not tag.startswith(("a_", "f_")): continue
    z = np.load(f"{SF}/{tag}.npz"); x = z["x"]; S = z["S_l"][-1]; Sa = z["Sa"][-1]; dx = x[1] - x[0]
    iw = np.nonzero(S > 1e-9)[0][0] - 1
    med = r["plat"]; lim = 0.95 * med; i = iw
    while Sa[i] < lim: i -= 1
    i95 = i   # ultima celula com Sa >= 0.95 patamar (inicio da zona de atraso logo depois)
    spec = Sa[2:i95 + 1].mean()
    spec_med = np.median(Sa[2:i95 + 1])
    print(f"{tag:12s} n_cells={i95-1:4d} mean_spec={spec:.6f} med_spec={spec_med:.6f} median_M4={med:.6f} "
          f"LR_spec={spec/r['pred']:.4f} LR_specmed={spec_med/r['pred']:.4f} LR_M4={med/r['pred']:.4f}")
