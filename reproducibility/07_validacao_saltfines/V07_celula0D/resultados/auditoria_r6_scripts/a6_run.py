import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r6: rodada independente (sem tight_solver/tight_build/newton_counter). Tolerancia trocada com
# snes.setTolerances depois da construcao; registra por passo a norma final do SNES (getFunctionNorm),
# o numero de iteracoes e o salt_err de Model.balance_errors(). Grava so neste rascunho.
import sys, os, json, time
import numpy as np
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ); sys.path.insert(0, RAIZ + "/V07_celula0D")
import casos as CS, roda_saltfines as RS, harness_saltfines as H
cid, rtol, atol, tag = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
AQ = os.path.dirname(os.path.abspath(__file__))
RS.SERIES = os.path.join(AQ, "out_" + tag); os.makedirs(RS.SERIES, exist_ok=True)
orig = H.build_model
rec = {"Ff": [], "it": [], "err": [], "dt": []}
box = {}
def bm(p, **kw):
    m = orig(p, **kw)
    m.solver.snes.setTolerances(rtol=rtol, atol=atol)
    st = m.step
    def step(*a, **k):
        dt = st(*a, **k)
        s = m.solver.snes
        rec["Ff"].append(float(s.getFunctionNorm())); rec["it"].append(int(s.getIterationNumber()))
        rec["err"].append(float(m.balance_errors()["salt_err"])); rec["dt"].append(float(dt))
        return dt
    m.step = step
    box["m"] = m
    return m
H.build_model = bm
c = [x for x in CS.lista_casos() + CS.lista_extra() if x["id"] == cid][0]
t0 = time.time()
try:
    meta = RS.roda_caso(c); ok = True
except Exception as e:
    meta = {"erro": repr(e)}; ok = False
res = {"id": cid, "rtol": rtol, "atol": atol, "ok": ok, "tol_final": list(box["m"].solver.snes.getTolerances()),
       "n_steps": meta.get("n_steps"), "n_cuts": meta.get("n_cuts"),
       "salt_err": meta.get("balance_errors_modelo_global", {}).get("salt_err"), "erro": meta.get("erro"), "s": time.time() - t0}
if ok:
    e = np.array(rec["err"]); Ff = np.array(rec["Ff"])
    d = np.diff(np.concatenate([[0.0], e]))
    big = Ff > atol; pos = d > 0
    res.update({"passos": int(len(e)), "soma_deriva": float(d.sum()), "frac_Ff_acima_atol": float(big.mean()),
                "Ff_max": float(Ff.max()), "Ff_mediana": float(np.median(Ff)),
                "frac_deriva_pos_em_Ff_acima_atol": float(d[pos & big].sum() / d[pos].sum()),
                "soma_pos": float(d[pos].sum()), "soma_neg": float(d[~pos].sum()),
                "deriva_max_Ff_abaixo_atol": float(np.abs(np.where(~big, d, 0)).max()),
                "passo_dessa(1-based)": int(np.argmax(np.abs(np.where(~big, d, 0)))) + 1,
                "Ff_dessa": float(Ff[int(np.argmax(np.abs(np.where(~big, d, 0))))]),
                "n_abaixo_atol_gt_1e-14": int(((~big) & (np.abs(d) > 1e-14)).sum()),
                "soma_abaixo_atol": float(d[~big].sum()), "it_por_solve": float(np.mean(rec["it"])),
                "corr_absd_Ff": float(np.corrcoef(np.abs(d), Ff)[0, 1])})
json.dump(res, open(os.path.join(AQ, "r_" + tag + ".json"), "w"), indent=1)
print(json.dumps(res))
