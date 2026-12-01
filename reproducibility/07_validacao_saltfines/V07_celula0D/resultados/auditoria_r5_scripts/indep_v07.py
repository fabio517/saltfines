import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r5: rodada independente do P3 (sem tight_solver/tight_build): tolerancia trocada via snes.setTolerances
import sys, os, json, time
RAIZ=(RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0,RAIZ); sys.path.insert(0,RAIZ+"/V07_celula0D")
import casos as CS, roda_saltfines as RS, harness_saltfines as H
cid, rtol, atol, tag = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
out = os.path.join(os.path.dirname(__file__), "v07_"+tag); os.makedirs(out, exist_ok=True)
RS.SERIES = out
orig = H.build_model
got = {}
def bm(p, **kw):
    m = orig(p, **kw)
    s = m.solver.snes
    s.setTolerances(rtol=rtol, atol=atol)
    got["m"] = m
    return m
H.build_model = bm
c = [x for x in CS.lista_casos()+CS.lista_extra() if x["id"]==cid][0]
t0=time.time()
try:
    meta = RS.roda_caso(c); ok=True
except Exception as e:
    meta = {"erro": repr(e)}; ok=False
m = got.get("m")
res = {"id":cid,"rtol":rtol,"atol":atol,"ok":ok,"tol_final": list(m.solver.snes.getTolerances()) if m else None,
       "n_steps": meta.get("n_steps"), "n_cuts": meta.get("n_cuts"), "t_dry": meta.get("t_dry"),
       "salt_err": meta.get("balance_errors_modelo_global",{}).get("salt_err"), "erro": meta.get("erro"), "s": time.time()-t0}
json.dump(res, open(os.path.join(out, cid+".audit.json"),"w"), indent=1)
print(json.dumps(res))
