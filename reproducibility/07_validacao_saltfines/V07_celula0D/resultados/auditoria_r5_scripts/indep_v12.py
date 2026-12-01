import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import sys, os, json, time
RAIZ=(RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0,RAIZ); sys.path.insert(0,RAIZ+"/V12_ponta_a_ponta")
sys.dont_write_bytecode=True
import roda_saltfines as R, harness_saltfines as H
tag, rtol, atol, lab = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
out=os.path.join(os.path.dirname(os.path.abspath(__file__)),"v12_"+lab); os.makedirs(out,exist_ok=True)
R.SAIDA=out
orig=H.build_model; got={}
def bm(p, **kw):
    m=orig(p, **kw); m.solver.snes.setTolerances(rtol=rtol, atol=atol); got['m']=m; return m
H.build_model=bm
t0=time.time(); R.roda(tag)
d=json.load(open(os.path.join(out,tag+".json")))
a=d['amostras']
res={"tag":tag,"rtol":rtol,"atol":atol,"tol_final":list(got['m'].solver.snes.getTolerances()),"n_steps":d['n_steps'],"n_cuts":d['n_cuts'],
 "salt_err_max":max(abs(x['salt_err']) for x in a),"fines_err_max":max(abs(x['fines_err']) for x in a),
 "skin_k_fim":a[-1]['skin_k'],"k_glob_fim":a[-1]['k_glob'],"s":time.time()-t0}
print(json.dumps(res))
