import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# deriva por passo a partir de balance_errors (independente da identidade do residuo) x norma final do SNES
import sys, os, json, numpy as np
RAIZ=(RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0,RAIZ); sys.path.insert(0,RAIZ+"/V07_celula0D")
import casos as CS, roda_saltfines as RS, harness_saltfines as H
cid, rtol, atol = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
RS.SERIES=os.path.join(os.path.dirname(os.path.abspath(__file__)),"drift_out"); os.makedirs(RS.SERIES,exist_ok=True)
orig=H.build_model; rec={"F0":[],"Ff":[],"err":[]}
def bm(p, **kw):
    m=orig(p, **kw); m.solver.snes.setTolerances(rtol=rtol, atol=atol)
    cur=[]
    m.solver.snes.setMonitor(lambda s,it,fn: cur.append(float(fn)))
    st=m.step
    def step(*a, **k):
        cur.clear()
        dt=st(*a, **k)
        # ultimo solve aceito: normas a partir do ultimo it==0
        rec["F0"].append(cur[max(i for i in range(len(cur)) if True) if False else 0])
        rec["Ff"].append(cur[-1]); rec["err"].append(float(m.balance_errors()["salt_err"]))
        return dt
    m.step=step
    return m
H.build_model=bm
c=[x for x in CS.lista_casos() if x["id"]==cid][0]
meta=RS.roda_caso(c)
e=np.array(rec["err"]); Ff=np.array(rec["Ff"])
# balance_errors e relativo ao inventario inicial; o primeiro passo apos set_state parte de 0
d=np.diff(np.concatenate([[0.0],e]))
pos=d>0
big=Ff>atol
out={"id":cid,"rtol":rtol,"atol":atol,"steps":len(e),"salt_err":meta["balance_errors_modelo_global"]["salt_err"],
 "soma_deriva":float(d.sum()),"soma_pos":float(d[pos].sum()),"soma_neg":float(d[~pos].sum()),
 "frac_passos_Ff_acima_atol":float(big.mean()),"Ff_max":float(Ff.max()),
 "fracao_deriva_pos_nos_passos_Ff_acima_atol":float(d[pos&big].sum()/d[pos].sum()),
 "deriva_max_passo_Ff_abaixo_atol":float(np.abs(d[~big]).max())}
i=int(np.argmax(np.where(~big,np.abs(d),0))); out.update({"passo_max_abaixo":i,"Ff_nesse":float(Ff[i]),"d_nesse":float(d[i]),"n_abaixo_gt_1e-14":int(((~big)&(np.abs(d)>1e-14)).sum()),"soma_abaixo":float(d[~big].sum())})
print(json.dumps(out))
