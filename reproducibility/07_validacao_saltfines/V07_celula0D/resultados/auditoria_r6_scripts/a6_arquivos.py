import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json, glob, os
R=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
def se(f): return json.load(open(f))["balance_errors_modelo_global"]["salt_err"]
main=[f for f in glob.glob(R+"/series/*.json")]
ids=[os.path.basename(f)[:-5] for f in main]
import sys
sys.path.insert(0,R+"/..")
import casos as CS
prin=[c["id"] for c in CS.lista_casos()]
print("principais", len(prin))
d={i:abs(se(R+"/series/"+i+".json")) for i in prin}
k=max(d,key=d.get); print("padrao max", k, d[k])
print("tau<=0.05 max", max(v for i,v in d.items() if CS and float(i.split('tau')[1].split('_')[0])<=0.05))
for L in ["L9","L10","L11","L12","L12b","L13"]:
    fs=[f for f in glob.glob(R+f"/solver_tight/{L}/*.json") if not f.endswith(".newton.json")]
    v={os.path.basename(f)[:-5]:abs(se(f)) for f in fs if json.load(open(f)).get("completo",True)}
    kk=max(v,key=v.get); print(L,len(fs),len(v),kk,v[kk], "worst-run:",v.get(k))
# 108 tight: L12 where available else L12b
fs12={os.path.basename(f)[:-5]:f for f in glob.glob(R+"/solver_tight/L12/*.json") if not f.endswith(".newton.json")}
fs12b={os.path.basename(f)[:-5]:f for f in glob.glob(R+"/solver_tight/L12b/*.json") if not f.endswith(".newton.json")}
tight={}
for i in prin:
    f=fs12.get(i)
    if f and json.load(open(f)).get("completo",True): tight[i]=(abs(se(f)),"L12")
    else: tight[i]=(abs(se(fs12b[i])),"L12b")
kk=max(tight,key=lambda x:tight[x][0]); print("108 tight", len(tight), kk, tight[kk], [i for i in tight if tight[i][1]=="L12b"])
print("L12b sobre 108:", max(abs(se(fs12b[i])) for i in prin))
print("acima 1e-12 no tight:", sum(v[0]>1e-12 for v in tight.values()))
