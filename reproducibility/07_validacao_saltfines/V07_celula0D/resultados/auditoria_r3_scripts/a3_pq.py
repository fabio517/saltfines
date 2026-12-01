import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import numpy as np, json
D=(RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados/saida_phreeqc/")
def bloco(f,sim):
    R=[l.split() for l in open(D+f) if l.split() and l.split()[0]==str(sim) and l.split()[1]=='react']
    return np.array([[float(x) for x in r[2:]] for r in R])   # cols: soln step rxn w vol na aw si hal c4 rho ph co2g
def fstar(f,sim):
    B=bloco(f,sim); V=B[:,4]; fV=1-V/V[0]; hal=B[:,8]
    j=np.where(hal>1e-12)[0][:2]
    p=np.polyfit(hal[j],fV[j],1); return p[1], V[0], B[0,3], B
fs101,V0,W0,B=fstar('v07_B1_evap_50C.sel',3); fs401,_,_,_=fstar('v07_B1_evap_50C_401.sel',3)
fsn,V0n,_,_=fstar('v07_B1_evap_50C.sel',2)
print('PQ f*_V CO2 101/401',fs101,fs401,fs401-fs101,' sem CO2',fsn, 'V0',V0,'W0',W0)
cj=json.load(open((RP.CCS_STR + '/07_validacao_saltfines/V01_ancoras/resultados/conjuntos.json')))['conjuntos']
S1=cj['S1']['overrides']; S1c=cj['S1co2']['overrides']
f1c=1-S1c['omega_0']/S1c['c_s']; f1=1-S1['omega_0']/S1['c_s']; f1r=1-S1['omega_0']*(1-S1['c_g'])/S1['c_s']
print('d S1co2',f1c-fs101,' d S1 semCO2',f1-fsn,' d S1 omr',f1r-fs101,' d S0', 0.5-fs101)
# teto PQ: X_final = n0 V_hal / V0 ; sf phi0 s_wr omega_r
Vh=26.9943648960739e-3
print('teto S1 rel', (0.3*0.558*S1['omega_0']*(1-S1['c_g']))/(0.3*0.558*2.5568*Vh/V0)-1)
# B3
L=[l.split() for l in open(D+'v07_B3_pacotes_50C.sel') if l.strip()]
h=L[0]; A=np.array([[float(x) for x in r] for r in L[1:]]); c={k:i for i,k in enumerate(h)}
W=A[:,c['W_kgw']]; n=A[:,c['CO2_acum_mol']]; y=A[:,c['yH2O']]; hal=A[:,c['halita_mol']]
Wi=0.99998205167  # W0 da salmoura saturada em CO2 (bloco B1 react 1)
W0=B[0,3]
# n_99: W/W0 = 0.01 interp
fW=1-W/W0; k=np.argmax(fW>=0.99); n99=n[k-1]+(0.99-fW[k-1])*(n[k]-n[k-1])/(fW[k]-fW[k-1])
ko=np.argmax(hal>0); 
print('B3 W0',W0,'n_99',n99,'pacotes',len(A),'max dW/W',np.max(-np.diff(np.r_[W0,W])/np.r_[W0,W][:-1]),'max dn',A[:,c['dn_mol']].max())
Vw=18.11596784311572; Vm=66.45535736268; y0=0.005653849369622304
Nw0=W0*1000/18.01528
G99PQ=n99*Vm/(V0*1000)
n99y=0.99*Nw0*(1-y0)/y0
faw=n99/n99y
cwef=0.99*Nw0*Vw/(n99*Vm)
print('G99PQ',G99PQ,'Gamma',n99*44.0095/1000/W0,'fator_aw',faw,'c_w_ef',cwef)
pred=(1-S1['omega_0']*(1-S1['c_g'])-S1['c_g'])/(Nw0*Vw/(V0*1000))
print('fator base previsto',pred)
json.dump(dict(G99PQ=G99PQ,faw=faw,cwef=cwef,pred=pred,Vm_umido=66.08152546988157,Vm=Vm),open('auditoria_r3_scripts/a3_pq.json','w'))
