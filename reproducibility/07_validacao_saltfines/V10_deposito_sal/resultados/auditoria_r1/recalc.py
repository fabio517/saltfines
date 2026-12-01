import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import numpy as np, json, glob, os
SF=(RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
PHI0=0.3; SWR=0.558
CG={'S0':0.16,'S1':0.026302484367808097,'S1g':0.048649227736172106}
OM={'S0':0.13,'S1':0.06513405589264168,'S1g':0.06513405589264168}
def load(tag):
    return json.load(open(f"{SF}/{tag}.json")), dict(np.load(f"{SF}/{tag}.npz"))
def xcross(x,S,thr=0.3):
    i=np.argmax(S>=thr)
    if i==0: return np.nan
    return x[i-1]+(thr-S[i-1])*(x[i]-x[i-1])/(S[i]-S[i-1])
def vdry(d, k, tmin=3.0):
    t=d['t'][:k+1]; xd=np.array([xcross(d['x'],d['S_l'][j]) for j in range(k+1)])
    s=(t>=tmin-1e-9); return np.polyfit(t[s],xd[s],1)[0], xd
def analyse(tag,c,k=-1,rule='first'):
    j,d=load(tag); x=d['x']; dx=x[1]-x[0]
    if k<0: k=len(d['t'])-1
    v,xd=vdry(d,k); S=d['S_l'][k]; Sa=d['Sa'][k]
    xdry=xd[k]
    win=(x>=1)&(x<=xdry-1)
    plat=np.median(Sa[win]); pmean=Sa[win].mean()
    idry=np.argmax(S>=0.3)
    ka = idry+np.argmax(S[idry:]>0.6) if rule=='first' else idry+4
    Y,A,ph,psi=d['Y'][k][ka],d['A'][k][ka],d['phi'][k][ka],d['psi_l'][k][ka]
    T=ph*(Y+A)+Sa[ka]; F=psi*(Y+A)
    pred=T-F/v
    predphi0=PHI0*(Y+A)+Sa[ka]-F/v
    om=Y/S[ka]/OM[c]
    # first wet cell (S_l > 1e-6) after dry
    return dict(plat=plat,pmean=pmean,v=v,xdry=xdry,ka=ka,dk=ka-idry,Sl=S[ka],law=plat/pred,law_phi0=plat/predphi0,
                pred=pred, om=om, dil=om-(1-CG[c]), dil_phys=om-0.973698, fluxfrac=F/v/T, Sa0=Sa[0], phia=ph)
R={}
for c in ('S0','S1','S1g'):
    for N in (125,500,1000,2000):
        tag=f"a_{c}_N{N}"
        if not os.path.exists(f"{SF}/{tag}.npz"): continue
        r=analyse(tag,c); R[(c,N)]=r
        r4=analyse(tag,c,rule='m4')
        print(f"{c} N={N}: plat={r['plat']:.6f} mean={r['pmean']:.6f} v={r['v']:.4f} dk={r['dk']} Sl_a={r['Sl']:.4f} phi_a={r['phia']:.4f} law={r['law']:.4f} law_phi0={r['law_phi0']:.4f} lawM4={r4['law']:.4f} om/om0={r['om']:.4f} dil={r['dil']:+.4f} dilM4={r4['dil']:+.4f} dilphys={r['dil_phys']:+.4f} flux%={100*r['fluxfrac']:.2f} Sa0/plat={r['Sa0']/r['plat']:.4f} Sa0/(phi0om0)={r['Sa0']/PHI0/OM[c]:.4f} ceilfrac={r['plat']/(PHI0*SWR*OM[c]*(1-CG[c])):.4f}")
for N in (500,1000,2000):
    a,b=R[('S0',N)],R[('S1',N)]
    print(N,'fator med',a['plat']/b['plat'],'RH',a['pred']/b['pred'] , 'vs1.996',a['plat']/b['plat']/1.996-1, 'ceil ratio',OM['S0']*(1-CG['S0'])/(OM['S1']*(1-CG['S1'])))
for c in ('S0','S1','S1g'):
    p=[R[(c,N)]['plat'] for N in (500,1000,2000)]
    conv=p[2]/p[1]-1
    if (p[0]-p[1])*(p[1]-p[2])>0:
        q=np.log((p[0]-p[1])/(p[1]-p[2]))/np.log(2); rich=p[2]+(p[2]-p[1])/(2**q-1)
    else: q=rich=np.nan
    r=[R[(c,N)]['Sa0']/R[(c,N)]['plat'] for N in (500,1000,2000)]
    print(c,'conv1000-2000',conv,'order',q,'rich',rich,'Sa0/plat',r, r[2]/r[0]-1)
# max Sa0/(phi0 om0) over all runs
mx={}
for f in glob.glob(SF+"/*.npz"):
    tag=os.path.basename(f)[:-4]
    if tag.endswith('_passos'): continue
    j=json.load(open(f[:-4]+'.json')); c=j.get('conjunto','S0')
    d=np.load(f); v=d['Sa'][:,0].max()/(PHI0*OM[c]); mx[c]=max(mx.get(c,0),v)
    # salt_err
print('Sa0/(phi0 om0) max',mx)
se=[];seL=[]
for f in glob.glob(SF+"/*.json"):
    j=json.load(open(f))
    if 'amostras' not in j: continue
    m=max(abs(a['salt_err']) for a in j['amostras']); se.append((m,os.path.basename(f)))
    if j['params']['domain_length']==100: seL.append((m,os.path.basename(f)))
print('salt_err max',max(se),'L100',max(seL))
