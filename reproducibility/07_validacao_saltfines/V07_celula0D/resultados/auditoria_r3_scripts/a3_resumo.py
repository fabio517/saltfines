import json, numpy as np, math
R=json.load(open('a3_runs.json'))
M=[r for r in R if not r['id'].endswith('x')]
def mx(k,L=M):
    w=max(L,key=lambda r:abs(r[k])); return abs(w[k]), w['id']
print('d_invw,d_outw,d_wliq',mx('d_invw'),mx('d_outw'),mx('d_wliq'))
print('teto',mx('teto')); print('teto5',mx('teto5'))
print('salt_err modelo',mx('salt_err_mod')); print(' tau<=0.05',mx('salt_err_mod',[r for r in M if r['tau']<=0.05]))
print('sal celula fim',mx('sal_fim'))
print('sal >1e-12 no passo secagem',sum(r['sal_dry']>1e-12 for r in M),mx('sal_dry'),' em 5tau',sum(r['sal_5tau']>1e-12 for r in M))
for b in ['S0_cg0_om0_cwdecl_tau0.2','S1_cgS_omr_cwdecl_tau0.2','S1_cgS_omr_cwef_tau0.2']:
    print(' salt_err refino',b,[f"{r['salt_err_mod']:.3e}" for r in sorted([r for r in M if r['id'].startswith(b+'_d')],key=lambda r:r['nivel'])])
bs=[r['beta'] for r in M]; print('beta min max',min(bs),max(bs), 'all in [0,1]',all(0<=b<=1 for b in bs))
w=[r for r in M if r['tau']==0.003]; print('Gdry/Geq-1 tau=.003',max(r['Gdry']/r['Geq']-1 for r in w))
print('ramo',max(abs(r['ramo']) for r in w), min(r['ramo_n'] for r in w))
print('co2',mx('co2'))
w=[r for r in M if r['tau']==0.003]; print('werr tau .003',mx('werr',w))
w=[r for r in M if r['tau']>0.01]; print('werr tau>.01',mx('werr',w), 'C_fim max',max(r['C_fim'] for r in w))
print('werr id',mx('werr_id'))
dev=[abs(abs(r['werr'])/r['fant_matriz']-1) for r in w]; print('fant matriz dev',min(dev),max(dev),len(w))
print('wliq id',mx('wliq_id'))
# beta slopes
def slope(L,k):
    L=sorted(L,key=lambda r:r['tau']); L=[r for r in L if r['tau']<=0.05]
    x=np.log([r['tau'] for r in L]); y=np.log([r[k] for r in L]); return np.polyfit(x,y,1)[0]
combos=sorted(set(r['id'].split('_tau')[0] for r in M if 'cwdecl' in r['id']))
for cb in combos:
    for nv in (0,2):
        L=[r for r in M if r['id'].startswith(cb+'_tau') and r['nivel']==nv]
        if len(L)==4: print(' beta slope',cb,nv,'interp %.5f quant %.4f'%(slope(L,'beta_i'),slope(L,'beta')))
# G99
import collections
g=collections.defaultdict(list)
for r in M: g[r['id'].split('_tau')[0]].append(r)
for k,L in g.items():
    G=[r['G99'] for r in L]; v=(max(G)-min(G))/np.mean(G)
    a=[r for r in L if r['tau']==0.2 and r['nivel']==0]; b=[r for r in L if r['tau']==0.003 and r['nivel']==0]
    dG=(a[0]['G99']-b[0]['G99'])/b[0]['G99']; dT=a[0]['term99']-b[0]['term99']
    print(f' G99 {k:25s} var {v:.3e} dG(0.2-0.003) {dG:.4e} dterm {dT:.4e} razao {dG/dT if dT else float("nan"):.4f}')
# cuts
print('rodadas com cortes',sum(r['n_cuts']>0 for r in M),'cortes',sum(r['n_cuts'] for r in M),'passos',sum(r['passos'] for r in M))
X=[r for r in R if r['id'].endswith('x')]; print('extras com cortes',sum(r['n_cuts']>0 for r in X), [ (r['id'],r['n_cuts'],r['ion']) for r in X if r['n_cuts']>0])
