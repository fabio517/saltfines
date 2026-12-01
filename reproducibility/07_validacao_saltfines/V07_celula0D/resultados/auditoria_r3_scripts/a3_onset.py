import json
R=json.load(open('a3_runs.json'))
M=[r for r in R if not r['id'].endswith('x')]; X=[r for r in R if r['id'].endswith('x')]
print('principais',len(M),'extras',len(X))
print('flash dSl max',max(r['flash_dSl'] for r in R),'cry diff',max(r['cry_d'] for r in R))
print('ion ok',sum(r['ion_ok'] for r in M),'/',len(M),' extras',sum(r['ion_ok'] for r in X),'/',len(X))
print('cortes antes onset (main, extra)',sum(r['cortes_antes_on'] for r in M),sum(r['cortes_antes_on'] for r in X),' max dev passo fV',max(r['h_med'] for r in R))
grid=[r for r in M if min(r['eps'],1-r['eps'])<1e-6]
print('na grade',len(grid),set(r['conj'] for r in grid),'max razao',max(r['razao'] for r in grid))
off=[r for r in M if min(r['eps'],1-r['eps'])>=1e-6]
w=max(off,key=lambda r:r['razao']);print('fora',len(off),'max',w['razao'],w['id'],'n>1',sum(r['razao']>1 for r in off))
s=[r for r in off if r['dt_tau']<=0.1]; print(' fora dt/tau<=0.1',len(s),max(r['razao'] for r in s))
w=max(M,key=lambda r:r['razao']); print('max all',w['razao'],w['id'],w['dt_tau'])
s=[r for r in M if r['dt_tau']<=0.1];w=max(s,key=lambda r:r['razao']); print('dt/tau<=.1',len(s),w['razao'],w['id'])
print('ion0 != ion',sum(r['ion0']!=r['ion'] for r in M), 'max razao0', max(r['razao0'] for r in M))
w=max(X,key=lambda r:r['razao']);print('extras max',w['razao'],w['id'],'eps',w['eps'])
print('\n id  eps  dt/tau  razao  K(1-eps)  K')
for r in sorted(R,key=lambda r:-r['dt_tau']):
  if r['dt_tau']>3: print(f"{r['id']:38s} {r['eps']:.4f} {r['dt_tau']:7.2f} {r['razao']:.4f} {r['K_eq']*(1-r['eps']) if r['eps']>1e-6 else r['K_eq']:.4f} {r['K_eq']:.4f}")
