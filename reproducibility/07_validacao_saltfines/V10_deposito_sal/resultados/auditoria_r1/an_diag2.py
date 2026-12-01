import numpy as np, glob
def xc(x,S):
    i=np.argmax(S>=0.3); return x[i-1]+(0.3-S[i-1])*(x[i]-x[i-1])/(S[i]-S[i-1])
for f in sorted(glob.glob('diag2_*.npz')):
    d=np.load(f); x=d['x']; t=d['t']; xd=np.array([xc(x,d['S_l'][k]) for k in range(len(t))])
    s=t>=3-1e-9; v=np.polyfit(t[s],xd[s],1)[0]; k=-1
    S=d['S_l'][k]; Sa=d['Sa'][k]; win=(x>=1)&(x<=xd[k]-1); p=np.median(Sa[win])
    i=np.argmax(S>=0.3)
    for rule,ka in (('first',i+np.argmax(S[i:]>0.6)),('M4',i+4)):
        Y,A,ph,psi=d['Y'][k][ka],d['A'][k][ka],d['phi'][k][ka],d['psi_l'][k][ka]
        T=ph*(Y+A)+Sa[ka]; F=psi*(Y+A)
        print(f, rule, 'v=%.4f plat=%.6f phi_a=%.4f T_a=%.6f F/v/T=%.4f law=%.4f'%(v,p,ph,T,F/v/T,p/(T-F/v)))
