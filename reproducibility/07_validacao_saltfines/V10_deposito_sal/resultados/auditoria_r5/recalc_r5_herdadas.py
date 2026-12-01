"""Auditoria r5: recalculo proprio das metricas herdadas (Sa0/patamar, largura da zona de atraso, salt_err)."""
import json, glob, os
import numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'saltfines')
L = []
def xdry(x, Sl):
    i = np.where((Sl[:-1] < .3) & (Sl[1:] >= .3))[0][0]
    return x[i] + (.3 - Sl[i]) * (x[i + 1] - x[i]) / (Sl[i + 1] - Sl[i])
def plat(d):
    x = d['x']; xd = xdry(x, d['S_l'][-1]); w = (x >= 1) & (x <= xd - 1)
    return np.median(d['Sa'][-1][w])
# Sa0/patamar
for s in ('S0', 'S1', 'S1g'):
    r = {}
    for N in (500, 1000, 2000, 4000):
        d = np.load(os.path.join(D, 'a_%s_N%d.npz' % (s, N)))
        r[N] = d['Sa'][-1][0] / plat(d)
    L.append('%s Sa0/patamar %s  r2000/r500-1 = %+.4f  r4000/r2000-1 = %+.4f' % (
        s, {k: round(v, 4) for k, v in r.items()}, r[2000] / r[500] - 1, r[4000] / r[2000] - 1))
# largura da zona de atraso
for s in ('S0', 'S1'):
    q = []
    for f in sorted(glob.glob(os.path.join(D, 'c_%s_tau*.npz' % s))):
        tag = os.path.basename(f)[:-4]; tau = float(tag.split('tau')[1].split('_')[0])
        d = np.load(f); x = d['x']; dx = x[1] - x[0]; Sl = d['S_l'][-1]; Sa = d['Sa'][-1]
        P = plat(d)
        dry = Sl <= 1e-9; ifim = int(np.argmin(dry)) - 1  # ultima celula contigua seca
        xfim = x[ifim] + dx / 2
        lim = 0.95 * P; x95 = np.nan
        for i in range(1, ifim + 1):
            if Sa[i] < lim and Sa[i - 1] >= lim and x[i] > 1:
                x95 = x[i - 1] + (Sa[i - 1] - lim) / (Sa[i - 1] - Sa[i]) * (x[i] - x[i - 1]); break
        if not np.isfinite(x95):
            x95 = xfim
        w = xfim - x95; lc = tau / 0.3
        q.append((tag, w, w / lc))
        L.append('%s largura %.4f  /l_cry %.3f' % (tag, w, w / lc))
    L.append('%s faixa largura/l_cry [%.3f; %.3f]' % (s, min(a[2] for a in q), max(a[2] for a in q)))
# salt_err
se = []
for f in glob.glob(os.path.join(D, '*.json')):
    j = json.load(open(f)); tag = os.path.basename(f)[:-5]
    if 'amostras' not in j:
        continue
    m = max(abs(a.get('salt_err', 0)) for a in j['amostras'] if a.get('salt_err') is not None)
    se.append((m, tag, j.get('params', {}).get('domain_length'), j.get('params', {}).get('mesh_cells')))
se.sort()
ng = [a for a in se if not a[1].startswith(('g1', 'g2'))]
L.append('salt_err max sem g: %.4e (%s)' % ng[-1][:2])
l100 = [a for a in ng if a[2] == 100.0 and (a[3] or 0) >= 400]
L.append('salt_err max L=100, N>=400, sem g: %.4e (%s)' % l100[-1][:2])
L.append('salt_err max g: %.4e (%s)' % [a for a in se if a[1].startswith(('g1', 'g2'))][-1][:2])
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recalc_r5_herdadas.txt'), 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
