#!/usr/bin/env python3
"""Auditoria r5 de V10: recalculo independente (nao importa compara.py).

Le so resultados/saltfines/*.npz|json. Para cada rodada (a, f, g1, g2; S0, S1, S1g; 500..4000):
  - x_dry(t) proprio (1.o cruzamento ascendente de S_l = 0,30, interpolacao linear) contra o gravado;
  - estado final: patamar (mediana de Sa em 1 <= x <= x_dry - 1), v_dry (ajuste linear t >= 3),
    estado primario (1.a celula com S_l > 0,6 a partir de i_dry) e dk = 4; law_ratio, erro de diluicao;
  - instante de passagem (amostras t >= 3 e 1 <= x_dry(t) <= x_dry_fim - 1): deposito = media do Sa final
    em x_dry(t) +- 0,25; previsao T_a - F_a/v, v por diferenca central; LR(t), fracao recuperada,
    F_a/(v T_a); deriva de T_a (dk = 4) da 1.a amostra da janela ao final e decomposicao em phi, S_l, omega;
  - excesso final, deriva de Sa_prev (media aritmetica e harmonica);
  - aditividade da deriva de T_a: (a - f) - (g1 - f) - (g2 - f);
  - salt_err maximo e n_cuts.
"""
import json, glob, os
import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'saltfines')
OUT = os.path.dirname(os.path.abspath(__file__))


def xdry_prof(x, Sl, thr=0.30):
    idx = np.where((Sl[:-1] < thr) & (Sl[1:] >= thr))[0]
    if Sl[0] >= thr:
        return np.nan, 0
    if len(idx) == 0:
        return np.nan, None
    i = idx[0]
    xd = x[i] + (thr - Sl[i]) * (x[i + 1] - x[i]) / (Sl[i + 1] - Sl[i])
    return xd, i + 1  # i_dry = 1.a celula com S_l >= thr


def estado(d, n, k):
    phi, Y, A, Sa, psl, Sl = (d[c][n, k] for c in ('phi', 'Y', 'A', 'Sa', 'psi_l', 'S_l'))
    Ta = phi * (Y + A) + Sa
    Fa = psl * (Y + A)
    return dict(phi=phi, Y=Y, A=A, Sa=Sa, psi=psl, Sl=Sl, om=Y / Sl, Ta=Ta, Fa=Fa)


def analisa(tag):
    d = np.load(os.path.join(D, tag + '.npz'))
    j = json.load(open(os.path.join(D, tag + '.json')))
    p = j['params']
    x = d['x']; t = d['t']; nt = len(t)
    xd = np.zeros(nt); idr = np.zeros(nt, int)
    for n in range(nt):
        xd[n], idr[n] = xdry_prof(x, d['S_l'][n])
    xd_json = np.array([a['x_dry'] for a in j['amostras']])
    r = dict(tag=tag, dxdry=float(np.nanmax(np.abs(xd - xd_json))))
    nf = nt - 1
    # estado final
    m = t >= 3 - 1e-9
    vfit = np.polyfit(t[m], xd[m], 1)[0]
    Saf = d['Sa'][nf]
    win = (x >= 1) & (x <= xd[nf] - 1)
    plat = np.median(Saf[win])
    i0 = idr[nf]
    kprim = i0 + int(np.argmax(d['S_l'][nf, i0:] > 0.6))
    ep = estado(d, nf, kprim)
    e4 = estado(d, nf, i0 + 4)
    r['plat'] = plat; r['v'] = vfit
    r['LR_prim'] = plat / (ep['Ta'] - ep['Fa'] / vfit)
    r['LR_dk4'] = plat / (e4['Ta'] - e4['Fa'] / vfit)
    a_ = 1 - p['c_w'] - p['c_g']; b_ = 1 - p['c_w']
    r['err_dil'] = ep['om'] / p['omega_0'] - a_ / b_
    r['err_dil_fis'] = ep['om'] / p['omega_0'] - 0.973698
    r['phi_prim'] = ep['phi']
    # forma H3 aproximada
    r['err_H3'] = ep['om'] / p['omega_0'] - (a_ / b_) * (ep['phi'] / p['porosidade']) ** (-b_ / (a_ * ep['Sl']))
    # instante de passagem
    sel = [n for n in range(1, nt - 1) if t[n] >= 3 - 1e-9 and 1 <= xd[n] <= xd[nf] - 1]
    r['n_amostras'] = len(sel)
    res = {}
    for dk in (2, 4, 8):
        lr = []; fr = []; fl = []; dep_ta = []; sap = []; ta = []
        for n in sel:
            v = (xd[n + 1] - xd[n - 1]) / (t[n + 1] - t[n - 1])
            e = estado(d, n, idr[n] + dk)
            w = (x >= xd[n] - 0.25) & (x <= xd[n] + 0.25)
            dep = Saf[w].mean()
            prev = e['Ta'] - e['Fa'] / v
            lr.append(dep / prev); fr.append((e['Ta'] - dep) / (e['Fa'] / v)); fl.append(e['Fa'] / (v * e['Ta']))
            dep_ta.append(dep / e['Ta']); sap.append(prev); ta.append(e['Ta'])
        ef = estado(d, nf, i0 + dk)
        sapf = ef['Ta'] - ef['Fa'] / vfit
        LRfin = plat / sapf
        res[dk] = dict(LR=np.mean(lr), LRmin=np.min(lr), LRmax=np.max(lr), fr=np.mean(fr), fl=np.mean(fl),
                       flmin=np.min(fl), flmax=np.max(fl), flfin=ef['Fa'] / (vfit * ef['Ta']),
                       depTa=np.mean(dep_ta), LRfin=LRfin, exc=LRfin / np.mean(lr) - 1,
                       dSap=np.mean(sap) / sapf - 1, dSap_h=len(sap) / np.sum(1 / np.array(sap)) / sapf - 1,
                       dTa_med=np.mean(ta) / ef['Ta'] - 1)
    # deriva dk = 4, 1.a amostra da janela -> final
    n1 = sel[0]
    e1 = estado(d, n1, idr[n1] + 4); ef = estado(d, nf, i0 + 4)
    r['t1'] = float(t[n1])
    r['drift'] = {k: ef[k] / e1[k] - 1 for k in ('Ta', 'phi', 'Sl', 'om', 'Y', 'psi')}
    r['hist'] = res
    r['salt_err'] = max(abs(a['salt_err']) for a in j['amostras'])
    r['n_cuts'] = j['n_cuts']; r['patches'] = j['patches']; r['extra'] = j.get('extra')
    return r


R = {}
for f in sorted(glob.glob(os.path.join(D, '*.npz'))):
    tag = os.path.basename(f)[:-4]
    s = tag.split('_')
    if s[0] in ('a', 'f', 'g1', 'g2') and len(s) == 3 and s[2].startswith('N') and s[1] != 'S2':
        N = int(s[2][1:])
        if N < 500:
            continue
        R[tag] = analisa(tag)

L = []
P = L.append
P('# recalc_r5 (auditoria r5, V10)')
P('\n## x_dry proprio contra o gravado: max |dif| = %.3e' % max(r['dxdry'] for r in R.values()))
P('\n## Estado final e janela')
P('tag n_am t1 plat LR_prim LR_dk4 err_dil err_H3 err_fis phi_prim salt_err n_cuts extra patches')
for k, r in R.items():
    P('%-14s %d %.1f %.6f %.5f %.5f %+.5f %+.5f %+.5f %.4f %.3e %d %s %s' % (
        k, r['n_amostras'], r['t1'], r['plat'], r['LR_prim'], r['LR_dk4'], r['err_dil'], r['err_H3'],
        r['err_dil_fis'], r['phi_prim'], r['salt_err'], r['n_cuts'], r['extra'], r['patches']))
P('\n## Instante de passagem')
P('tag dk LR(t) [min,max] frac F/(vT) [min,max] ->final dep/Ta LRfin exc dSap dSap_harm dTa_med')
for k, r in R.items():
    for dk, h in r['hist'].items():
        P('%-14s %d %.5f [%.5f,%.5f] %.4f %.4f [%.4f,%.4f] ->%.4f %.4f %.5f %+.4f%% %+.4f%% %+.4f%% %+.4f%%' % (
            k, dk, h['LR'], h['LRmin'], h['LRmax'], h['fr'], h['fl'], h['flmin'], h['flmax'], h['flfin'],
            h['depTa'], h['LRfin'], 100 * h['exc'], 100 * h['dSap'], 100 * h['dSap_h'], 100 * h['dTa_med']))
P('\n## Deriva dk = 4 (1.a amostra da janela -> final), %')
P('tag Ta phi Sl omega Y psi_l  (soma ln: phi+Sl+om)')
for k, r in R.items():
    dr = r['drift']
    P('%-14s %+.2f %+.2f %+.2f %+.2f %+.2f %+.1f  (%.2f)' % (k, *(100 * dr[c] for c in ('Ta', 'phi', 'Sl', 'om', 'Y', 'psi')),
                                                    100 * (np.exp(np.log1p(dr['phi']) + np.log1p(dr['Sl']) + np.log1p(dr['om'])) - 1)))
P('\n## Aditividade (pp de T_a): g1-f, g2-f, a-f, interacao, interacao/(a-f)')
for s in ('S0', 'S1'):
    for N in (500, 1000, 2000, 4000):
        q = {sr: 100 * R['%s_%s_N%d' % (sr, s, N)]['drift']['Ta'] for sr in ('a', 'f', 'g1', 'g2')}
        e1 = q['g1'] - q['f']; e2 = q['g2'] - q['f']; ea = q['a'] - q['f']; it = ea - e1 - e2
        P('%s %4d %+.2f %+.2f %+.2f %+.2f %.0f%%' % (s, N, e1, e2, ea, it, 100 * it / ea))
P('\n## Diferenca harmonica - aritmetica de Sa_prev (pp), dk = 4: max |.| sobre todas as rodadas = %.4f' % max(
    abs(100 * (r['hist'][4]['dSap_h'] - r['hist'][4]['dSap'])) for r in R.values()))
P('## |excesso - deriva harm.| (pp), dk = 4: max = %.4f' % max(
    abs(100 * (r['hist'][4]['exc'] - r['hist'][4]['dSap_h'])) for r in R.values()))
P('## |excesso - deriva arit.| (pp), dk = 4: max = %.4f' % max(
    abs(100 * (r['hist'][4]['exc'] - r['hist'][4]['dSap'])) for r in R.values()))
P('\n## n_cuts g1: %s ; soma = %d' % ({k: r['n_cuts'] for k, r in R.items() if k.startswith('g1')},
                                     sum(r['n_cuts'] for k, r in R.items() if k.startswith('g1'))))
P('## n_cuts g2: %s' % {k: r['n_cuts'] for k, r in R.items() if k.startswith('g2')})
P('## salt_err max g: %s' % sorted(((r['salt_err'], k) for k, r in R.items() if k.startswith('g')))[-3:])
open(os.path.join(OUT, 'recalc_r5.txt'), 'w').write('\n'.join(L) + '\n')


def conv(o):
    if isinstance(o, dict):
        return {str(k): conv(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [conv(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


json.dump(conv(R), open(os.path.join(OUT, 'recalc_r5.json'), 'w'), indent=1)
print('\n'.join(L))
