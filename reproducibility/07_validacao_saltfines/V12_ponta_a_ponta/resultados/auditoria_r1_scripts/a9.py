import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# fator de inventario: referencia literal (fator_RH), com x_dry medido (V12) e com x_dry previsto pela razao de v_C
import csv
r={(x['tag'],float(x['pvi'])):x for x in csv.DictReader(open((RP.CCS_STR + '/07_validacao_saltfines/V12_ponta_a_ponta/resultados/analise_amostras.csv'))) if x.get('regra')=='primeiro'}
for pref,pv in (("B_{}",0.35),("A_{}_N2000",0.30)):
    s0=r[(pref.format("S0"),pv)]
    for c in ("S1","S1g","so_cs","so_cg1","so_cg2","so_ce"):
        sk=r[(pref.format(c),pv)]
        fr=float(s0['Sa_prev'])/float(sk['Sa_prev']); fi=float(s0['int_Sa'])/float(sk['int_Sa'])
        pred=fr*float(s0['v_C'])/float(sk['v_C']); predx=fr*float(s0['x_dry30'])/float(sk['x_dry30'])
        print(pref,c,"fi %.4f predvC %.4f dev %+.2f%% | predx %.4f dev %+.2f%% | literal %+.1f%%"%(fi,pred,100*(fi/pred-1),predx,100*(fi/predx-1),100*(fi/fr-1)))
