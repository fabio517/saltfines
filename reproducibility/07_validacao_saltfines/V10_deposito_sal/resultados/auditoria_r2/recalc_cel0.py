import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# celula 0: balanco passo a passo (serie d) e limite dt->0 (serie e); recalculo independente
import numpy as np, json
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
OM = {"S0": 0.13, "S1": 0.06513405589264168, "S1g": 0.06513405589264168}
for tag, conj in (("d_S0_N400","S0"),("d_S0_N800","S0"),("d_S0_N1600","S0"),("d_S1_N800","S1"),("d_S1g_N800","S1g")):
    z = np.load(f"{SF}/{tag}_passos.npz"); N = int(tag.split("N")[1]); dx = 100.0/N
    I0 = 0.3*OM[conj]
    I = z["phi"][:,0]*(z["Y"][:,0]+z["A"][:,0]) + z["Sa"][:,0]
    ex = np.cumsum(z["dt"]*(z["psi_l"][:,0]*z["Y"][:,0] + z["psi_salt"][:,0]*z["A"][:,0])/dx)
    err = np.abs(I - I0 + ex).max()/I0
    k = np.nonzero(z["psi_l"][:,0] < 1e-12)[0][0]
    print(f"{tag}: max|I-I0+exp|/I0={err:.3e}  Sa0_final={z['Sa'][-1,0]:.6f}  I_at_immobile={I[k]:.6f} exported_before={ex[k]/I0:.5f}xI0 "
          f"S_l_imm={z['S_l'][k,0]:.3f} omega_imm/om0={z['Y'][k,0]/z['S_l'][k,0]/OM[conj]:.3f}  Sa0/(phi0 om0) max={z['Sa'][:,0].max()/I0:.4f}")
pl2000 = {"S0": 0.021159, "S1": 0.012294}
for conj in ("S0", "S1"):
    J = json.load(open(f"{SF}/e_{conj}.json"))
    L = J["linhas"]
    dxs = sorted(set(l["dx"] for l in L), reverse=True)
    lims, limsI = [], []
    for dx in dxs:
        rows = sorted([l for l in L if l["dx"] == dx], key=lambda l: l["dt"])
        dts = np.array([r["dt"] for r in rows]); S = np.array([r["Sa0_final"] for r in rows]); I = np.array([r["I_final"] for r in rows])
        # extrapolacao de 1a ordem com os dois menores dt (Richardson r=2, p=1) e ordem observada dos 3 menores
        lim = 2*S[0]-S[1]; limI = 2*I[0]-I[1]
        p = np.log(abs((S[2]-S[1])/(S[1]-S[0])))/np.log(2)
        lims.append(lim); limsI.append(limI)
        print(f"e_{conj} dx={dx}: Sa0(dt)={np.round(S,5)} I(dt)={np.round(I,5)} p_obs={p:.2f} lim_Sa={lim:.5f} lim_I={limI:.5f} ncuts={set(r['n_cuts'] for r in rows)}")
    lims, limsI = np.array(lims), np.array(limsI)
    print(conj, "spread Sa lim", lims.max()/lims.min()-1, "spread I lim", limsI.max()/limsI.min()-1, "mean I lim / plateau2000", limsI.mean()/pl2000[conj],
          "max I_final/(phi0 om0)", max(l["I_final"] for l in L)/(0.3*OM[conj]))
    print(conj, "autonomia:", [(a["dx"], a["Sa"]) for a in J["autonomia"]])
