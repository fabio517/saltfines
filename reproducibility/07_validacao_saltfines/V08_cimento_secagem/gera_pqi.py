# -*- coding: utf-8 -*-
"""V08 - gerador das entradas PHREEQC (pqi/). Porta de B3_gera_pacotes_CO2.py (sem PhreeqcRM) com calcita presente.

Etapas de cada entrada (1 kgw de salmoura, NaCl 2,5568 mol/kgw, pitzer.dat):
  sim 1  formacao: salmoura + Calcite (n0 mol/kgw) + CO2(g) SI = -1; SAVE solution  -> ALK0, Ca_form
  sim 2  chegada do CO2: CO2(g) SI = log10(P_atm) (50 mol de reservatorio) + Calcite 0 n0 + Halite 0 0
         -> dn_bruto = n0 - EQUI("Calcite")
  sim 3  estado de partida da secagem: USE solution 2 + Calcite 0 n0 + Halite 0 0 (a solucao ja esta em equilibrio
         com a calcita; a calcita "nova" n0 mede o saldo desde a chegada: calcita_rel = EQUI("Calcite") - n0)
  sims 4..  pacotes de CO2 seco: GAS_PHASE nova (-fixed_pressure, CO2(g) 0, H2O(g) 0) + REACTION CO2 dn;
         o gas umido e descartado; SAVE solution/equilibrium_phases. dn <= DN_MAX mol e <= C_FRAC da agua restante.
  saldo liquido desde a formacao: dn_liq = calcita_rel - dn_bruto (positivo = precipitou mais do que dissolveu).

Variantes (manifesto em pqi/manifesto_pqi.json):
  v08_B4_50C                  n0 = 4,8 mol/kgw (5 % do volume total), dn <= 200 mol, <= 8 % da agua restante
  v08_B4_50C_metade           mesma coisa com pacotes pela metade (dn <= 100 mol, <= 4 %)
  v08_B4_50C_cal23p8          n0 = 23,8 mol/kgw (valor do texto da matriz; o B4 usa 24,3 e o D4 usa 10; calcita em excesso nos tres)
  v08_B4_50C_evap             secagem por REACTION H2O -1 (fechamento B4 original), sem troca de CO2
  v08_B4_50C_charge           50 C com "pH 7.0 charge" na formacao (sensibilidade da escolha do pH inicial; revisao r2)
  v08_B4_60C_ponte            60 C, 148,04 atm, 2,0 mol/kgw, n0 = 23,8: ponte com a bateria (formacao com C(4) 0,001 e pH 7.0 charge, como no B4)
  B4_calcita_chegada_secagem_bateria.pqi, D4_adveccao_gas_CO2_calcita_bateria.pqi: copias da bateria; so a linha
                              DATABASE muda (caminho Linux do pitzer.dat)
Uso:  python gera_pqi.py  (precisa do venv do Firedrake apenas por numpy; roda o PHREEQC para montar o cronograma)
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import json
import math
import os
import sys

RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
from comum import vcomum as vc  # noqa: E402

AQUI = os.path.dirname(os.path.abspath(__file__))
PQI = os.path.join(AQUI, "pqi")
BATERIA = vc.BATERIA
MOL_H2O_KG = 1000.0 / 18.01528
KNOBS = """KNOBS
 -iterations 800
 -step_size 10
 -diagonal_scale true"""

# ph: linha pH da solucao de formacao. 50 C: "7.0" sem charge (Na = Cl; desequilibrio de carga -1,1e-6 eq, desprezivel).
# 60 C (ponte): "7.0 charge", como no B4 da bateria; sem charge, o C(4) 0,001 deixa um desequilibrio de -9,6e-4 eq e o
# saldo tende a Ca_form em vez de ALK0 W0/2 (auditoria r1; revisao r2).
ESC = {
    "50C": dict(T=50.0, patm=150.0, m=2.5568, n0=4.8, logP=math.log10(150.0), forma="Na 2.5568\n Cl 2.5568", ctr="", ph="7.0"),
    "60C": dict(T=60.0, patm=148.04, m=2.0, n0=23.8, logP=math.log10(148.04), forma="Na 2.0\n Cl 2.0", ctr="\n C(4) 0.001",
                ph="7.0 charge"),
}


def cabecalho(nome, esc, linhas_extra=()):
    return "\n".join([
        f"DATABASE {vc.DB_PITZER}",
        f"TITLE V08 {nome}: cimento (calcita) na chegada do CO2 e na secagem de uma celula de salmoura imovel",
        "#" + "=" * 100,
        f"# ID: {nome}   (V08_cimento_secagem; gerado por gera_pqi.py - nao edite a mao)",
        "# OBJETIVO: dn_bruto (calcita dissolvida na chegada do CO2), dn_liq (saldo apos secar a 99 %) e o saldo",
        "#   previsto pela alcalinidade, +ALK0*W0/2 (B4/D4 da bateria), em 1 kgw de salmoura residual imovel.",
        f"# CENARIO: {esc['T']:g} C, {esc['patm']:g} atm, NaCl {esc['m']:g} mol/kgw, pitzer.dat. Calcita n0 = {esc['n0']:g} mol/kgw.",
        "# COLUNAS (USER_PUNCH): sim = numero da simulacao; rxn = mol de CO2 do pacote (0 fora dos pacotes);",
        "#   W = kg de agua; aw; ph; alk = ALK (eq/kgw); ca = TOT(Ca) (mol/kgw); c4 = TOT(C(4)) (mol/kgw);",
        "#   cal = EQUI(Calcite) (mol); hal = EQUI(Halite) (mol); vol = SOLN_VOL (cm3); yh2o = fracao molar de H2O no gas.",
        *linhas_extra,
        "#" + "=" * 100, KNOBS, ""])


def saida(nome):
    return f"""SELECTED_OUTPUT 1
 -file {nome}.sel
 -reset false
 -high_precision true
USER_PUNCH 1
 -headings sim rxn W aw ph alk ca c4 cal hal vol yh2o
 -start
 10 ng = GAS("CO2(g)") + GAS("H2O(g)")
 20 y = 0
 30 IF ng > 0 THEN y = GAS("H2O(g)") / ng
 40 PUNCH SIM_NO, RXN, TOT("water"), ACT("H2O"), -LA("H+"), ALK, TOT("Ca"), TOT("C(4)")
 50 PUNCH EQUI("Calcite"), EQUI("Halite"), SOLN_VOL, y
 -end
"""


def bloco_inicial(esc, n0):
    return f"""# ---- sim 1: formacao (salmoura em equilibrio com calcita e CO2(g) SI = -1) ----
SOLUTION 1 formacao
 units mol/kgw
 temp {esc['T']:g}
 pressure {esc['patm']:g}
 pH {esc['ph']}
 {esc['forma']}{esc['ctr']}
EQUILIBRIUM_PHASES 1
 CO2(g) -1.0 10
 Calcite 0 {n0:g}
SAVE solution 1
END
# ---- sim 2: chegada do CO2 (SI = log10 P), calcita e halita ----
USE solution 1
EQUILIBRIUM_PHASES 2
 CO2(g) {esc['logP']:.6f} 50
 Calcite 0 {n0:g}
 Halite 0 0
SAVE solution 2
END
# ---- sim 3: estado de partida da secagem (ja em equilibrio; calcita n0 = referencia desde a chegada) ----
USE solution 2
EQUILIBRIUM_PHASES 3
 Calcite 0 {n0:g}
 Halite 0 0
SAVE solution 3
SAVE equilibrium_phases 3
END
"""


def pacote(esc, dn):
    return f"""USE solution 3
USE equilibrium_phases 3
GAS_PHASE 1
 -fixed_pressure
 -pressure {esc['patm']:g}
 -temperature {esc['T']:g}
 CO2(g) 0
 H2O(g) 0
REACTION 1
 CO2 1
 {dn:.5g} moles
SAVE solution 3
SAVE equilibrium_phases 3
END
"""


def evap_bloco(esc, fs):
    qs = " ".join(f"{f * MOL_H2O_KG:.4f}" for f in fs)
    return f"""USE solution 3
USE equilibrium_phases 3
REACTION 1
 H2O -1
 {qs} moles
END
"""


# ---------------------------------------------------------------------------
def cronograma(yfun, f_ini, nw_ini, dn_max, c_frac, f_alvo):
    dns, nw, f = [], nw_ini, f_ini
    while f < f_alvo and len(dns) < 4000:
        y = yfun(f)
        r = y / (1 - y)
        dn = float(f"{min(dn_max, c_frac * nw / r):.4g}")
        dns.append(dn)
        nw -= dn * r
        f = 1 - nw / MOL_H2O_KG
    return dns


def pre_rodadas(esc, n0, tmp):
    """y0 (H2O no gas em equilibrio com a salmoura com CO2), a_w0 e o caminho a_w(f) por evaporacao."""
    base = cabecalho("pre", esc) + saida("pre") + bloco_inicial(esc, n0)
    # y0: um pacote grande de CO2 seco sobre o estado de partida
    y0txt = base + pacote(esc, 20.0)
    p0 = os.path.join(tmp, "pre_y0.pqi")
    open(p0, "w").write(y0txt)
    r = vc.run_pqi(p0)
    last = r["tabela"][-1]
    y0 = last["yh2o"]
    aw0 = r["tabela"][2]["aw"]                    # sim 3
    fs = [0.005 * i for i in range(199)]
    evtxt = base + evap_bloco(esc, fs)
    p1 = os.path.join(tmp, "pre_evap.pqi")
    open(p1, "w").write(evtxt)
    r = vc.run_pqi(p1)
    tab = [x for x in r["tabela"] if x["sim"] == 4]
    cam = []
    for x in tab:                                  # so a parte monotona: a ultima parte da evaporacao convergiu mal
        if cam and not (0.0 < x["aw"] <= cam[-1][1] + 1e-9):
            break
        cam.append((1.0 - x["W"], x["aw"]))
    return y0, aw0, cam


def aw_de_f(cam, f):
    if f <= cam[0][0]:
        return cam[0][1]
    for (f0, a0), (f1, a1) in zip(cam, cam[1:]):
        if f0 <= f <= f1:
            return a0 + (a1 - a0) * (f - f0) / (f1 - f0) if f1 > f0 else a0
    return cam[-1][1]


def monta_pacotes(nome, esc, n0, dn_max, c_frac, f_alvo=0.9985, tmp="/tmp", bloco=8):
    """Cronograma em malha fechada: a cada `bloco` pacotes o arquivo e rodado e o proximo bloco usa o y_H2O e a agua W
    efetivamente obtidos no ultimo pacote (y so diminui com a_w, logo r = y/(1-y) usado e um limite superior e o
    cronograma e conservador). dn <= dn_max e <= c_frac da agua restante. Um bloco que o PHREEQC nao resolve tem o
    ultimo dn reduzido pela metade (a simulacao que falhou e lida do erro); os pacotes reduzidos ficam registrados."""
    import re
    y0, aw0, cam = pre_rodadas(esc, n0, tmp)
    dns, reduzidos = [], []
    W, y, f = None, y0, 0.0
    cab = cabecalho(nome, esc, ["# PACOTES: ver manifesto_pqi.json (cronograma em malha fechada)"]) + saida(nome) + bloco_inicial(esc, n0)
    p = os.path.join(tmp, nome + ".pqi")
    r_ok = None
    for it in range(400):
        nw = (W if W is not None else 1.0) * MOL_H2O_KG
        novos = cronograma(lambda ff: y, f, nw, dn_max, c_frac, f_alvo)[:bloco] if f < f_alvo else []
        if not novos:
            break
        tent = dns + novos
        txt = cab + "".join(pacote(esc, dn) for dn in tent)
        open(p, "w").write(txt)
        try:
            r = vc.run_pqi(p, timeout=120)
            dns = tent
        except RuntimeError:
            # fallback: um pacote por vez; se o PHREEQC falhar, o dn do pacote e reduzido pela metade (ate 8 vezes)
            for dn in novos:
                for tentativa in range(9):
                    cand = dns + [dn]
                    open(p, "w").write(cab + "".join(pacote(esc, d) for d in cand))
                    try:
                        r = vc.run_pqi(p, timeout=120)
                        dns = cand
                        break
                    except RuntimeError:
                        dn = float(f"{dn / 2:.4g}")
                        reduzidos.append((len(dns), dn))
                else:
                    raise RuntimeError(f"{nome}: pacote {len(dns)} nao converge mesmo com dn = {dn}")
        pk = [x for x in r["tabela"] if x["sim"] >= 4]
        ruins = [i for i, x in enumerate(pk) if x["alk"] < 1e-3]
        while ruins:                                # solucao espuria (ALK ~ 0, pH ~ 3): reduz o dn do pacote e repete
            k = ruins[0]
            dns[k] = float(f"{dns[k] / 2:.4g}")
            reduzidos.append((k, dns[k]))
            dns = dns[:k + 1]
            open(p, "w").write(cab + "".join(pacote(esc, d) for d in dns))
            try:
                r = vc.run_pqi(p, timeout=120)
            except RuntimeError:
                dns[k] = float(f"{dns[k] / 2:.4g}")
                continue
            pk = [x for x in r["tabela"] if x["sim"] >= 4]
            ruins = [i for i, x in enumerate(pk) if x["alk"] < 1e-3]
        W, y, f = pk[-1]["W"], pk[-1]["yh2o"], 1.0 - pk[-1]["W"]
        r_ok = r
    if r_ok is None or f < f_alvo - 1e-3:
        raise RuntimeError(f"{nome}: nao chegou a {f_alvo} (f = {f})")
    txt = cabecalho(nome, esc, [f"# PACOTES: {len(dns)} (dn <= {dn_max:g} mol e <= {c_frac:.0%} da agua restante; "
                                f"cronograma em malha fechada, blocos de {bloco})"]) + saida(nome) + bloco_inicial(esc, n0)
    txt += "".join(pacote(esc, dn) for dn in dns)
    open(p, "w").write(txt)
    return txt, dns, vc.run_pqi(p, timeout=120), reduzidos


def copia_bateria(origem, destino):
    txt = open(origem, "rb").read().decode("ascii", errors="replace").replace("\r\n", "\n").split("\n")
    out, trocou = [], False
    for l in txt:
        if not trocou and l.strip().upper().startswith("DATABASE"):
            out.append("DATABASE " + vc.DB_PITZER)
            trocou = True
        else:
            out.append(l)
    open(destino, "w", newline="\n").write("\n".join(out))


def main():
    os.makedirs(PQI, exist_ok=True)
    tmp = os.path.join(PQI, ".tmp")
    os.makedirs(tmp, exist_ok=True)
    man = {}
    jobs = [("v08_B4_50C", "50C", 4.8, 200.0, 0.08), ("v08_B4_50C_metade", "50C", 4.8, 100.0, 0.04),
            ("v08_B4_50C_cal23p8", "50C", 23.8, 200.0, 0.08), ("v08_B4_50C_charge", "50C", 4.8, 200.0, 0.08),
            ("v08_B4_60C_ponte", "60C", 23.8, 200.0, 0.08)]
    for nome, e, n0, dmax, cf in jobs:
        esc = dict(ESC[e], n0=n0)
        if nome == "v08_B4_50C_charge":
            esc["ph"] = "7.0 charge"
        txt, dns, r, red = monta_pacotes(nome, esc, n0, dmax, cf, tmp=tmp)
        open(os.path.join(PQI, nome + ".pqi"), "w", newline="\n").write(txt)
        man[nome] = {"tipo": "pacotes", "cenario": e, "n0": n0, "dn_max": dmax, "c_frac": cf, "dn": dns,
                     "n_pacotes": len(dns), "sim_primeiro_pacote": 4, "pacotes_reduzidos": red}
    # variante por evaporacao (REACTION H2O -1) a 50 C
    esc = dict(ESC["50C"], n0=4.8)
    fs = [0.01 * i for i in range(100)]
    txt = cabecalho("v08_B4_50C_evap", esc, ["# SECAGEM: REACTION H2O -1 em 100 passos (0 a 99 %), sem troca de CO2 (B4 original)"]) \
        + saida("v08_B4_50C_evap") + bloco_inicial(esc, 4.8) + evap_bloco(esc, fs)
    open(os.path.join(PQI, "v08_B4_50C_evap.pqi"), "w", newline="\n").write(txt)
    man["v08_B4_50C_evap"] = {"tipo": "evap", "cenario": "50C", "n0": 4.8, "f": fs}
    # copias da bateria
    copia_bateria(BATERIA + "/02_secagem_e_sal/B4_calcita_chegada_secagem.pqi",
                  os.path.join(PQI, "B4_calcita_chegada_secagem_bateria.pqi"))
    copia_bateria(BATERIA + "/04_dryout_1D_mecanismos/D4_adveccao_gas_CO2_calcita.pqi",
                  os.path.join(PQI, "D4_adveccao_gas_CO2_calcita_bateria.pqi"))
    man["B4_calcita_chegada_secagem_bateria"] = {"tipo": "copia", "origem": "02_secagem_e_sal/B4_calcita_chegada_secagem.pqi"}
    man["D4_adveccao_gas_CO2_calcita_bateria"] = {"tipo": "copia", "origem": "04_dryout_1D_mecanismos/D4_adveccao_gas_CO2_calcita.pqi"}
    json.dump(man, open(os.path.join(PQI, "manifesto_pqi.json"), "w"), indent=1)
    # checagem ASCII
    res = {}
    for f in sorted(os.listdir(PQI)):
        if f.endswith(".pqi"):
            ok, txt = vc.checa_ascii(os.path.join(PQI, f), levantar=False)
            res[f] = {"ok": ok, "saida": txt[-400:]}
    json.dump(res, open(os.path.join(AQUI, "resultados", "checagem_pqi.json"), "w"), indent=1)
    bad = [f for f, v in res.items() if not v["ok"]]
    print("pqi gerados:", len(res), "reprovados:", bad)
    for f in bad:
        print(f, res[f]["saida"])


if __name__ == "__main__":
    main()
