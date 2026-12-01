# -*- coding: utf-8 -*-
"""Converte os perfis das rodadas de roda_tc.py e roda_controle.py (resultados/<id>.npz) em series VTK.

As rodadas gravam os perfis de todos os campos em cada amostra, mas nao gravam VTK. Este script
escreve, para cada rodada, o mesmo par de saidas que o `Recorder` do pacote grava em
`saltfines run`, e mais uma serie indexada pelo volume injetado:

    vtk/<id>_campos.pvd                   serie temporal; timestep = t adimensional, como no pacote
    vtk/<id>_campos_pvi.pvd               os mesmos VTU; timestep = PVI_100, arredondado a 1e-9
    vtk/<id>_campos/<id>_campos_<k>.vtu   k = 0 e o estado inicial; k >= 1, as amostras da rodada

Cada VTU reproduz o leiaute do Firedrake para DG0 em malha 1D: duas pontas por celula (pontos
descontinuos), celulas VTK_LINE e PointData com o valor da celula nas duas pontas. Os 11 campos
do pacote vem primeiro, com os nomes de `saltfines.outputs.VTK_FIELDS` (Saturacao_gas, ...,
k_sobre_k0); seguem os demais perfis do .npz com o nome interno (C, Y, D, s_hat, lam_t, z, chi,
w_g, f, psi_*, krg, krw, r_*). FieldData: TimeValue (t), PVI (do proprio dominio) e PVI_100
(do dominio de L = 100, a convencao das amostras de roda_tc.py); nas rodadas que gravam a vazao
(roda_controle.py), tambem u_ratio e p_ratio, a vazao e a sobrepressao no poco relativas.

Com a vazao limitada pela pressao (use_pressure_control), o PVI e a integral de u e deixa de ser
t * u0/(phi0 L): PVI e PVI_100 vem entao das amostras da rodada. A serie _pvi.pvd existe para
isso: as rodadas de roda_controle.py amostram nos mesmos PVI, de modo que, abertas juntas no
ParaView por essa serie, os quadros se correspondem no mesmo volume injetado.

O estado inicial nao esta no .npz: e o snapshot de um Model recem-criado com os Params gravados
no .json da rodada, avaliado pela mesma funcao do harness que gravou as amostras.

Cada arquivo e relido depois de escrito e comparado com o .npz (geometria e todos os campos).

Uso:
    PY=python3
    OMP_NUM_THREADS=1 $PY converte_vtk.py                       # todas as rodadas completas
    OMP_NUM_THREADS=1 $PY converte_vtk.py TC-B BC-hist_N1000    # so estas
    OMP_NUM_THREADS=1 $PY converte_vtk.py --espera VR-bc_N4000  # espera a rodada terminar e converte
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
RES = AQUI / "resultados"
SAIDA = AQUI / "vtk"
sys.path.insert(0, str(AQUI.parent))            # harness_saltfines

# nomes do pacote (saltfines.outputs.VTK_FIELDS), na mesma ordem
PACOTE = (("S_g", "Saturacao_gas"), ("S_l", "Saturacao_liquido"), ("omega", "Salinidade_omega"),
          ("A", "Sal_suspenso"), ("Sa", "Sal_retido"), ("P", "Finos_suspensos"), ("Sf", "Finos_retidos"),
          ("N", "Finos_aderidos"), ("M", "Mineral_dissolvido"), ("phi", "Porosidade"), ("kappa", "k_sobre_k0"))
DEMAIS = ("C", "Y", "D", "s_hat", "lam_t", "z", "chi", "w_g", "f", "psi_l", "psi_g", "psi_salt", "psi_fines",
          "krg", "krw", "r_cry", "r_dis_susp", "r_dis_ret", "r_ret_salt", "r_ret_fines", "r_dissolution",
          "r_solute_source", "r_fines_release", "r_detach", "r_g_pore", "r_g_rock", "r_theta_dry")


def rodadas_completas():
    """Rodadas de roda_tc.py e roda_controle.py com .json e .npz (o .json e escrito por ultimo)."""
    ids = []
    for pj in sorted(RES.glob("*.json")):
        try:
            j = json.load(open(pj, encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(j, dict) and "amostras" in j and "params" in j and (RES / f"{pj.stem}.npz").exists():
            ids.append(pj.stem)
    return ids


def campos(chaves):
    """[(chave no .npz/snapshot, nome no VTU)]: os do pacote primeiro, depois os demais."""
    ordem = [(k, n) for k, n in PACOTE] + [(k, k) for k in DEMAIS]
    usados = [k for k, _ in ordem]
    faltam = [k for k, _ in PACOTE if k not in chaves]
    assert not faltam, f"campos do pacote ausentes: {faltam}"
    return [(k, n) for k, n in ordem if k in chaves] + [(k, k) for k in sorted(chaves) if k not in usados]


def grade(L, N):
    """Pontos descontinuos (2 por celula), conectividade e offsets no leiaute do Firedrake."""
    bordas = np.linspace(0.0, L, N + 1)
    pts = np.zeros((2 * N, 3))
    pts[0::2, 0], pts[1::2, 0] = bordas[:-1], bordas[1:]
    conn = np.empty((N, 2), dtype=np.int64)
    conn[:, 0], conn[:, 1] = 2 * np.arange(N) + 1, 2 * np.arange(N)
    return pts, conn.ravel(), np.arange(0, 2 * N + 1, 2, dtype=np.int64), 0.5 * (bordas[:-1] + bordas[1:])


def escreve_vtu(caminho, pts, conn, offs, perfil, lista, campo_dados):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    g = vtk.vtkUnstructuredGrid()
    p = vtk.vtkPoints()
    p.SetData(numpy_to_vtk(pts, deep=True))
    g.SetPoints(p)
    cel = vtk.vtkCellArray()
    cel.SetData(numpy_to_vtkIdTypeArray(offs, deep=True), numpy_to_vtkIdTypeArray(conn, deep=True))
    g.SetCells(vtk.VTK_LINE, cel)
    for chave, nome in lista:
        a = numpy_to_vtk(np.ascontiguousarray(np.repeat(np.asarray(perfil[chave], dtype=np.float64), 2)), deep=True)
        a.SetName(nome)
        g.GetPointData().AddArray(a)
    g.GetPointData().SetActiveScalars(PACOTE[0][1])
    for nome, v in campo_dados.items():
        a = vtk.vtkDoubleArray()
        a.SetName(nome)
        a.InsertNextValue(float(v))
        g.GetFieldData().AddArray(a)
    w = vtk.vtkXMLUnstructuredGridWriter()
    w.SetFileName(str(caminho))
    w.SetInputData(g)
    w.SetDataModeToAppended()
    w.EncodeAppendedDataOff()
    w.SetCompressorTypeToZLib()
    if not w.Write():
        raise RuntimeError(f"falha ao escrever {caminho}")


def confere_vtu(caminho, pts, conn, perfil, lista, campo_dados):
    """Rele o VTU e devolve a maior diferenca absoluta contra os dados de origem."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(caminho))
    r.Update()
    g = r.GetOutput()
    assert g.GetNumberOfCells() == len(conn) // 2 and g.GetNumberOfPoints() == len(pts)
    dif = float(np.max(np.abs(vtk_to_numpy(g.GetPoints().GetData()) - pts)))
    assert np.array_equal(vtk_to_numpy(g.GetCells().GetConnectivityArray()), conn)
    pd = g.GetPointData()
    assert pd.GetNumberOfArrays() == len(lista)
    for chave, nome in lista:
        v = vtk_to_numpy(pd.GetArray(nome))
        assert np.array_equal(v[0::2], v[1::2])
        dif = max(dif, float(np.max(np.abs(v[0::2] - np.asarray(perfil[chave], dtype=np.float64)))))
    fdados = g.GetFieldData()
    assert fdados.GetNumberOfArrays() == len(campo_dados)
    for nome, v in campo_dados.items():
        dif = max(dif, abs(fdados.GetArray(nome).GetValue(0) - float(v)))
    return dif


def estado_inicial(params, chaves):
    """Snapshot do Model recem-criado com os Params da rodada (a mesma funcao que gravou as amostras)."""
    from saltfines import Model, Params
    import harness_saltfines as H
    p = Params().replace(**params)
    assert p.to_dict() == params
    s = H.snapshot(Model(p), extra_rates=True)
    assert abs(s["t"]) < 1e-15
    faltam = set(chaves) - set(s)
    assert not faltam, f"snapshot inicial sem {sorted(faltam)}"
    return s


def colecao(caminho, linhas):
    caminho.write_text('<?xml version="1.0" ?>\n'
                       '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">\n'
                       '<Collection>\n' + "\n".join(linhas) + "\n</Collection>\n</VTKFile>\n", encoding="utf-8")


def converte(rid):
    t0 = time.time()
    j = json.load(open(RES / f"{rid}.json", encoding="utf-8"))
    z = np.load(RES / f"{rid}.npz")
    chaves = [k[2:] for k in z.files if k.startswith("p_")]
    perfis = {k: z["p_" + k] for k in chaves}
    tempos = np.asarray(z["amostra_t"], dtype=float)
    L, N, par = float(j["L"]), int(j["N"]), j["params"]
    amostra = {a["t"]: a for a in j["amostras"]}                    # roda_controle.py grava tambem t = 0
    assert len(amostra) == len(j["amostras"]) and [t for t in amostra if t > 0.0] == tempos.tolist(), \
        "as amostras do .json e do .npz nao casam"
    assert all(perfis[k].shape == (len(tempos), N) for k in chaves)
    pts, conn, offs, centros = grade(L, N)
    assert np.max(np.abs(centros - z["x"])) < 1e-9 * max(1.0, L), "malha do .npz difere da grade uniforme"
    lista = campos(chaves)
    escala = par["u_darcy"] / (par["porosidade"] * L)           # t -> PVI do proprio dominio
    escala100 = par["u_darcy"] / (par["porosidade"] * 100.0)    # t -> PVI do dominio de L = 100
    controle = bool(par.get("use_pressure_control"))            # PVI = integral de u: o das amostras
    assert not controle or L == 100.0, "vazao limitada pela pressao: so no dominio de L = 100"

    def dados(t):
        a = amostra.get(t, {})
        d = {"TimeValue": t, "PVI": t * escala, "PVI_100": t * escala100}
        if controle:
            d["PVI"] = d["PVI_100"] = a["pvi"] if t > 0.0 else 0.0
        d.update({c: a[c] for c in ("u_ratio", "p_ratio") if c in a})
        return d

    pasta = SAIDA / f"{rid}_campos"
    pasta.mkdir(parents=True, exist_ok=True)
    for velho in pasta.glob(f"{rid}_campos_*.vtu"):                # reconversao: sem arquivos orfaos
        velho.unlink()
    inicial = estado_inicial(par, chaves)
    estados = [(0.0, {k: inicial[k] for k in chaves})]
    estados += [(float(t), {k: perfis[k][i] for k in chaves}) for i, t in enumerate(tempos)]

    linhas, linhas_pvi, dif = [], [], 0.0
    for k, (t, perfil) in enumerate(estados):
        nome = f"{rid}_campos_{k}.vtu"
        caminho = pasta / nome
        campo_dados = dados(t)
        escreve_vtu(caminho, pts, conn, offs, perfil, lista, campo_dados)
        dif = max(dif, confere_vtu(caminho, pts, conn, perfil, lista, campo_dados))
        linhas.append(f'<DataSet timestep="{t!r}" file="{rid}_campos/{nome}" />')
        linhas_pvi.append(f'<DataSet timestep="{round(campo_dados["PVI_100"], 9)!r}" file="{rid}_campos/{nome}" />')
    pvd = SAIDA / f"{rid}_campos.pvd"
    colecao(pvd, linhas)
    colecao(SAIDA / f"{rid}_campos_pvi.pvd", linhas_pvi)
    mb = sum(f.stat().st_size for f in pasta.glob("*.vtu")) / 2**20
    print(f"[{rid}] {len(estados)} instantes (t = 0 a {estados[-1][0]:g}; PVI_100 ate {campo_dados['PVI_100']:g}), "
          f"{N} celulas, {len(lista)} campos, {mb:.1f} MB; releitura: dif. max {dif:.1e}; "
          f"{time.time() - t0:.1f} s", flush=True)
    assert dif == 0.0, f"{rid}: VTU relido difere do .npz ({dif})"
    return pvd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*", help="rodadas (padrao: todas as completas)")
    ap.add_argument("--espera", action="store_true",
                    help="espera as rodadas dadas terminarem (.json gravado) antes de converter")
    a = ap.parse_args()
    ids = a.ids or rodadas_completas()
    if a.espera:
        pendentes = list(ids)
        while pendentes:
            prontas = [r for r in pendentes if r in rodadas_completas()]
            for r in prontas:
                converte(r)
                pendentes.remove(r)
            if pendentes:
                time.sleep(30)
        return
    faltam = [r for r in ids if r not in rodadas_completas()]
    if faltam:
        raise SystemExit(f"rodadas sem .json/.npz completos: {faltam}")
    for r in ids:
        converte(r)
    print(f"{len(ids)} rodadas convertidas em {SAIDA}")


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
