import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# confere b_S0_N800 contra os VTU armazenados (leitura com vtk), e law_ratio do VTU com Y = omega*S_l
import vtk, numpy as np, re
from vtk.util.numpy_support import vtk_to_numpy
V = (RP.V3_DIR_STR + "/v3_campos")
pvd = open(V + ".pvd").read()
ent = re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', pvd)
SF = (RP.CCS_STR + "/07_validacao_saltfines/V10_deposito_sal/resultados/saltfines")
b = np.load(SF + "/b_S0_N800.npz")
def rd(fn):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    cd, pd = g.GetCellData(), g.GetPointData()
    src = cd if cd.GetNumberOfArrays() else pd
    names = [src.GetArrayName(i) for i in range(src.GetNumberOfArrays())]
    pts = vtk_to_numpy(g.GetPoints().GetData())[:, 0]
    out = {n: vtk_to_numpy(src.GetArray(n)) for n in names}
    return pts, out, names, src is cd, g
import os
print(len(ent), ent[:3])
pts, out, names, iscell, g = rd(os.path.join(os.path.dirname(V), ent[-1][1]))
print(names, iscell, g.GetNumberOfCells(), g.GetNumberOfPoints())
def percell(g, arr):
    ids = vtk.vtkIdList(); xs = []; v = []
    for c in range(g.GetNumberOfCells()):
        g.GetCellPoints(c, ids); p0 = ids.GetId(0); p1 = ids.GetId(1)
        xs.append(0.5*(g.GetPoint(p0)[0] + g.GetPoint(p1)[0])); v.append(arr[p0])
    o = np.argsort(xs); return np.array(xs)[o], np.array(v)[o]
mp = {"S_l": "Saturacao_liquido", "S_g": "Saturacao_gas", "Sa": "Sal_retido", "A": "Sal_suspenso", "phi": "Porosidade", "omega": "Salinidade_omega"}
mx = 0
for ts, fn in ent[1:]:
    t = float(ts); k = np.argmin(abs(b["t"] - t))
    if abs(b["t"][k] - t) > 1e-6: print("no match", t); continue
    pts, out, names, iscell, g = rd(os.path.join(os.path.dirname(V), fn))
    for kk, nm in mp.items():
        xs, v = percell(g, out[nm])
        mx = max(mx, np.abs(v - b[kk][k]).max())
print("max |VTU - b_S0_N800| over 18 snapshots, 6 fields:", mx)
