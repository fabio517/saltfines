import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r2 de V12 - r_tol: DIAGNOSTICO DO AUDITOR (nao e rodada do teste). Repete o inicio de A_so_cs_N2000
# (protocolo malha: 2000 celulas, dt_max 0,01, c_s e omega_0 de S1) ate PVI 0,06 com a tolerancia padrao do Newton e com
# tolerancia apertada, para ver se o salt_err de 2,1e-12 em PVI 0,04 vem da tolerancia do Newton.
# A tolerancia e trocada so na memoria deste processo (copia do dicionario saltfines.model.SOLVER_PARAMETERS antes de
# construir o Model); nenhum arquivo do pacote e editado. Fora do mecanismo P1/P2 do harness: usado so como diagnostico.
# Uso: OMP_NUM_THREADS=1 python r_tol.py padrao|apertada
import json, sys
sys.dont_write_bytecode = True
RAIZ = (RP.CCS_STR + "/07_validacao_saltfines")
sys.path.insert(0, RAIZ)
import saltfines.model as sm  # noqa: E402
from harness_saltfines import build_model  # noqa: E402
from saltfines import Params  # noqa: E402

modo = sys.argv[1]
if modo == "apertada":
    sm.SOLVER_PARAMETERS["snes_atol"] = 1.0e-14
    sm.SOLVER_PARAMETERS["snes_rtol"] = 1.0e-13
P = json.load(open((RP.V3_DIR_STR + "/v3_params.json")))
P.update(mesh_cells=2000, dt_max=0.01, c_s=0.14866117705079387, omega_0=0.06513405589264168)
m = build_model(Params.legado(**P))
for a in (0.02, 0.04, 0.06):
    m.advance_to_pvi(a)
    o = m.observables()
    print(f"{modo} pvi {a:.2f} salt_err {o['salt_err']:.3e} fines_err {o['fines_err']:.3e} skin_k {o['skin_k']:.10f} "
          f"cuts {m.n_cuts} steps {m.n_steps}", flush=True)
