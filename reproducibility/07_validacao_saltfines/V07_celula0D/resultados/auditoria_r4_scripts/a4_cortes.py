import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
# Auditoria r4: as 2 rodadas da varredura com corte no passo do inicio, conferidas com (h_real/h - eps) R0(r h_real/h)
import json, glob
R = (RP.CCS_STR + "/07_validacao_saltfines/V07_celula0D/resultados")
for f in sorted(glob.glob(R + "/onset_eps/*.json")):
    e = json.load(open(f))
    if e["cortes_nesta_rodada"] == 0: continue
    K, r, eps = e["K"], e["dt_sobre_tau"], e["eps_real"]
    for frac in (0.5,):
        rr = r * frac; R0 = K * (1 + rr) / (K + rr); pred = (frac - eps) * R0
        print(e["ref"], e["eps_pedido"], "razao", round(e["razao"], 6), "pred passo real (h/2)", round(pred, 6), "dev %.2e" % abs(e["razao"] / pred - 1))
for l in open("a4_fd.jsonl"):
    e = json.loads(l)
    if e["cortes"]:
        frac = e["dt_on"] / e["dt"]; rr = e["r"] * frac; R0 = e["K"] * (1 + rr) / (e["K"] + rr)
        pred = (frac - e["eps_real"]) * R0
        print("a4:", e["ref"], e["eps_pedido"], "frac", frac, "razao", round(e["razao"], 6), "pred", round(pred, 6), "dev %.2e" % abs(e["razao"] / pred - 1))
print("a4_fd: rodadas", sum(1 for _ in open("a4_fd.jsonl")), "dev max sem corte %.2e" % max(json.loads(l)["dev"] for l in open("a4_fd.jsonl") if not json.loads(l)["cortes"]),
      "Psi dev max %.2e" % max(abs(json.loads(l)["Psi_on"] / json.loads(l)["Psi_pred"] - 1) for l in open("a4_fd.jsonl") if not json.loads(l)["cortes"]),
      "inicio errado", sum(json.loads(l)["n_on"] != json.loads(l)["n_prev"] for l in open("a4_fd.jsonl")))
