# -*- coding: utf-8 -*-
"""audit_stage14.py — 复算并核对 S5.10 与正文中的新结果。"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
DOC = os.path.join(HERE, "..", "paper", "manuscript_TIMC.md")
S5 = os.path.join(HERE, "..", "paper", "Supplementary_S5_moved_tables.md")

a = json.load(open(os.path.join(R, "stage14_analysis.json"), encoding="utf-8"))
ms = open(DOC, encoding="utf-8").read()
s5 = open(S5, encoding="utf-8").read()
checks = []


def chk(name, cond, shown):
    checks.append((name, bool(cond), shown))


f = a["factorial_3x5"]
chk("eta sum closes", abs(f["eta_sum"] - 1.0) < 1e-9, f["eta_sum"])
chk("SS partition", abs(f["ss_alg"] + f["ss_fit"] + f["ss_interaction"]
                        + f["ss_error"] - f["ss_total"]) < 1e-8, f)
chk("n runs", f["n_runs"] == 179 and "179" in s5, f["n_runs"])
chk("eta Fit 3-level", abs(f["eta_fit"] - 0.97777) < 5e-5 and "0.97777" in s5, f["eta_fit"])
chk("eta Alg 3-level", abs(f["eta_alg"] - 0.00074) < 5e-5 and "0.00074" in s5, f["eta_alg"])
chk("eta interaction 3-level", abs(f["eta_interaction"] - 0.00886) < 5e-5, f["eta_interaction"])
chk("eta error 3-level", abs(f["eta_error"] - 0.01263) < 5e-5, f["eta_error"])
g = a["factorial_2x5_reasonable"]
chk("eta sum 2-level", abs(g["eta_sum"] - 1.0) < 1e-9, g["eta_sum"])
chk("eta Fit 2-level", abs(g["eta_fit"] - 0.02111) < 5e-5 and "0.02111" in s5, g["eta_fit"])
chk("eta Alg 2-level", abs(g["eta_alg"] - 0.41633) < 5e-5 and "0.41633" in s5, g["eta_alg"])
chk("reversal", g["eta_alg"] > g["eta_fit"] and "reversal" in s5, g)
w = a["within_cell_eta_alg"]
chk("within cells", all(abs(w[k] - v) < 5e-5 for k, v in
                        (("F0", 0.41572), ("A1", 0.37327), ("H", 0.51858)))
    and "0.4157" in s5 and "0.3733" in s5 and "0.5186" in s5, w)
n = a["H_on_neutral"]
chk("neutral refit", all(abs(n[v]["eta_alg"] - x) < 5e-5 for v, x in
                         (("N0", 0.52656), ("N+", 0.54381), ("N-", 0.40143)))
    and "0.5266" in s5 and "0.5438" in s5 and "0.4014" in s5, n)
chk("checks", a["checks"] == dict(H1=True, H2=True, H3=True)
    and "H1 passes" in ms and "H2 and H3 pass" in ms, a["checks"])
chk("D16/D17", "D16" in ms and "D17" in ms and "179 of 180" in s5, None)

bad = [c for c in checks if not c[1]]
print("stage14 审计：通过 %d，未通过 %d" % (len(checks) - len(bad), len(bad)))
for name, ok, shown in bad:
    print("CHECK", name, shown)
