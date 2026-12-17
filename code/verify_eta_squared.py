"""Check that the repaired eta_squared() agrees with stage4_anova.json.

Feeds the archived 120 runs straight into stage4_variance.eta_squared(), so no
simulation is re-run. If the two disagree, one of them is wrong and the paper's
numbers cannot be trusted.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def main():
    with open(os.path.join(RES, "stage4_variance.json"), encoding="utf-8") as fh:
        rows = [r for r in json.load(fh)["rows"] if not r.get("err")]
    with open(os.path.join(RES, "stage4_anova.json"), encoding="utf-8") as fh:
        ref = json.load(fh)["main_logJ"]["terms"]

    from stage4_variance import eta_squared

    ok = True
    for key, names in (("logJ", {"A": "A_alg", "B": "B_fit", "AB": "AB", "E": "resid"}),
                       ("rank", {"A": "A_alg", "B": "B_fit", "AB": "AB", "E": "resid"})):
        e = eta_squared([dict(r) for r in rows], key)
        print(f"response = {key}   n/cell={e['n_per_cell']}  df_E={e['df_e']}  "
              f"MS_E={e['ms_e']:.5g}")
        print(f"  {'term':<4}{'eta_squared':>14}{'from anova':>14}{'diff':>12}")
        for term, k in names.items():
            got = e["eta"][k]
            want = ref[term]["eta2"] if key == "logJ" else None
            if key == "logJ":
                d = got - want
                flag = "" if abs(d) < 5e-5 else "  <-- MISMATCH"
                ok &= abs(d) < 5e-5
                print(f"  {term:<4}{got:>14.6f}{want:>14.6f}{d:>12.2e}{flag}")
            else:
                print(f"  {term:<4}{got:>14.6f}")
        print(f"  sum of A+B+AB+resid = {sum(e['eta'][k] for k in names.values()):.6f}")
        if key == "logJ":
            print(f"  F:  A={e['test']['A']['F']:.2f} (p={e['test']['A']['p']:.3g})"
                  f"   B={e['test']['B']['F']:.1f} (p={e['test']['B']['p']:.2g})"
                  f"   AB={e['test']['AB']['F']:.2f} (p={e['test']['AB']['p']:.2g})")
        print()

    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
