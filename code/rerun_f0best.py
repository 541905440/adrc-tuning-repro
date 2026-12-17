# -*- coding: utf-8 -*-
"""Re-run the single literal-F0 run that produced the paper's best optimiser
solution (PSO, seed 6, fal=std, f_best=0.04531) and keep its parameter vector
and closed-loop trace, which stage4b_rawf0.json did not store.

Reproducibility check: f_best and J_ext are compared with the stored row before
the theta is accepted.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_model as m  # noqa: E402
import adrc_pipeline as ap  # noqa: E402
import adrc_fitness_a1 as A1  # noqa: E402
import stage4b_rawf0 as S  # noqa: E402

SEED, ALG, FAL = 6, "PSO", "std"
POP, ITERS = 20, 20


def main():
    ref = None
    with open(os.path.join(HERE, "results", "stage4b_rawf0.json"), encoding="utf-8") as fh:
        for r in json.load(fh)["rows"]:
            if r["alg"] == ALG and r["seed"] == SEED and r["fal"] == FAL:
                ref = r
    print("stored row:", json.dumps({k: ref[k] for k in
          ("f_best", "J_ext", "feasible", "cv", "n_eval")}, ensure_ascii=False), flush=True)

    np.random.seed(SEED)
    trace = []
    func = S.make_func("F0", FAL, trace)
    alg = S.build_alg(ALG, func, SEED, POP, ITERS)
    xb, fb, hist = alg.optimize(return_history=True)
    xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    th = ap.decode(xb)

    ext = A1.evaluate(th, metric="iae", mode=FAL)
    print("rerun : f_best=%.8f J_ext=%.8f feasible=%s cv=%.4f n_eval=%d"
          % (fb, ext["J"], ext["feasible"], ext["cv"], len(trace)), flush=True)
    ok_f = abs(float(fb) - ref["f_best"]) < 1e-9
    ok_j = abs(float(ext["J"]) - ref["J_ext"]) / ref["J_ext"] < 1e-9
    print("matches stored row: f_best=%s  J_ext=%s" % (ok_f, ok_j), flush=True)
    if not (ok_f and ok_j):
        print("!! does not reproduce, not saving")
        return

    d = m.simulate(th, keep=True, fal_mode=FAL)
    tr = np.asarray(d["trace"], dtype=float)
    np.save(os.path.join(HERE, "results", "f0best_trace.npy"), tr)
    with open(os.path.join(HERE, "results", "f0best_theta.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(alg=ALG, seed=SEED, fal=FAL, theta=[float(v) for v in th],
                       x_best=[float(v) for v in xb],
                       f_best=float(fb), J_ext=float(ext["J"]),
                       feasible=bool(ext["feasible"]), cv=float(ext["cv"]),
                       iae=float(d["iae"]), err=float(d["err"]),
                       umax=float(d["umax"]), sat=float(d["sat"])), fh, indent=1)
    print("saved f0best_theta.json and f0best_trace.npy", flush=True)


if __name__ == "__main__":
    main()
