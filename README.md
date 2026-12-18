# Reported coefficients, delivered gains and fitness functions in metaheuristic ADRC tuning

Reproducibility package for the manuscript submitted to *Transactions of the Institute of
Measurement and Control*. It contains the ADRC simulation code, the analysis and audit scripts,
the results that back every table and figure, the 74-paper corpus records, and the manuscript and
supplementary files at the version of 18 December 2026. This version carries the
methodological-audit framing and the pre-registered third fitness level of S5.10.

## Layout

```
code/                 simulation, stage experiments, analyses and audits
  adrc_model.py       ADRC plant/controller model (single implementation used throughout)
  adrc_fitness_a1.py  external criterion A1
  stage*.py           factorial, matched-set, held-out and projected-control experiments
  analyze_stage*.py   statistics behind Tables 6-10 and S4/S5
  audit_numbers.py    checks every number quoted in the manuscript against results/
  audit_stage13.py    checks the projected arm of §5.6 against results/stage13_*.json
  stage14_neutral_refit.py  pre-registered third fitness level H, re-optimised from scratch
  analyze_stage14.py  Type I decomposition behind S5.10 and the conditional attribution (D17)
  audit_stage14.py    checks the S5.10 numbers against results/stage14_analysis.json
  count_words.py      MAIN TEXT word count (5 980 / 6 000 at this version)
  code/corpus/        corpus extraction rules (protocol_stats.py, corpus_coding_table.py)
results/              JSON/JSONL outputs of the experiments (figures in results/figures/)
data/corpus/          OpenAlex snapshot (74 records) and per-paper coding CSV
paper/                manuscript and Supplementary S1-S6 (Markdown); S7 (dwell-stride
                      and projection-bound reproduction) is distributed with the submission
```

## Environment

- Python 3.8 (`numpy`, `scipy`, `statsmodels` as used by the scripts) or Python 3.10 for the
  optimisation stages; scripts were run with single-threaded BLAS
  (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`).
- `results/` holds the outputs of the runs; scripts read and write relative to `results/`.

## Quick checks

```
python code/audit_numbers.py       # 0 failed checks
python code/audit_stage13.py       # 24 passed, 0 failed
python code/audit_stage14.py       # 15 passed, 0 failed
python code/count_words.py         # MAIN TEXT 5980 / 6000, abstract 295 words
```

## Main experiments

```
python code/stage4_neutral.py      # scoring expression x feasibility-treatment factorial
python code/stage11_matched_set.py --plants A,B --seeds 12 --workers 10
python code/stage12_scoring_feasibility.py
python code/stage13_gdr_clip.py --plants A,B --seeds 12 --workers 10
python code/analyze_stage11.py     # Tables 6-7, §5.5
python code/analyze_stage12_heldout.py  # 2x2 held-out re-scoring, §6.4 / S5.7
python code/analyze_stage13.py     # projected arm, §5.6 / S4.10
python code/stage14_neutral_refit.py --workers 10  # third fitness level H, S5.10
python code/analyze_stage14.py     # S5.10 decomposition and the A1-vs-H reversal
```

`stage13_gdr_clip.py` runs the projected arm at 120 optimisations (2 plants x 12 seeds x 5
optimisers); its result is `results/stage13_matched_clip.json`, analysed by `analyze_stage13.py`
and checked by `audit_stage13.py`.

`stage14_neutral_refit.py` re-optimises a third fitness level H on plant A (60 runs, 5 algorithms x
12 seeds, 20x20 evaluations), pre-registered in `results/stage14_prereg.md`; `results/stage14_rows.jsonl`
holds the per-run finals and `analyze_stage14.py` writes `results/stage14_analysis.json`. S5.10 reports
both the three-level Fit share (0.978) and the descriptive A1-vs-H reversal (Fit 0.021, Alg 0.416);
the first analysis used a non-partitioning Type III decomposition and is withdrawn as D17.

## Corpus behind Table 1 and Supplementary S2

`code/corpus/protocol_stats.py` computes the eight counts of Table 1 from
`data/corpus/openalex_targets.json` and `data/corpus/citation_protocol.json`;
`code/corpus/corpus_coding_table.py` writes the per-paper CSV reproduced in S2.5 and
`data/corpus/corpus_coding_74.csv`. The counts are abstract-level keyword matches, not a judgement
of each paper; five records carry no abstract in the snapshot.

## Notes

- All statistics are reproducible from the JSON files in `results/`; raw per-run traces and
  third-party PDFs are not included.
- The numbers in the submitted manuscript match these files at commit time; re-running a stage
  on a different BLAS or Python version can change the last digits of optimisation outputs.
- This repository carries no licence file yet.
