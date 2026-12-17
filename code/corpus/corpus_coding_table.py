# -*- coding: utf-8 -*-
"""Re-export the per-paper codes behind Table 1 from the stored OpenAlex snapshot.

Rules are exactly those of protocol_stats.py (no re-coding, no changes to counts):
  assertion   : SUP regex on abstract
  test        : STA regex on abstract
  ablation / range / sensitivity : keyword in title+abstract
  n_alg       : count of distinct optimiser names hit in title+abstract
Missing abstract -> empty string, flags False, marked 'no abstract'.
"""
import json, re, csv, sys, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

tgt = json.load(open(os.path.join(ROOT, "data", "corpus", "openalex_targets.json"), encoding="utf-8"))
cp = json.load(open(os.path.join(ROOT, "data", "corpus", "citation_protocol.json"), encoding="utf-8"))
rows = cp["rows"]
m = {r["doi"]: r for r in tgt["merged"] if r.get("doi")}

ALG = ['genetic algorithm', 'particle swarm', 'grey wolf', 'whale', 'sparrow',
       'differential evolution', 'harris hawk', 'slime mould', 'ant colony',
       'bat algorithm', 'cuckoo', 'firefly', 'gravitational', 'salp',
       'moth-flame', 'dragonfly', 'grasshopper', 'mayfly', 'seagull', 'pelican',
       'aquila', 'hummingbird', 'sine cosine', 'teaching-learning', 'tabu',
       'simulated annealing', 'bee colony', 'krill', 'bacterial', 'harmony search',
       'shuffled frog', 'bald eagle', 'white shark', 'horse herd', 'lemming',
       'pigeon', 'dung beetle', 'remora', 'coat optimization', 'rime',
       'golden jackal', 'marine predators', 'african vulture', 'gazelle',
       'kepler', 'naked mole', 'reptile', 'capuchin', 'artificial ecosystem',
       'brainstorm', 'queen bee', 'tunicate', 'shepherd', 'billiards']

SUP = re.compile(r'(superior|outperform|better than|more effective|'
                 r'significantly (better|improv)|exceed)', re.I)
STA = re.compile(r'(wilcoxon|friedman|mann|kruskal|p\s*[<=]\s*0?\.\d|'
                 r'statistical(ly)? significan|confidence interval|anova)', re.I)
KW = [("ablation", "ablation"), ("parameter range", "range"),
      ("sensitivity", "sensitivity")]

out = []
for i, d in enumerate(rows, 1):
    r = m.get(d["doi"])
    ab = (r.get("abstract") or "") if r else ""
    blob = ((r["title"] + " " + ab) if r else d["title"]).lower()
    has_ab = bool(ab)
    sup = bool(SUP.search(ab))
    sta = bool(STA.search(ab))
    alg = sorted({a for a in ALG if a in blob})
    kw = {k: (k in blob) for k, _ in KW}
    out.append(dict(
        n=i, doi=d["doi"], year=d.get("year", ""), has_abstract=int(has_ab),
        assertion=int(sup), test=int(sta), both=int(sup and sta),
        ablation=int(kw["ablation"]), range=int(kw["parameter range"]),
        sensitivity=int(kw["sensitivity"]), n_alg=len(alg),
        one_opt=int(len(alg) <= 1), algs=";".join(alg),
        anchor=d.get("n_anchor", 0),
    ))

# same row order as S2.3 (DOI table), so the two tables can be read side by side
s2 = open(os.path.join(ROOT, "paper", "Supplementary_S2_corpus.md"), encoding="utf-8").read()
s23 = s2.split("## S2.3")[1].split("## S2.4")[0] if "## S2.3" in s2 else s2
order = [m.group(1) for m in re.finditer(r'^\| \d+ \| ([^|]+) \|', s23, re.M)]
if order and set(order) == {r["doi"] for r in out}:
    idx = {r["doi"]: r for r in out}
    out = [idx[d] for d in order]
    for i, r in enumerate(out, 1):
        r["n"] = i

hdr = ["n", "doi", "year", "has_abstract", "assertion", "test", "both",
       "ablation", "range", "sensitivity", "n_alg", "one_opt", "algs", "anchor"]
with open(os.path.join(ROOT, "data", "corpus", "corpus_coding_74.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=hdr)
    w.writeheader()
    w.writerows(out)

tot = {k: sum(r[k] for r in out) for k in
       ["assertion", "test", "both", "ablation", "range", "sensitivity", "one_opt"]}
print(json.dumps(tot, indent=1))
print("no abstract:", [r["doi"] for r in out if not r["has_abstract"]])
if "--md" in sys.argv:
    print("\n| # | DOI | Abs | Assert | Test | Both | Abl | Range | Sens | Alg | One |")
    print("|---:|---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|---:|:--:|")
    for r in out:
        b = lambda v: "Y" if v else "-"
        print("| %d | %s | %s | %s | %s | %s | %s | %s | %s | %d | %s |" % (
            r["n"], r["doi"], b(r["has_abstract"]), b(r["assertion"]), b(r["test"]),
            b(r["both"]), b(r["ablation"]), b(r["range"]), b(r["sensitivity"]),
            r["n_alg"], b(r["one_opt"])))
