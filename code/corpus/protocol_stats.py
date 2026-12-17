# -*- coding: utf-8 -*-
"""补两个维度，把『可补充』的证据做实。"""
import json, re, collections, os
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

cnt = collections.Counter()
per = []
for d in rows:
    r = m.get(d["doi"])
    blob = ((r["title"] + " " + r["abstract"]) if r else d["title"]).lower()
    hit = [a for a in ALG if a in blob]
    for a in hit:
        cnt[a] += 1
    per.append((d["doi"], hit))

print("=== 1. %d 篇里出现的元启发式算法种类 ===" % len(rows))
print("  不同算法名命中: %d 种" % len(cnt))
for a, c in cnt.most_common(20):
    print("    %-24s %d 篇" % (a, c))
only1 = sum(1 for _, h in per if len(h) == 1)
print("  只提到 1 个算法的: %d 篇（内部无法做算法间比较）" % only1)

SUP = re.compile(r'(superior|outperform|better than|more effective|'
                 r'significantly (better|improv)|exceed)', re.I)
STA = re.compile(r'(wilcoxon|friedman|mann|kruskal|p\s*[<=]\s*0?\.\d|'
                 r'statistical(ly)? significan|confidence interval|anova)', re.I)
ns = nt = both = 0
for d in rows:
    r = m.get(d["doi"])
    ab = r["abstract"] if r else ""
    s, t = bool(SUP.search(ab)), bool(STA.search(ab))
    ns += s; nt += t; both += (s and t)

print("\n=== 2. 摘要层面（%d 篇 ADRC×算法）===" % len(rows))
print("  含『优于/超过』类断言: %d 篇 (%.0f%%)" % (ns, 100.0 * ns / len(rows)))
print("  含统计检验术语      : %d 篇 (%.0f%%)" % (nt, 100.0 * nt / len(rows)))
print("  既有断言又有统计    : %d 篇" % both)

print("\n=== 3. 报告规范项（摘要+标题级）===")
for kw, lab in [("ablation", "消融"), ("sensitivity", "敏感性"),
                ("robust", "鲁棒性"), ("parameter range", "参数范围"),
                ("initial", "初始化"), ("convergence", "收敛")]:
    n = sum(1 for d in rows
            if (m.get(d["doi"]) or {"title": "", "abstract": ""})
            and kw in ((m.get(d["doi"]) or {}).get("title", "") + " "
                       + (m.get(d["doi"]) or {}).get("abstract", "")).lower())
    print("  %-8s %2d 篇 (%3.0f%%)" % (lab, n, 100.0 * n / len(rows)))

print("\n=== 4. 引用锚点的另一种口径：谁引了『任何一篇被引>5000 的方法论经典』===")
print("  （%d 篇中，引到非参数统计三篇之一的只有 %d 篇）"
      % (len(rows), sum(1 for r in rows if any("nonparametric" in a.lower() or
                                                "non-parametric" in a.lower() for a in r["anchors"]))))
