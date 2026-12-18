# Supplementary S2 — the 74-paper corpus, auditable by DOI

This supplement lists every paper in the corpus behind Table 1 of §2.2, with its DOI so that each row can be checked independently. It was prepared in response to the objection that the corpus is not auditable and that a zero count cannot be produced by abstract-level extraction.

## S2.1 What is measured, and from where

The column *statistical-test anchor* is not read from the abstract. It is a reference-list comparison: for each paper, the indexed reference list was intersected with a fixed set of five anchor works — Derrac et al. (2011), two distinct García et al. papers (2008 and 2009), Wilcoxon (1945) and Kruskal & Wallis (1952, "Use of Ranks in One-Criterion Variance Analysis"). This last is the work labelled "Friedman (1952)" in an earlier draft; the correction matters because the Friedman actually cited in the manuscript (reference 14) is the 1937 ranks paper, which is not in the anchor set. The zero is therefore a statement about intersection with these five anchors only: a paper citing Friedman (1937) or any other methodology source outside the set would be coded "no", and the archived data (per-paper anchor hit counts, not reference lists) cannot establish whether adding it would change the count. Whether a paper cites one of the five is a property of its bibliography, so a zero here is a measurement, not a lower bound imposed by abstract-level reading.

The remaining six anchors in the same set (CEC'2013 benchmark functions, restart CMA-ES, no-free-lunch, random embeddings, problem-space analysis, cooperative co-evolution) are benchmark or optimisation-theory references. They are recorded but are not counted as evidence of statistical practice either way.

Reference lists are indexed for a subset of publishers. Papers whose list is not indexed cannot be classified and are marked *not indexed* rather than counted as non-citing. This reduces the denominator from 74 to 70 and is the reason the counts below are reported against 70.

The corpus was retrieved from OpenAlex with the query
`filter=title_and_abstract.search:"active disturbance rejection control"` (263 hits, 150
concerning ADRC) crossed with metaheuristic terms, in the snapshot of December 2026; the two
false positives removed are a VMD power-allocation study and a reference-governor design. The
columns of Table 1 (assertion, statistical test, ablation, search range, sensitivity, number of
optimisers) were extracted from the stored title-and-abstract records with the fixed rules in S2.5;
S2.5 also gives the per-paper result for all 74 records, so every count in Table 1 can be reproduced
row by row. The rules are keyword matches, not a judgement of each paper's practice, and five
records carry no abstract in the snapshot (`10.1016/j.ijhydene.2024.02.325`,
`10.1016/j.apm.2025.116667`, `10.1016/j.isatra.2022.05.013`, `10.1007/s12555-021-0062-8`,
`10.1016/j.cjche.2021.11.022`); they contribute nothing and are marked *no abstract*, which is why
the counts are lower bounds. The column "reports `b` together with `(a, δ)`" was never coded and
still cannot be re-derived from this supplement.

Venue names were resolved from Crossref container titles; the working snapshot truncated them at 40 characters, which would have made several rows unreadable. Where a lookup failed the truncated string is retained.

## S2.2 Counts

| Quantity | Value |
|---|---|
| Papers in corpus | 74 |
| With a DOI | 74 |
| Reference list indexed (classifiable) | 70 |
| Reference list not indexed | 4 |
| Citing a statistical-test methodology paper | **0 of 70** |
| Citing any other anchor (benchmark / theory) | 1 of 70 |

The single paper citing any anchor is `10.1038/s41598-025-85481-6` (2025, Scientific Reports), which cites: No free lunch theorems for optimization. It does not cite a test-methodology paper.

## S2.3 The 74 rows

Column definitions: *Cited* is the OpenAlex cited-by count of the record in the December 2026
snapshot, not a count restricted to the corpus; *Refs indexed* is the number of entries in the
indexed reference list (`not indexed` where the publisher does not expose one); *Statistical-test
anchor* marks whether that list contains any of the five methodology anchors of S2.1.

| # | DOI | Year | Venue | Cited | Refs indexed | Statistical-test anchor |
|---:|---|---:|---|---:|---:|---|
| 1 | 10.3390/act15110601 | 2026 | Actuators | 0 | 48 | no |
| 2 | 10.54254/2755-2721/2026.bj32495 | 2026 | Applied and Computational Engineering | 0 | not indexed | unverifiable |
| 3 | 10.1007/s13369-026-11566-7 | 2026 | Arabian Journal for Science and Engineering | 0 | 38 | no |
| 4 | 10.24425/bpasts.2027.7725 | 2026 | Bulletin of the Polish Academy of Sciences Technical Sciences | 0 | 26 | no |
| 5 | 10.1002/cpe.70831 | 2026 | Concurrency and Computation: Practice and Experience | 0 | 38 | no |
| 6 | 10.1016/j.dwt.2026.102030 | 2026 | Desalination and Water Treatment | 0 | 34 | no |
| 7 | 10.3390/drones10070532 | 2026 | Drones | 2 | 31 | no |
| 8 | 10.3390/drones10030210 | 2026 | Drones | 5 | 34 | no |
| 9 | 10.1088/2631-8695/ae9fba | 2026 | Engineering Research Express | 0 | 37 | no |
| 10 | 10.1109/tec.2026.3709076 | 2026 | IEEE Transactions on Energy Conversion | 0 | not indexed | unverifiable |
| 11 | 10.35633/inmateh-78-39 | 2026 | INMATEH - Agricultural Engineering | 1 | 19 | no |
| 12 | 10.71058/jodac.v10i03010 | 2026 | Journal of Dynamics and Control | 0 | 13 | no |
| 13 | 10.2352/j.imagingsci.technol.2026.70.3.030403 | 2026 | Journal of Imaging Science and Technology | 0 | 16 | no |
| 14 | 10.1177/10775463261479292 | 2026 | Journal of Vibration and Control | 0 | 30 | no |
| 15 | 10.1088/1361-6501/ae5cc3 | 2026 | Measurement Science and Technology | 2 | 33 | no |
| 16 | 10.17587/mau.27.477-485 | 2026 | Mekhatronika, Avtomatizatsiya, Upravlenie | 0 | 29 | no |
| 17 | 10.1177/09544062261492016 | 2026 | Proceedings of the Institution of Mechanical Engineers, Part C: Journal of Mechanical Engineering Science | 0 | 59 | no |
| 18 | 10.3390/pr14223705 | 2026 | Processes | 0 | 18 | no |
| 19 | 10.3390/wind6040056 | 2026 | Wind | 0 | 27 | no |
| 20 | 10.3390/wevj17090450 | 2026 | World Electric Vehicle Journal | 0 | 17 | no |
| 21 | 10.3390/wevj17110565 | 2026 | World Electric Vehicle Journal | 0 | 20 | no |
| 22 | 10.1016/j.apm.2025.116667 | 2025 | Applied Mathematical Modelling | 20 | 31 | no |
| 23 | 10.1109/tie.2024.3519561 | 2025 | IEEE Transactions on Industrial Electronics | 11 | 17 | no |
| 24 | 10.17683/ijomam/issue21.38 | 2025 | International Journal of Mechatronics and Applied Mechanics | 0 | 21 | no |
| 25 | 10.1371/journal.pone.0315457 | 2025 | PLOS ONE | 0 | 8 | no |
| 26 | 10.3390/pr13051436 | 2025 | Processes | 5 | 29 | no |
| 27 | 10.1038/s41598-025-85481-6 | 2025 | Scientific Reports | 24 | 63 | no |
| 28 | 10.1063/5.0242795 | 2024 | AIP Advances | 0 | 26 | no |
| 29 | 10.3390/agriculture14091544 | 2024 | Agriculture | 43 | 43 | no |
| 30 | 10.1016/j.cles.2024.100159 | 2024 | Cleaner Energy Systems | 17 | 38 | no |
| 31 | 10.3390/electronics13071268 | 2024 | Electronics | 18 | 20 | no |
| 32 | 10.3390/electronics13173436 | 2024 | Electronics | 18 | 28 | no |
| 33 | 10.3390/electronics13224386 | 2024 | Electronics | 27 | 31 | no |
| 34 | 10.3390/en17061438 | 2024 | Energies | 3 | 34 | no |
| 35 | 10.1016/j.heliyon.2024.e28911 | 2024 | Heliyon | 37 | 60 | no |
| 36 | 10.1016/j.heliyon.2024.e29579 | 2024 | Heliyon | 34 | 48 | no |
| 37 | 10.1109/access.2024.3453944 | 2024 | IEEE Access | 50 | 43 | no |
| 38 | 10.1109/access.2024.3358425 | 2024 | IEEE Access | 22 | 43 | no |
| 39 | 10.1109/access.2024.3486740 | 2024 | IEEE Access | 1 | 21 | no |
| 40 | 10.1109/joe.2024.3353413 | 2024 | IEEE Journal of Oceanic Engineering | 30 | 22 | no |
| 41 | 10.1016/j.ijhydene.2024.02.325 | 2024 | International Journal of Hydrogen Energy | 52 | 64 | no |
| 42 | 10.1142/s0218126624502049 | 2024 | Journal of Circuits, Systems and Computers | 2 | 42 | no |
| 43 | 10.3934/jimo.2024166 | 2024 | Journal of Industrial and Management Optimization | 9 | 23 | no |
| 44 | 10.1177/00202940241240408 | 2024 | Measurement and Control | 12 | 19 | no |
| 45 | 10.1038/s41598-024-72156-x | 2024 | Scientific Reports | 22 | 57 | no |
| 46 | 10.3390/technologies12110226 | 2024 | Technologies | 35 | 44 | no |
| 47 | 10.3390/act12030119 | 2023 | Actuators | 18 | 31 | no |
| 48 | 10.3390/act12050209 | 2023 | Actuators | 16 | 17 | no |
| 49 | 10.3390/aerospace10020151 | 2023 | Aerospace | 9 | 35 | no |
| 50 | 10.3390/electronics12061455 | 2023 | Electronics | 16 | 18 | no |
| 51 | 10.1109/tpel.2023.3340265 | 2023 | IEEE Transactions on Power Electronics | 14 | 21 | no |
| 52 | 10.3390/machines11020144 | 2023 | Machines | 26 | 45 | no |
| 53 | 10.3390/pr11061712 | 2023 | Processes | 12 | 22 | no |
| 54 | 10.3390/aerospace9060313 | 2022 | Aerospace | 16 | 25 | no |
| 55 | 10.3390/app122010558 | 2022 | Applied Sciences | 22 | 34 | no |
| 56 | 10.1108/aa-12-2021-0188 | 2022 | Assembly Automation | 16 | 49 | no |
| 57 | 10.1016/j.cjche.2021.11.022 | 2022 | Chinese Journal of Chemical Engineering | 15 | 30 | no |
| 58 | 10.3390/drones6090229 | 2022 | Drones | 33 | 31 | no |
| 59 | 10.3390/en15176178 | 2022 | Energies | 12 | 34 | no |
| 60 | 10.1109/tcsii.2022.3211838 | 2022 | IEEE Transactions on Circuits and Systems II: Express Briefs | 28 | 27 | no |
| 61 | 10.1109/tie.2022.3225829 | 2022 | IEEE Transactions on Industrial Electronics | 78 | 35 | no |
| 62 | 10.1016/j.isatra.2022.05.013 | 2022 | ISA Transactions | 30 | 33 | no |
| 63 | 10.1007/s12555-021-0062-8 | 2022 | International Journal of Control, Automation and Systems | 34 | 44 | no |
| 64 | 10.1504/ijhvs.2022.125361 | 2022 | International Journal of Heavy Vehicle Systems | 11 | not indexed | unverifiable |
| 65 | 10.22201/icat.24486736e.2022.20.5.1920 | 2022 | Journal of Applied Research and Technology | 6 | 31 | no |
| 66 | 10.3390/machines10080599 | 2022 | Machines | 26 | 49 | no |
| 67 | 10.17587/mau.23.367-375 | 2022 | Mekhatronika, Avtomatizatsiya, Upravlenie | 5 | 16 | no |
| 68 | 10.1093/tse/tdac037 | 2022 | Transportation Safety and Environment | 9 | 22 | no |
| 69 | 10.1016/j.cja.2021.05.010 | 2021 | Chinese Journal of Aeronautics | 71 | 33 | no |
| 70 | 10.3390/e23070888 | 2021 | Entropy | 21 | 36 | no |
| 71 | 10.1109/access.2021.3056561 | 2021 | IEEE Access | 15 | 42 | no |
| 72 | 10.1109/access.2021.3099904 | 2021 | IEEE Access | 23 | 40 | no |
| 73 | 10.1016/j.ifacol.2021.10.206 | 2021 | IFAC-PapersOnLine | 4 | 9 | no |
| 74 | 10.13832/j.jnpe.2021.05.0143 | 2021 | 核动力工程 | 4 | not indexed | unverifiable |

## S2.4 Scope of the claim

Read against the 70 classifiable papers, the statement in §2.2 holds: none cites a non-parametric-test methodology paper, although Derrac et al. (2011) alone has been cited several thousand times. The 4 unindexed papers are named in the table so that a reader can check them directly; the claim above is not extended to them.


## S2.5 Per-paper extraction behind Table 1

Rules, applied to the stored OpenAlex record for each DOI (title + abstract for optimiser count and
the three reporting items, abstract only for the assertion and test columns): *assertion* = any of
`superior|outperform|better than|more effective|significantly (better|improv)|exceed`;
*test* = any of `wilcoxon|friedman|mann|kruskal|p<=0.x|statistical(ly) significan|confidence
interval|anova`; *ablation*, *range*, *sensitivity* = the literal strings `ablation`,
`parameter range`, `sensitivity`; *Alg* = number of distinct optimiser names (fixed list of 55) hit
in title + abstract; *One* = Alg <= 1. `Abs` = abstract present in the snapshot. Y = matched, - =
not matched. Counts: assertion 25, test 6, both 1, ablation 0, range 1, sensitivity 2, one
optimiser 33, identical to Table 1. Script: `文献库/scripts/corpus_coding_table.py`;
machine-readable copy: `corpus_coding_74.csv` (one row per DOI, the seven coding fields, the
optimiser names hit and the citation anchor). The extraction is deterministic — one coder applying
the fixed rules above to the stored records, with no subjective judgement and therefore no
between-coder disagreements to adjudicate; the regex lists in the script are the complete rule set,
and any change to them would change the counts.

| # | DOI | Abs | Assert | Test | Both | Abl | Range | Sens | Alg | One |
|---:|---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|---:|:--:|
| 1 | 10.3390/act15110601 | Y | - | - | - | - | - | - | 1 | Y |
| 2 | 10.54254/2755-2721/2026.bj32495 | Y | - | - | - | - | - | - | 2 | - |
| 3 | 10.1007/s13369-026-11566-7 | Y | Y | - | - | - | - | - | 2 | - |
| 4 | 10.24425/bpasts.2027.7725 | Y | Y | - | - | - | - | - | 1 | Y |
| 5 | 10.1002/cpe.70831 | Y | Y | - | - | - | - | - | 2 | - |
| 6 | 10.1016/j.dwt.2026.102030 | Y | - | - | - | - | - | - | 1 | Y |
| 7 | 10.3390/drones10070532 | Y | - | Y | - | - | - | - | 1 | Y |
| 8 | 10.3390/drones10030210 | Y | - | Y | - | - | - | - | 1 | Y |
| 9 | 10.1088/2631-8695/ae9fba | Y | - | - | - | - | - | - | 2 | - |
| 10 | 10.1109/tec.2026.3709076 | Y | - | - | - | - | - | - | 2 | - |
| 11 | 10.35633/inmateh-78-39 | Y | Y | - | - | - | - | - | 1 | Y |
| 12 | 10.71058/jodac.v10i03010 | Y | Y | - | - | - | - | - | 5 | - |
| 13 | 10.2352/j.imagingsci.technol.2026.70.3.030403 | Y | Y | - | - | - | - | - | 2 | - |
| 14 | 10.1177/10775463261479292 | Y | - | - | - | - | - | - | 3 | - |
| 15 | 10.1088/1361-6501/ae5cc3 | Y | - | - | - | - | - | - | 2 | - |
| 16 | 10.17587/mau.27.477-485 | Y | - | - | - | - | - | - | 1 | Y |
| 17 | 10.1177/09544062261492016 | Y | - | - | - | - | - | - | 1 | Y |
| 18 | 10.3390/pr14223705 | Y | - | - | - | - | - | - | 1 | Y |
| 19 | 10.3390/wind6040056 | Y | - | - | - | - | - | - | 2 | - |
| 20 | 10.3390/wevj17090450 | Y | Y | - | - | - | - | - | 2 | - |
| 21 | 10.3390/wevj17110565 | Y | Y | - | - | - | - | - | 2 | - |
| 22 | 10.1016/j.apm.2025.116667 | - | - | - | - | - | - | - | 1 | Y |
| 23 | 10.1109/tie.2024.3519561 | Y | Y | - | - | - | - | - | 2 | - |
| 24 | 10.17683/ijomam/issue21.38 | Y | - | - | - | - | - | - | 3 | - |
| 25 | 10.1371/journal.pone.0315457 | Y | - | - | - | - | - | - | 2 | - |
| 26 | 10.3390/pr13051436 | Y | - | - | - | - | - | - | 1 | Y |
| 27 | 10.1038/s41598-025-85481-6 | Y | - | - | - | - | - | - | 4 | - |
| 28 | 10.1063/5.0242795 | Y | Y | - | - | - | - | - | 3 | - |
| 29 | 10.3390/agriculture14091544 | Y | - | - | - | - | - | - | 1 | Y |
| 30 | 10.1016/j.cles.2024.100159 | Y | Y | - | - | - | - | - | 2 | - |
| 31 | 10.3390/electronics13071268 | Y | - | - | - | - | - | - | 1 | Y |
| 32 | 10.3390/electronics13173436 | Y | - | - | - | - | - | - | 2 | - |
| 33 | 10.3390/electronics13224386 | Y | - | - | - | - | - | - | 2 | - |
| 34 | 10.3390/en17061438 | Y | - | - | - | - | - | Y | 1 | Y |
| 35 | 10.1016/j.heliyon.2024.e28911 | Y | Y | - | - | - | - | - | 1 | Y |
| 36 | 10.1016/j.heliyon.2024.e29579 | Y | - | - | - | - | - | - | 4 | - |
| 37 | 10.1109/access.2024.3453944 | Y | Y | - | - | - | - | - | 2 | - |
| 38 | 10.1109/access.2024.3358425 | Y | - | - | - | - | - | - | 1 | Y |
| 39 | 10.1109/access.2024.3486740 | Y | Y | - | - | - | - | - | 2 | - |
| 40 | 10.1109/joe.2024.3353413 | Y | - | - | - | - | - | - | 1 | Y |
| 41 | 10.1016/j.ijhydene.2024.02.325 | - | - | - | - | - | - | - | 2 | - |
| 42 | 10.1142/s0218126624502049 | Y | - | - | - | - | - | - | 3 | - |
| 43 | 10.3934/jimo.2024166 | Y | - | - | - | - | - | Y | 3 | - |
| 44 | 10.1177/00202940241240408 | Y | - | - | - | - | - | - | 1 | Y |
| 45 | 10.1038/s41598-024-72156-x | Y | - | - | - | - | - | - | 1 | Y |
| 46 | 10.3390/technologies12110226 | Y | - | - | - | - | - | - | 3 | - |
| 47 | 10.3390/act12030119 | Y | - | - | - | - | - | - | 2 | - |
| 48 | 10.3390/act12050209 | Y | - | - | - | - | - | - | 2 | - |
| 49 | 10.3390/aerospace10020151 | Y | Y | - | - | - | - | - | 2 | - |
| 50 | 10.3390/electronics12061455 | Y | Y | - | - | - | - | - | 2 | - |
| 51 | 10.1109/tpel.2023.3340265 | Y | - | - | - | - | - | - | 2 | - |
| 52 | 10.3390/machines11020144 | Y | Y | - | - | - | - | - | 1 | Y |
| 53 | 10.3390/pr11061712 | Y | - | - | - | - | Y | - | 2 | - |
| 54 | 10.3390/aerospace9060313 | Y | - | Y | - | - | - | - | 2 | - |
| 55 | 10.3390/app122010558 | Y | Y | - | - | - | - | - | 1 | Y |
| 56 | 10.1108/aa-12-2021-0188 | Y | - | - | - | - | - | - | 4 | - |
| 57 | 10.1016/j.cjche.2021.11.022 | - | - | - | - | - | - | - | 1 | Y |
| 58 | 10.3390/drones6090229 | Y | Y | Y | Y | - | - | - | 2 | - |
| 59 | 10.3390/en15176178 | Y | - | - | - | - | - | - | 1 | Y |
| 60 | 10.1109/tcsii.2022.3211838 | Y | Y | - | - | - | - | - | 2 | - |
| 61 | 10.1109/tie.2022.3225829 | Y | Y | - | - | - | - | - | 1 | Y |
| 62 | 10.1016/j.isatra.2022.05.013 | - | - | - | - | - | - | - | 1 | Y |
| 63 | 10.1007/s12555-021-0062-8 | - | - | - | - | - | - | - | 1 | Y |
| 64 | 10.1504/ijhvs.2022.125361 | Y | Y | - | - | - | - | - | 1 | Y |
| 65 | 10.22201/icat.24486736e.2022.20.5.1920 | Y | - | - | - | - | - | - | 1 | Y |
| 66 | 10.3390/machines10080599 | Y | - | - | - | - | - | - | 3 | - |
| 67 | 10.17587/mau.23.367-375 | Y | - | - | - | - | - | - | 1 | Y |
| 68 | 10.1093/tse/tdac037 | Y | Y | - | - | - | - | - | 2 | - |
| 69 | 10.1016/j.cja.2021.05.010 | Y | - | Y | - | - | - | - | 3 | - |
| 70 | 10.3390/e23070888 | Y | Y | - | - | - | - | - | 2 | - |
| 71 | 10.1109/access.2021.3056561 | Y | - | Y | - | - | - | - | 1 | Y |
| 72 | 10.1109/access.2021.3099904 | Y | Y | - | - | - | - | - | 1 | Y |
| 73 | 10.1016/j.ifacol.2021.10.206 | Y | - | - | - | - | - | - | 1 | Y |
| 74 | 10.13832/j.jnpe.2021.05.0143 | Y | - | - | - | - | - | - | 1 | Y |
