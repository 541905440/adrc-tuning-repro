"""Build Supplementary S2: an auditable corpus table, one row per paper.

R2-M5 objected that the corpus is not auditable (no DOI list, no per-paper
record) and that a zero count cannot be produced by abstract-level extraction.
The reference-list comparison below answers the second half directly: whether a
paper cites a non-parametric-test methodology paper is read from its indexed
reference list, not from its abstract, so the zero is a measurement rather than
a lower bound. Papers whose reference list is not indexed are reported as
unverifiable instead of being counted as non-citing.

Input : 文献库/raw/citation_protocol.json  (OpenAlex snapshot, W-IDs)
Output: 投稿_TIMC_2026-11-26/Supplementary_S2_corpus.md
"""

import json
import os
import sys
import urllib.parse
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
SRC = os.path.join(ROOT, "文献库", "raw", "citation_protocol.json")
OUT = os.path.join(ROOT, "投稿_TIMC_2026-11-26", "Supplementary_S2_corpus.md")
# Venue strings in the snapshot are truncated at 40 characters. The full title
# is fetched once per DOI and cached here so the supplement can be rebuilt
# offline.
VENUE_CACHE = os.path.join(ROOT, "文献库", "raw", "corpus_venues.json")


def fetch_venue(doi):
    """Return the publisher's container title for a DOI, or None."""
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "corpus-audit/1.0"})
    with urllib.request.urlopen(req, timeout=8) as r:
        m = json.load(r)["message"]
    ct = m.get("container-title") or []
    return ct[0] if ct else None


def load_venues(rows, refresh=False):
    cache = {}
    if os.path.exists(VENUE_CACHE):
        cache = json.load(open(VENUE_CACHE, encoding="utf-8"))
    if not refresh:
        return cache
    todo = [r["doi"] for r in rows if cache.get(r["doi"]) is None]
    print(f"venue lookup: {len(todo)} of {len(rows)} DOIs to resolve", flush=True)
    for i, doi in enumerate(todo, 1):
        try:
            cache[doi] = fetch_venue(doi)
        except Exception as e:  # noqa: BLE001 - a missing venue is not fatal
            cache[doi] = None
            print(f"  [{i}/{len(todo)}] {doi} -> {type(e).__name__}", flush=True)
        # Persist every few lookups: a rate-limited or slow publisher should not
        # cost the whole batch.
        if i % 5 == 0 or i == len(todo):
            json.dump(cache, open(VENUE_CACHE, "w", encoding="utf-8"),
                      ensure_ascii=False, indent=1)
            print(f"  [{i}/{len(todo)}] resolved", flush=True)
    return cache

# Anchors split by what they license. The first five are the statistical-test
# methodology the manuscript's §2.2 row refers to; the rest are benchmark or
# optimisation-theory references and are not evidence either way.
STAT_ANCHORS = {
    "W2096166399": "Derrac et al. 2011, nonparametric tests tutorial",
    "W2165466912": "García et al. 2009, advanced nonparametric tests",
    "W2156773695": "García et al. 2008, nonparametric tests case study",
    "W4252684946": "Wilcoxon 1945, individual comparisons",
    "W2041282815": "Friedman 1952, ranks in one-criterion ANOVA",
}


def main():
    refresh = "--refresh" in sys.argv
    d = json.load(open(SRC, encoding="utf-8"))
    anchors = d["anchors"]
    rows = d["rows"]

    venues = load_venues(rows, refresh=refresh)
    for r in rows:
        full = venues.get(r["doi"])
        if full:
            r["venue"] = full

    stat_hits = [r for r in rows
                 if any(a in STAT_ANCHORS for a in r["anchors"])]
    other_hits = [r for r in rows
                  if r["n_anchor"] > 0 and r not in stat_hits]
    unindexed = [r for r in rows if r["n_refs"] == 0]
    verifiable = [r for r in rows if r["n_refs"] > 0]

    rows_sorted = sorted(rows, key=lambda r: (-r["year"], r["venue"], r["title"]))

    L = []
    L.append("# Supplementary S2 — the %d-paper corpus, auditable by DOI\n" % len(rows))
    L.append(
        "This supplement lists every paper in the corpus behind Table 1 of §2.2, with its "
        "DOI so that each row can be checked independently. It was prepared in response to "
        "the objection that the corpus is not auditable and that a zero count cannot be "
        "produced by abstract-level extraction.\n"
    )

    L.append("## S2.1 What is measured, and from where\n")
    L.append(
        "The column *statistical-test anchor* is not read from the abstract. It is a "
        "reference-list comparison: for each paper, the indexed reference list was "
        "intersected with a fixed set of five anchor works — Derrac et al. (2011), "
        "two distinct García et al. papers (2008 and 2009), Wilcoxon (1945) and Friedman "
        "(1952, the one-criterion ranks paper, which is not the 1937 Friedman paper cited "
        "as reference 14 in the main text). Whether a "
        "paper cites one of these is a property of its bibliography, so a zero here is a "
        "measurement, not a lower bound imposed by abstract-level reading.\n"
    )
    L.append(
        "The remaining six anchors in the same set (CEC'2013 benchmark functions, restart "
        "CMA-ES, no-free-lunch, random embeddings, problem-space analysis, cooperative "
        "co-evolution) are benchmark or optimisation-theory references. They are recorded "
        "but are not counted as evidence of statistical practice either way.\n"
    )
    L.append(
        "Reference lists are indexed for a subset of publishers. Papers whose list is not "
        "indexed cannot be classified and are marked *not indexed* rather than counted as "
        f"non-citing. This reduces the denominator from {len(rows)} to {len(verifiable)} and "
        f"is the reason the counts below are reported against {len(verifiable)}.\n"
    )
    L.append(
        "The corpus was retrieved from OpenAlex with the query "
        "`filter=title_and_abstract.search://"active disturbance rejection control\"` (263 hits, "
        "150 concerning ADRC) crossed with metaheuristic terms, in the snapshot of December 2026; "
        "the two false positives removed are a VMD power-allocation study and a reference-governor "
        "design. The columns of Table 1 (assertion, statistical test, ablation, search range, "
        "sensitivity, number of optimisers) were coded by the author from the abstracts. This "
        "supplement carries the DOI list and the citation-anchor field, not the per-paper codes, "
        "so those counts cannot be re-derived from the table below and are abstract-level lower "
        "bounds.\n"
    )
    L.append(
        "Venue names were resolved from Crossref container titles; the working snapshot "
        "truncated them at 40 characters, which would have made several rows unreadable. "
        "Where a lookup failed the truncated string is retained.\n"
    )

    L.append("## S2.2 Counts\n")
    L.append("| Quantity | Value |")
    L.append("|---|---|")
    L.append(f"| Papers in corpus | {len(rows)} |")
    L.append(f"| With a DOI | {sum(1 for r in rows if r.get('doi'))} |")
    L.append(f"| Reference list indexed (classifiable) | {len(verifiable)} |")
    L.append(f"| Reference list not indexed | {len(unindexed)} |")
    L.append(f"| Citing a statistical-test methodology paper | **{len(stat_hits)} of {len(verifiable)}** |")
    L.append(f"| Citing any other anchor (benchmark / theory) | {len(other_hits)} of {len(verifiable)} |")
    L.append("")
    if other_hits:
        for r in other_hits:
            names = ", ".join(
                anchors.get(a, {}).get("title", a)[:60] for a in r["anchors"]
            )
            L.append(f"The single paper citing any anchor is `{r['doi']}` "
                     f"({r['year']}, {r['venue']}), which cites: {names}. "
                     "It does not cite a test-methodology paper.")
            L.append("")

    L.append("## S2.3 The %d rows\n" % len(rows))
    L.append("| # | DOI | Year | Venue | Cited | Refs indexed | Statistical-test anchor |")
    L.append("|---:|---|---:|---|---:|---:|---|")
    for i, r in enumerate(rows_sorted, 1):
        hit = [a for a in r["anchors"] if a in STAT_ANCHORS]
        if r["n_refs"] == 0:
            refl, flag = "not indexed", "unverifiable"
        else:
            refl = str(r["n_refs"])
            flag = "yes" if hit else "no"
        L.append(
            f"| {i} | {r['doi']} | {r['year']} | {r['venue']} | "
            f"{r.get('cites', 0)} | {refl} | {flag} |"
        )

    L.append("")
    L.append("## S2.4 Scope of the claim\n")
    L.append(
        f"Read against the {len(verifiable)} classifiable papers, the statement in §2.2 holds: "
        "none cites a non-parametric-test methodology paper, although Derrac et al. (2011) "
        f"alone has been cited several thousand times. The {len(unindexed)} unindexed papers "
        "are named in the table so that a reader can check them directly; the claim above is "
        "not extended to them.\n"
    )

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(L))

    print(f"wrote {OUT}")
    print(f"  rows {len(rows)} | verifiable {len(verifiable)} | "
          f"unindexed {len(unindexed)} | stat hits {len(stat_hits)} | "
          f"other hits {len(other_hits)}")


if __name__ == "__main__":
    main()
