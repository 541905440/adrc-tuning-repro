"""Word count of the submission manuscript, split the way a journal counts it.

The build script reports one prose number from the body block, which excludes
the abstract and the section headings. A word limit, however, is normally read
against the main text as a whole. This helper reports both, using the same
tokenisation as build_timc_manuscript.py so the two never disagree.
"""

import re
import os

HERE = os.path.dirname(__file__)
MS = os.path.abspath(os.path.join(HERE, "..", "paper", "manuscript_TIMC.md"))


def wc(s):
    """Same tokenisation as build_timc_manuscript.py."""
    s = re.sub(r"\$[^\$]*\$", "X", s)
    s = re.sub(r"[|#*`>_^-]", " ", s)
    return len([w for w in s.split() if re.search(r"[A-Za-z0-9]", w)])


def main():
    t = open(MS, encoding="utf-8").read()
    a = t.index("## Abstract")
    k = t.index("**Keywords:**")
    b = t.index("## 1. Introduction")
    # In the generated manuscript the reference list precedes the captions, and
    # the declarations block sits between the last section and the references.
    # Main text therefore runs from the introduction to the declarations.
    end_body = t.index("## Statements and Declarations")
    c = t.index("## Figure captions")

    body = t[b:end_body]
    lines = body.split("\n")
    # 表题（"**Table N.** ..."）随表，与图注同样不计入正文：SAGE 的 6000 词针对正文，
    # 表及其标题、图注、参考文献均不计。
    prose = [l for l in lines
             if not l.strip().startswith("|")
             and not l.startswith("#")
             and not l.startswith("**Table ")]
    heads = [l for l in lines if l.startswith("#")]
    tbl = [l for l in lines
           if l.strip().startswith("|") or l.startswith("**Table ")]

    n_prose = wc("\n".join(prose))
    n_head = wc("\n".join(heads))
    n_tbl = wc("\n".join(tbl))
    main_text = n_prose + n_head

    abstract = wc(t[a + len("## Abstract"):k])
    keywords = wc(t[k:b])
    captions = wc(t[c:])

    print(f"  prose (body, no tables/headings) {n_prose:5d}")
    print(f"  section headings                {n_head:5d}")
    print(f"  {'MAIN TEXT':<31}{main_text:5d}   "
          f"limit 6000, headroom {6000 - main_text}")
    print()
    print(f"  abstract                        {abstract:5d}   "
          "counted separately (SAGE convention)")
    print(f"  keywords                        {keywords:5d}")
    print(f"  tables (cells)                  {n_tbl:5d}   not counted by SAGE")
    print(f"  figure captions                 {captions:5d}   not counted by SAGE")
    print()
    print(f"  everything above                {main_text + abstract + keywords + n_tbl + captions:5d}")


if __name__ == "__main__":
    main()
