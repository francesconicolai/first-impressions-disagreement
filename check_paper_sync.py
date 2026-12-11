#!/usr/bin/env python
"""
check_paper_sync.py -- guard against silent drift between the replication
package and the paper.

CONVENTION. Shipped tables are
caption-free FRAGMENTS: a first line "% label: tab:xxx" followed by the tabular
block alone. The paper carries the float wrapper, \\caption and \\label itself,
and inlines each fragment's tabular block inside it, either as the float's
single tabular or, for a float that stacks several fragments as panels, after a
"% fragment: <file>.tex" marker line. Captions are paper-side prose and are
never compared; this script compares NUMBERS AND ROWS only, in both directions:

  forward:  every content line of the fragment must appear in the paper's
            tabular (a regenerated number that the paper does not carry = drift);
  reverse:  every content line of that paper tabular must appear in the
            fragment (a paper row that no generator produces = drift -- this is
            what catches a hand-edited or stale exhibit).

For a marked fragment the paper tabular is the one following its marker; for
an unmarked one it is the labelled float's tabular span. It also lists paper
table labels with no fragment at all, and package figures the paper includes
that differ from the paper's copy.

    py replication/check_paper_sync.py

Exit code 0 = in sync, 1 = drift found.

Francesco Nicolai & Simona Risteska
"""
import filecmp
import glob
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PAPER = os.environ.get("MF_PAPER", os.path.join(ROOT, "Paper", "Current", "First_Impressions.tex"))   # the live manuscript
TABDIR = os.path.join(HERE, "output", "tables")
FIGDIR = os.path.join(HERE, "output", "figures")

SKIP = ("\\begin{table", "\\end{table", "\\begin{adjustbox", "\\end{adjustbox",
        "\\begin{tabular", "\\end{tabular", "\\toprule", "\\midrule",
        "\\bottomrule", "\\cmidrule", "\\addlinespace", "\\caption",
        "\\centering", "\\label", "\\footnotesize", "{\\footnotesize")

norm = lambda s: re.sub(r"\s+", " ", s).strip()


def content_lines(lines):
    out = []
    for l in lines:
        s = norm(l)
        if not s or s.startswith("%"):
            continue
        if any(s.startswith(p) for p in SKIP):
            continue
        out.append(s)
    return out


def paper_tabular(pap, label, fname):
    """the paper tabular text that carries this fragment, or None"""
    m = re.search(r"%\s*fragment:\s*" + re.escape(fname) + r"\b", pap)
    if m:
        a = pap.find("\\begin{tabular", m.end())
        b = pap.find("\\end{tabular}", a) if a >= 0 else -1
        return pap[a:b] if a >= 0 and b >= 0 else None
    i = pap.find("\\label{%s}" % label)
    if i < 0:
        return None
    start = pap.rfind("\\begin{table", 0, i)
    end = pap.find("\\end{table", i)
    if start < 0 or end < 0:
        return None
    block = pap[start:end]
    a, b = block.find("\\begin{tabular"), block.rfind("\\end{tabular")
    return block[a:b] if a >= 0 and b >= 0 else None


def main():
    if not os.path.exists(PAPER):
        print("paper not found: %s" % PAPER)
        return 1
    pap = io.open(PAPER, encoding="utf-8").read()
    # optional label filter: check only these exhibits (e.g. tab:primacy tab:carried)
    only = set(a for a in sys.argv[1:] if a.startswith("tab:"))

    drift, missing = [], []
    seen_labels = set()
    for path in sorted(glob.glob(os.path.join(TABDIR, "*.tex"))):
        name = os.path.basename(path)
        frag = io.open(path, encoding="utf-8").read().split("\n")
        m = re.match(r"\s*%\s*label:\s*(\S+)", frag[0]) if frag else None
        lab = m.group(1) if m else None
        if lab is None:
            lm = re.search(r"\\label\{([^}]*)\}", "\n".join(frag))
            lab = lm.group(1) if lm else None
        if lab is None:
            drift.append((name, ["fragment carries no '% label: tab:...' header"]))
            continue
        seen_labels.add(lab)
        if only and lab not in only:
            continue
        tb = paper_tabular(pap, lab, name)
        if tb is None:
            missing.append("%-36s label %s is in no exhibit the paper uses" % (name, lab))
            continue
        fl = content_lines(frag)
        pl = content_lines(tb.split("\n"))
        fwd = [s for s in fl if s not in pl]
        rev = [s for s in pl if s not in fl]
        bad = ["fragment line not in paper: %s" % s for s in fwd] + \
              ["paper row not in fragment:  %s" % s for s in rev]
        if bad:
            drift.append((name, bad))
        else:
            print("%-36s in sync" % name)

    for lab in re.findall(r"\\label\{(tab:[^}]*)\}", pap):
        if only and lab not in only:
            continue
        if lab not in seen_labels:
            missing.append("%-36s no fragment in output/tables/ produces this exhibit" % lab)

    figs = set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{figures/([^}]*)\}", pap))
    pfig = os.path.join(os.path.dirname(PAPER), "figures")
    for f in sorted(figs if not only else []):
        src, dst = os.path.join(FIGDIR, f), os.path.join(pfig, f)
        if not os.path.exists(src):
            missing.append("%-36s figure is not produced by the package (output/figures/)" % ("figures/" + f))
        elif not os.path.exists(dst) or not filecmp.cmp(src, dst, shallow=False):
            drift.append(("figures/" + f, ["paper copy differs from output/figures/ (run wire_fragments.py --write)"]))
        else:
            print("%-36s in sync" % ("figures/" + f))

    if missing:
        print("\n--- exhibits without a generator/user (fix or move to robustness_private) ---")
        for m_ in missing:
            print("  " + m_)
    if drift:
        print("\n--- DRIFT ---")
        for name, bad in drift:
            print("  %s  (%d line(s))" % (name, len(bad)))
            for b in bad[:6]:
                print("      %s" % b[:200])
    print("\n%d exhibit(s) drifted, %d unused/ungenerated." % (len(drift), len(missing)))
    return 1 if (drift or missing) else 0


if __name__ == "__main__":
    sys.exit(main())
