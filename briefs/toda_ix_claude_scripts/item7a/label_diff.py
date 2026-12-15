"""item7a: compare every statement div (thm/prp/lem/cnj) of Part IX between two commits."""
import re, subprocess, sys
OLD, NEW = "fc73246", "3c8b285"
FILES = ["part9-foundations/%s" % f for f in ["45-twelve-gaps.qmd","46-lattice.qmd","47-continuum-thresholds.qmd","48-continuum-window.qmd","49-scattering.qmd","50-unitarity.qmd"]] + ["appendices/E-original-results.qmd"]
def blocks(rev, f):
    try:
        t = subprocess.run(["git","show",f"{rev}:{f}"],capture_output=True,text=True,check=True).stdout
    except subprocess.CalledProcessError:
        return {}
    out = {}
    for m in re.finditer(r"^::: \{#((?:thm|prp|lem|cnj)-[\w-]+)\}\n(.*?)^:::\s*$", t, re.S|re.M):
        out[m.group(1)] = m.group(2)
    return out
def label(b):
    m = re.search(r"\*\*\[([^\]]+)\]\*\*", b)
    return m.group(1) if m else None
for f in FILES:
    o, n = blocks(OLD, f), blocks(NEW, f)
    for k in sorted(set(o)|set(n)):
        if k not in o: print(f"NEW      {k:28s} [{label(n[k])}]  ({f})")
        elif k not in n: print(f"REMOVED  {k:28s} [{label(o[k])}]  ({f})")
        elif label(o[k]) != label(n[k]): print(f"RELABEL  {k:28s} [{label(o[k])}] -> [{label(n[k])}] ({f})")
        elif o[k] != n[k]: print(f"CHANGED  {k:28s} [{label(n[k])}] statement text changed ({f})")
        else: print(f"same     {k:28s} [{label(n[k])}]")
