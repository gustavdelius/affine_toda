"""item7a: does the status table of ch. 45 still satisfy the classification that the figure
script code/figures/ch45_f33_gap_map.py applies?  Re-implemented read-only (the figure script is NOT run).
Compares the table at fc73246 (when the tracked SVG was last consistent) and at 3c8b285."""
import re, subprocess
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
def table(rev):
    t = subprocess.run(["git","show",f"{rev}:part9-foundations/45-twelve-gaps.qmd"],capture_output=True,text=True,check=True).stdout
    t = t.split("## Summary of results")[1].split("## Exercises")[0]
    return [r for r in t.splitlines() if re.match(r"\|\s*H\d+\s*\|", r)]
chapter_of = {}
for f in sorted(ROOT.glob("part*/[0-9][0-9]-*.qmd")):
    for m in re.finditer(r"\{#((?:sec|thm|prp|lem|cnj|exr|tbl|eq|fig)-[\w-]+)", f.read_text()):
        chapter_of.setdefault(m.group(1), set()).add(int(f.name[:2]))
def classify(rev):
    out = {}
    for r in table(rev):
        cols = [c.strip() for c in r.strip().strip("|").split("|")]
        h = int(cols[0][1:]); st = cols[2].lower()
        if st.startswith("closed"): s = "closed"
        elif st.startswith(("proved here","reduced","reclassified","partly open","established")): s = "partly"
        elif st.startswith("open"): s = "open"
        else: s = None
        chs = set()
        for lab in re.findall(r"@((?:sec|thm|prp|lem|cnj|exr|tbl|eq|fig)-[\w-]+)", cols[2]):
            chs |= chapter_of.get(lab, {"?"})
        out[h] = (s, sorted(chs), cols[2][:40])
    return out
old, new = classify("fc73246"), classify("3c8b285")
for h in range(1,13):
    flag = "" if old[h][:2] == new[h][:2] else "   <-- differs"
    print(f"H{h:<2} old {old[h][0]!s:7} {old[h][1]}  new {new[h][0]!s:7} {new[h][1]}  [{new[h][2]}]{flag}")
unclassified = [h for h in new if new[h][0] is None]
print("PASS every status of the current table is classified by the figure script's rule" if not unclassified
      else f"FAIL rows {['H%d'%h for h in unclassified]} are not classified (figure script would report FAIL and raise KeyError)")
same = all(old[h][:2] == new[h][:2] for h in new)
print("PASS tracked SVG (generated from old table) still matches the table" if same else "FAIL tracked SVG is stale: colour or chapter squares differ for the flagged rows")
