"""item7a: check every inline-code path/theorem cited in Part IX chapters.

Written from scratch (does not import check-refs.py or check_toda_lean.py; the
MODULES list is read textually from code/check_toda_lean.py).
"""
import re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
LEAN = ROOT / "lean" / "toda_lattice"
FILES = [ROOT / "part9-foundations" / f for f in
         ["45-twelve-gaps.qmd", "46-lattice.qmd", "47-continuum-thresholds.qmd",
          "48-continuum-window.qmd", "49-scattering.qmd", "50-unitarity.qmd"]] + \
        [ROOT / "appendices" / "E-original-results.qmd", ROOT / "appendices" / "C-code.qmd"]
src = (ROOT / "code" / "check_toda_lean.py").read_text()
MODULES = set(re.search(r'MODULES = """(.*?)"""', src, re.S).group(1).split())
audits = re.findall(r'audit\("(\w+)"', src)
audited = {}   # short name -> set of full names
for a in audits:
    for full in re.findall(r"^#print axioms (\S+)", (LEAN / (a + ".lean")).read_text(), re.M):
        audited.setdefault(full.split(".")[-1], set()).add((full, a))
print("modules in MODULES:", len(MODULES), "audit files:", len(audits),
      "distinct audited full names:", len({f for s in audited.values() for f, _ in s}))
lean_files_on_disk = {p.stem for p in LEAN.glob("*.lean")}
print("lean files on disk:", len(lean_files_on_disk),
      "not in MODULES and not Audit:", sorted(x for x in lean_files_on_disk - MODULES if not x.startswith("Audit")))
print("MODULES without file:", sorted(MODULES - lean_files_on_disk))

bad = 0
npaths = 0
for f in FILES:
    lines = f.read_text().splitlines()
    for n, line in enumerate(lines, 1):
        codes = re.findall(r"`([^`]+)`", line)
        last_lean = None
        for c in codes:
            if re.fullmatch(r"[\w./\-]+\.(py|lean|md|log|txt|sh)", c) or c.endswith("/"):
                npaths += 1
                p = ROOT / c
                if "/" not in c.rstrip("/"):
                    # bare filename: not a full repository path
                    alt = LEAN / c
                    print(f"NOTE bare filename {c} at {f.name}:{n} (exists in lean/toda_lattice: {alt.exists()})")
                    if alt.exists() and c.endswith(".lean"):
                        last_lean = alt
                        if alt.stem not in MODULES:
                            bad += 1; print(f"FAIL {c} not in MODULES ({f.name}:{n})")
                    continue
                if not p.exists():
                    bad += 1; print(f"FAIL missing path {c} at {f.name}:{n}")
                    continue
                if c.startswith("lean/toda_lattice/") and c.endswith(".lean"):
                    last_lean = p
                    if p.stem not in MODULES:
                        bad += 1; print(f"FAIL {c} not in MODULES ({f.name}:{n})")
            elif re.fullmatch(r"[A-Za-z_][\w.']*", c) and not c.endswith((".py", ".lean")):
                # candidate Lean identifier
                short = c.split(".")[-1]
                if not (f.name.startswith(("46", "47", "48"))):
                    continue
                # which lean files define it?
                pat = re.compile(r"^\s*(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|structure|abbrev|instance)\s+(?:[\w.]*\.)?" + re.escape(short) + r"\b", re.M)
                where = [p.stem for p in LEAN.glob("*.lean") if not p.stem.startswith("Audit") and pat.search(p.read_text())]
                # the lean file named in the same line (any)
                named = [Path(x).stem for x in codes if x.endswith(".lean")]
                inaudit = sorted(audited.get(short, []))
                ok_file = any(w in named for w in where) if named else bool(where)
                status = "PASS" if (where and ok_file and inaudit) else "FAIL"
                if status == "FAIL": bad += 1
                print(f"{status} ident {c} at {f.name}:{n}: defined in {where[:6]}; files named on line {named[:8]}; audited as {[(a,b) for a,b in inaudit][:4]}")
print("paths checked:", npaths)
print("PASS all cited paths/identifiers resolve" if bad == 0 else f"FAIL {bad} problems")
