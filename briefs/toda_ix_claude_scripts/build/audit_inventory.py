"""Independent inventory of the Part IX Lean project: modules, audits, forbidden constructs.
Run from lean/toda_lattice.  Prints PASS/FAIL lines."""
import re, glob, os, collections, tomllib, json
mods = sorted(f[:-5] for f in glob.glob('*.lean') if not f.startswith('Audit'))
audits = sorted(f[:-5] for f in glob.glob('Audit*.lean'))
print('modules', len(mods), 'audits', len(audits))
lake = tomllib.load(open('lakefile.toml','rb'))
roots = lake['lean_lib'][0]['roots']
print('PASS' if sorted(roots)==mods else 'FAIL', 'lakefile roots == module files', len(roots), len(set(roots)))
src = open('../../code/check_toda_lean.py').read()
vm = re.search(r'MODULES = """(.*?)"""', src, re.S).group(1).split()
print('PASS' if sorted(vm)==mods else 'FAIL', 'verifier MODULES == module files', len(vm), len(set(vm)))
va = re.findall(r'audit\("(\w+)", "([\w.-]+)"\)', src)
print('PASS' if sorted(a for a,_ in va)==audits else 'FAIL', 'verifier audits == Audit files', len(va))
# verifier order respects imports?
pos = {m:i for i,m in enumerate(vm)}
bad=[]
for m in mods:
    for imp in re.findall(r'^import (\S+)', open(m+'.lean').read(), re.M):
        if imp in pos and pos[imp] >= pos[m]: bad.append((m,imp))
print('PASS' if not bad else 'FAIL', 'verifier compiles each module after its local imports', bad[:5])
# forbidden constructs
pat = re.compile(r'\b(sorry|admit|native_decide|unsafe|implemented_by|opaque|extern|ofReduceBool|reduceBool|trustCompiler)\b|^\s*axiom\b|set_option\s+\S+', re.M)
hits = collections.Counter(); opts = collections.Counter()
for f in glob.glob('*.lean'):
    t = open(f).read()
    for m in pat.finditer(t):
        s = m.group(0).strip()
        if s.startswith('set_option'): opts[s]+=1
        else: hits[(s,f)]+=1
print('PASS' if not hits else 'FAIL', 'no sorry/admit/axiom/native_decide/unsafe/implemented_by/opaque/extern', dict(hits))
print('set_option usage:', dict(opts))
# audit names
names = {}; allnames = collections.Counter()
for a,rec in va:
    t = open(a+'.lean').read()
    ns = re.findall(r'^#print axioms (\S+)', t, re.M)
    names[a]=ns
    for n in ns: allnames[n]+=1
    rows = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", open(rec).read(), re.M)
    recnames=[r[0] for r in rows]
    okax = all(set(d.split(', ')) <= {'propext','Classical.choice','Quot.sound'} for _,d in rows)
    nonrow = [l for l in open(rec).read().splitlines() if l.strip() and not re.match(r"^'[^']+' depends on axioms: \[[^\]]*\]$", l)]
    ok = recnames==ns and okax and not nonrow
    if not ok or a=='AuditInterval': print('PASS' if ok else 'FAIL', a, len(ns), 'declarations; record rows', len(rows), 'other lines', nonrow[:3])
print('total #print axioms lines', sum(allnames.values()), 'distinct', len(allnames))
print('PASS' if len(allnames)==1272 else 'FAIL', 'distinct audited names == 1272')
print('PASS' if len(names['AuditInterval'])==84 else 'FAIL', 'AuditInterval has 84')
# other lines in audit files (anything other than import/#print/open/comments)
for a in audits:
    extra=[l for l in open(a+'.lean').read().splitlines() if l.strip() and not re.match(r'^(import |#print axioms |open |--|/-|-/|set_option |namespace |end )', l)]
    if extra: print('NOTE', a, 'extra lines:', extra[:4])
# declared theorems per module vs audited
decl = collections.defaultdict(list)
for m in mods:
    t = open(m+'.lean').read()
    for kind,name in re.findall(r'^(?:@\[[^\]]*\]\s*)?(?:private |protected |noncomputable )*(theorem|lemma)\s+([^\s:({\[]+)', t, re.M):
        decl[m].append(name)
total = sum(len(v) for v in decl.values())
aud_short = set()
for n in allnames: aud_short.add(n)
def audited(name):
    return any(n==name or n.endswith('.'+name) for n in allnames)
un = [(m,n) for m,v in decl.items() for n in v if not audited(n)]
print('declared theorem/lemma', total, 'not matched by an audit line (by suffix):', len(un))
json.dump(un, open('../../referee_scratch/toda_ix_claude/build/unaudited.json','w'), indent=0)
c = collections.Counter(m for m,_ in un)
print('modules with unaudited theorems:', len(c), c.most_common(25))
# key theorems audited?
for k in ['full_hamiltonian','same_evolution','all_densities','all_positive','hamiltonian_of_orders','interval_sum','grid_unique']:
    print('PASS' if audited(k) else 'FAIL', 'audited:', k, [n for n in allnames if n.endswith(k)][:3])
