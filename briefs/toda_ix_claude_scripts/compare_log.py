"""Compare a Viking log's audit output with the committed audit records. Usage: compare_log.py LOG"""
import re, sys, glob, os
log = open(sys.argv[1]).read()
root = 'lean/toda_lattice'
src = open('code/check_toda_lean.py').read()
pairs = dict(re.findall(r'audit\("(\w+)", "([\w.-]+)"\)', src))
parts = re.split(r'^Checking (Audit\w*)\.lean\n', log, flags=re.M)
print('PASS' if 'Build completed successfully' in log and 'State: COMPLETED (exit code 0)' in log else 'FAIL', 'build completed, exit 0')
print('clean build:', 'Module removed or moved, starting a clean project build' in log, '| Replayed:', log.count('Replayed'), '| Built:', len(re.findall(r'^. \[\d+/\d+\] Built (\w+) ', log, re.M)))
built = set(re.findall(r'\] Built (\w+)', log))
mods = {f[:-5] for f in os.listdir(root) if f.endswith('.lean') and not f.startswith('Audit')}
print('PASS' if mods <= built else 'FAIL', 'every project module was built from source in this job; missing:', sorted(mods-built)[:5])
print('errors:', len(re.findall(r'^error', log, re.M)), 'sorryAx:', log.count('sorryAx'))
seen = {}; total=set(); ok=True
for name, body in zip(parts[1::2], parts[2::2]):
    rows = re.findall(r"^'[^']+' depends on axioms: \[[^\]]*\]$", body, re.M)
    out = '\n'.join(rows)+'\n'
    rec = open(f'{root}/{pairs[name]}').read()
    names = re.findall(r'^#print axioms (\S+)', open(f'{root}/{name}.lean').read(), re.M)
    got = [re.match(r"'([^']+)'", r).group(1) for r in rows]
    axs = set(a for r in rows for a in re.search(r'\[(.*)\]', r).group(1).split(', '))
    good = out == rec and got == names and axs <= {'propext','Classical.choice','Quot.sound'}
    # any other non-row output between rows (warnings etc.)?
    other = [l for l in body.splitlines() if l.strip() and not l.startswith("'") and not re.match(r'^(Tue|Mon|Wed|Thu|Fri|Sat|Sun|Job|State|Cores|CPU|Nodes|Memory|Requested|Actual|Wall|Cluster|User|=|\s)', l)]
    ok &= good; seen[name]=len(rows); total |= set(got)
    if not good or other: print('PASS' if good else 'FAIL', name, len(rows), 'axioms', sorted(axs), 'other output:', other[:3])
print('PASS' if ok and set(seen)==set(pairs) else 'FAIL', f'all {len(seen)} audit outputs identical to committed records, names in file order, only allowed axioms')
print('PASS' if len(total)==1272 else 'FAIL', 'distinct audited theorem names in log:', len(total), '| AuditInterval:', seen.get('AuditInterval'))
