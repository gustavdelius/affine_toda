import re, os, sys
d = sys.argv[1]
mods = {f[:-5] for f in os.listdir(d) if f.endswith('.lean')}
def imps(m):
    out = []
    for line in open(os.path.join(d, m + '.lean')):
        mm = re.match(r'import\s+(\S+)', line)
        if mm: out.append(mm.group(1))
    return out
seen = set(); stack = ['FullHamiltonian']
while stack:
    m = stack.pop()
    if m in seen or m not in mods: continue
    seen.add(m); stack += imps(m)
print(len(seen), 'local modules in closure of FullHamiltonian')
for x in ['CyclicTrace', 'TodaTransfer', 'Thermal', 'SubsequenceToda', 'TimeLimit', 'WickHamiltonian', 'Existence', 'TodaWindow', 'Threshold']:
    print(x, x in seen)
