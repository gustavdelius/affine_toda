"""Reproduce selected soliton bootstrap calculations in an isolated directory."""
import argparse
import csv
from importlib.metadata import version
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
PRINTED = Path('code/rmatrix/smatrix/out/f4breather_0,0.5,1,1.5.txt')
# The first field is a folder. Arguments follow each program name.
GROUPS = {
    'quick': ['./interpolation', 'first/tree', 'first/lifts', 'charge/mixed', 'second/orders',
              'ground/check', 'intervals/examples', 'characters/trees',
              'binary/profiles', 'binary/trees'],
    'lattice': ['lattice/check_c4','lattice/check_phase'],
    'first': ['first/'+s for s in ('tree perturbation triangles folded masses blocks '
                                  'lifts gamma_check braid scattering channels').split()],
    'structure': ['./interpolation', 'neutral/checks', 'neutral/scaling', 'stability/check', 'stability/finite',
                  'stability/full_blocks', 'characters/trees', 'threshold/hex',
                  'threshold/window', 'threshold/one'] + [
        'charge/'+s for s in 'inputs check walls triality mixed signs charged selection bounds_full'.split()],
    'second': ['second/'+s for s in ('orders invariant vector coefficients same_state fuse '
                                    'transport nested strength large').split()],
    'quintic': ['quintic/'+s for s in ('geometry normalization local_maps image scaling fan other '
                                      'links pair route generic audit').split()],
    'foundations': ['cartan/'+s for s in 'cartan sheets orbits blocks quotient probe'.split()]
                   + ['angular/'+s for s in 'helix signed matrix contacts'.split()]
                   + ['cluster/'+s for s in 'columns finite rankone orders'.split()]
                   + ['paths/corners','paths/seeds'],
    'references': ['cluster/rebuild','sectors/orders','divisors/rebuild'],
    'ground': ['ground/'+s for s in ['predict','check','inverse','triality','affine','cubics',
                                    'block 17','block 23']],
    'intervals': ['intervals/'+s for s in ['examples','verify','paths','graded','mixed','rectangle',
                      'matrix G0 G1 F0 F1','long','long e','weights long-fixed.log longe-fixed.log']],
    'binary': ['binary/'+s for s in ['scan G 4 12','scan F 4 9','profiles','crosscheck 8',
                       'incidence G 12 2','incidence F 9 3','atlas','boundary','stress','partner',
                       'trees','rotate','angular','verify']],
}
FULL = list(GROUPS)[1:]


def run(root, spec, env):
    command, *args = spec.split()
    folder, name = command.split('/')
    directory = root / folder
    tag = {'local_maps':'explore', 'long':'longe-fixed' if args else 'long-fixed'}.get(name, name)
    if name in ('scan', 'incidence', 'block'):
        tag += '-' + args[0]
    log = directory / (tag + '.log')
    started = time.monotonic()
    print('Running', spec, flush=True)
    with log.open('w') as stream:
        data = (directory / (args[0]+'.jsonl')).open('w') if name=='scan' else None
        try:
            result = subprocess.run([sys.executable, '-Bu', name+'.py', *args], cwd=directory,
                                    env=env, stdout=data or stream, stderr=stream)
        finally:
            if data:
                data.close()
    lines = log.read_text().splitlines()
    if (result.returncode or not any(s.startswith('PASS') for s in lines)
            or any(s.lstrip().startswith(('FAIL', 'Traceback')) for s in lines)):
        print('\n'.join(lines[-20:]), file=sys.stderr)
        raise SystemExit(f'FAIL {spec} (exit {result.returncode}), see {log}')
    print(f'PASS {spec} ({time.monotonic()-started:.1f}s)', flush=True)
    if (folder,name) in [('ground','predict'),('intervals','examples'),('binary','verify')]:
        for f in 'GF':
            actual = directory / (f+'-evidence.csv' if name=='verify' else f+'.csv')
            expected = HERE / 'results' / (f+'-'+folder+'.csv')
            with actual.open(newline='') as a, expected.open(newline='') as b:
                if list(csv.reader(a)) != list(csv.reader(b)):
                    raise SystemExit(f'FAIL {actual} differs from {expected}')
            print('PASS identical rows', expected.name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('groups', nargs='*', metavar='GROUP', help=', '.join(GROUPS)+', all')
    p.add_argument('--out', type=Path, help='create a fresh directory for scripts and results')
    opts = p.parse_args()
    groups = opts.groups or ['quick']
    if groups == ['all']:
        groups = FULL
    if set(groups)-GROUPS.keys():
        p.error('use a listed group, or all by itself')
    if not __debug__:
        p.error('enable Python assertions')
    path = opts.out
    if path:
        path = path.resolve()
        if path.is_relative_to(HERE):
            p.error('choose a destination outside the script tree')
        path.mkdir(parents=True,exist_ok=False)
    else:
        path = Path(tempfile.mkdtemp(prefix='toda-bootstrap-'))
    print('Output directory', path, flush=True)
    environment = ['Python '+sys.version, *[name+'=='+version(name)
                   for name in ('numpy','scipy','sympy','mpmath')]]
    (path/'environment.txt').write_text('\n'.join(environment)+'\n')
    print(*environment, sep='\n', flush=True)
    root = path / 'briefs' / HERE.name
    shutil.copytree(HERE,root,ignore=shutil.ignore_patterns('__pycache__','*.log','*.jsonl','results'))
    (path/PRINTED).parent.mkdir(parents=True)
    shutil.copyfile(HERE.parents[1]/PRINTED, path/PRINTED)
    env = os.environ.copy()
    for var in ('PYTHONOPTIMIZE','PYTHONPATH'):
        env.pop(var,None)
    env.update(PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
               OMP_NUM_THREADS='1',PYTHONHASHSEED='0')
    for group in groups:
        for spec in GROUPS[group]:
            run(root,spec,env)
    print('PASS groups', *groups, 'in', path)

if __name__=='__main__':
    main()
