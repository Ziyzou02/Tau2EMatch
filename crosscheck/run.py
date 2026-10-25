"""Thin independent-check runner. --plan and --check never start physics calculations."""
from __future__ import annotations
import argparse
import ast
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib

ROOT = Path(__file__).resolve().parent
C1 = 'c1_g0_4'
STAGES = ('dirac', 'three-loop', 'e2', 'zmd', 'c1', 'c1-gauge', 'secdec', 'masters', 'four-loop')


def recipe(stage, jobs):
    """Commands use existing local I/O and fresh subprocesses, never production dispatch."""
    steps = []
    def add(kind, script, *args, cwd='.', env=None, completed=None):
        steps.append(dict(kind=kind, script=script, args=list(map(str, args)), cwd=cwd,
                          env=env or {}, completed=completed))
    def py(script, *args, **kw): add('python', script, *args, **kw)
    def wl(script, *args, **kw): add('wolfram', script, *args, **kw)
    def reduce(family, tag):
        py('src/reduce_list.py', 'ibp/' + family, family,
           f'ibp/{family}/{tag}_integrals.txt', tag, jobs)
    if stage == 'dirac':
        wl('src/test_dirac_fc.wl')
        py('src/test_dirac.py')
    elif stage == 'three-loop':
        py('src/transfer3.py', ','.join(map(str, range(24))), jobs)
        py('src/export3.py')
        py('src/setup_F3.py')
        py('src/reduce_F3.py')
        wl('src/combine3.wl')
        wl('src/check3.wl')
    elif stage == 'e2':
        py('src/e2_three.py', jobs)
        py('src/collect_wl.py', 'results/E2/diag*.json', 'results/E2_all.m')
        py('src/setup_F3.py')
        py('src/reduce_list.py', 'ibp/F3', 'F3', 'results/E2_all_F3_integrals.txt', 'e2', jobs)
        wl('src/eval_e2.wl')
    elif stage == 'zmd':
        add('zmd', 'src/zmd_onshell.wl')
        wl('src/zeD_fc.wl')
        py('src/zeD.py')
    elif stage in ('c1', 'c1-gauge'):
        gauge = stage == 'c1-gauge'
        env = {'FL2_XI': '0' if gauge else '1'}
        sfx = '_xi0' if gauge else ''
        def cp(script, *args, **kw): py('src/' + script, *args, cwd=C1, env=env, **kw)
        def cw(script, *args): wl('src/' + script, *args, cwd=C1, env=env)
        def output(name): return 'results/' + name + sfx + '.m'
        groups = []
        if not gauge:
            cp('e1_three.py', 'results/e1_three', jobs)
            cp('collect.py', 'results/e1_three/d*.json', 'results/e1_three_all.m')
            cp('ibp.py', 'setup', 'F3', 'l,k1,k2',
               'l^2-1;(l+k1)^2-1;(l+k1+k2)^2-1;k1^2;k2^2;(k1+k2)^2')
            cp('ibp.py', 'reduce', 'F3', 'e1', 'results/e1_three_all_F3_integrals.txt', jobs)
            cp('e1_ct1.py')
            cp('json2m.py', 'results/me2_Btilde.json', 'results/me2_Btilde.m')
            cw('eval_r1.wl')
            cp('e1_pen4.py')
            groups += [[output('e1_pen4_B31')], [output('e1_pen4_B33')]]
            cp('oed_kterm.py', '--recompute')
        else:
            cp('test_se.py')
            groups += [[output('test_se_1loop')], [output('test_se_2loop')]]
        for script, stem in [('e1_tta.py','e1_tta'), ('e1_ttee.py','e1_ttee'), ('oed_two.py','oed_two')]:
            cp(script, 'one')
            groups.append([output(stem + '_1loop')])
        configurations = [('e1_tta.py','A','tta_A','e1_tta_2loop_A'),
                          ('e1_tta.py','B','tta_B','e1_tta_2loop_B'),
                          ('e1_ttee.py','two','ttee','e1_ttee_2loop_all'),
                          ('oed_two.py','X','oed_X','oed_two_2loop_X'),
                          ('oed_two.py','W','oed_W','oed_two_2loop_W')]
        for script, arg, which, stem in configurations:
            # The gauge evaluator reads the merged partitions under the part0 output name.
            if gauge and which in ('tta_B','ttee','oed_W'):
                files, records = [], []
                if which == 'ttee':
                    for cls in ('std', 'pen'):
                        for part in range(2):
                            record = f'results/completed_{which}_{cls}_{part}{sfx}.json'
                            cp(script, arg, cls, 'part', f'{part}/2', completed=record)
                            tag = f'pen_part{part}' if cls == 'pen' else f'part{part}'
                            files.append(output('e1_ttee_2loop_' + tag)); records.append(record)
                else:
                    for part in range(2):
                        record = f'results/completed_{which}_{part}{sfx}.json'
                        cp(script, arg, 'part', f'{part}/2', completed=record)
                        files.append(output(stem + f'_part{part}')); records.append(record)
                groups.append(files)
            else:
                record = f'results/completed_{which}{sfx}.json'
                cp(script, arg, completed=record)
                groups.append([output(stem)]); records = [record]
            cp('check_diagram_sets.py', which, *records)
        allfiles = [name for group in groups for name in group]
        cp('ibp.py', 'setup', 'V3', 'k1,k2', 'k1^2-1;k2^2-1;(k1+k2)^2-1')
        cw('v3_needed.wl', 'ibp/V3/needed.txt', *allfiles)
        cp('ibp.py', 'reduce', 'V3', 'v3', 'ibp/V3/needed.txt', jobs)
        for group in groups:
            cw('eval_fl2.wl', *group)
        if gauge:
            cw('assemble_gauge.wl', '_xi0')
        else:
            cw('assemble.wl', 'results/e1_tta_2loop_A_eval.m', 'results/e1_tta_2loop_B_eval.m',
               'results/e1_ttee_2loop_all_eval.m', 'results/oed_two_2loop_X_eval.m',
               'results/oed_two_2loop_W_eval.m')
    elif stage == 'secdec':
        with (ROOT/'secdec/runs.toml').open('rb') as handle:
            config = tomllib.load(handle)
        for run in config['runs']:
            py(run['generator'], *run['args'], cwd='secdec')
            add('make', run['name'], '-j' + str(jobs), 'disteval', cwd='secdec')
            py('run_int.py', run['name'], run['epsrel'], run['points'], jobs, cwd='secdec')
    elif stage == 'masters':
        py('src/masters_f4a.py')
        py('src/gegen_kite.py', 100, 40, '1,1,1')
        py('src/setup_F4.py')
        py('src/prepare_targets.py', 'master-checks')
        reduce('F4a', 'chk'); reduce('F4a', 'chk2')
        py('src/masters_values.py')
        wl('src/check_ibp.wl')
        wl('src/check_ibp2.wl')
        wl('src/kite_fit.wl')
        py('src/masters_values.py', 'results/kite_fit.json')
    elif stage == 'four-loop':
        py('src/four13.py', 'all', jobs)
        py('src/four22.py', 'all', jobs)
        py('src/run_ct2.py')
        py('src/ct2red.py', 'results/ct2_configs.pkl', jobs)
        py('src/prepare_targets.py', 'four-loop')
        py('src/collect4.py', 'results/four_all.m')
        py('src/setup_F3.py'); py('src/setup_F4.py')
        reduce('F4a', 'r3'); reduce('F3', 'r3'); reduce('F4b', 'r1')
        wl('src/prepare_f4b_images.wl'); reduce('F4a', 'r5')
        for projection in ('a1','a2','t1','t2','t3','t4'):
            wl('src/combine4.wl', 'r3,r5', 'r3', projection)
        wl('src/combine4.wl', 'r3,r5', 'r3', 'load')
    else:
        raise ValueError(stage)
    return steps


def dependency_status(stages):
    missing = []
    modules = {'sympy', 'gmpy2'}
    if set(stages) & {'secdec', 'masters'}:
        modules |= {'numpy','scipy','mpmath'}
    if 'secdec' in stages:
        modules.add('pySecDec')
    for module in sorted(modules):
        found = importlib.util.find_spec(module) is not None
        print(('OK ' if found else 'MISSING ') + 'Python module ' + module)
        if not found: missing.append(module)
    ws = os.environ.get('CROSSCHECK_WOLFRAMSCRIPT','wolframscript')
    if any(s != 'secdec' for s in stages):
        found = shutil.which(ws) is not None
        print(('FOUND ' if found else 'MISSING ') + 'wolframscript executable')
        if not found:
            missing.append('wolframscript')
        else:
            # Some installations return exit 0 even when no kernel is configured.
            # Require a marker from the kernel, not merely a process exit code.
            try:
                probe = subprocess.run([ws, '-code', 'Print["CROSSCHECK_KERNEL_READY"]'],
                                       capture_output=True, text=True, timeout=25)
                ready = probe.returncode == 0 and 'CROSSCHECK_KERNEL_READY' in probe.stdout.splitlines()
            except (OSError, subprocess.TimeoutExpired):
                ready = False
            print(('OK ' if ready else 'MISSING ') + 'working Wolfram kernel (non-physics marker probe)')
            if not ready: missing.append('working Wolfram kernel')
    if set(stages) & {'three-loop','e2','c1','c1-gauge','masters','four-loop'}:
        fire_root = os.environ.get('FIRE6_ROOT','')
        fire_bin = os.environ.get('FIRE6_BIN', str(Path(fire_root)/'bin/FIRE6') if fire_root else 'FIRE6')
        found = shutil.which(fire_bin) is not None
        print(('OK ' if found else 'MISSING ') + 'FIRE6 executable')
        if not found: missing.append('FIRE6 executable')
        # Explicit installation root is required so the Mathematica package is verifiable.
        found = bool(fire_root) and (Path(fire_root)/'FIRE6.m').is_file()
        print(('OK ' if found else 'MISSING ') + 'FIRE6_ROOT/FIRE6.m')
        if not found: missing.append('FIRE6_ROOT/FIRE6.m')
    if 'secdec' in stages:
        found = shutil.which(os.environ.get('CROSSCHECK_MAKE','make')) is not None
        print(('OK ' if found else 'MISSING ') + 'make executable')
        if not found: missing.append('make')
    if set(stages) & {'dirac','zmd'}:
        print('REQUIRES FeynCalc in the selected Wolfram kernel; availability not inferred from executable discovery')
    return missing


def check(stages, steps):
    problems = []
    for path in ROOT.rglob('*.py'):
        if any(part in {'cache','__pycache__'} for part in path.relative_to(ROOT).parts): continue
        try: ast.parse(path.read_text(encoding='utf-8-sig'), filename=path.relative_to(ROOT).as_posix())
        except SyntaxError as error: problems.append(str(error))
    for step in steps:
        if step['kind'] in {'python','wolfram','zmd'} and not (ROOT/step['cwd']/step['script']).is_file():
            problems.append('Missing entry point ' + step['cwd'] + '/' + step['script'])
    for module in 'amp ct2 dirac fam fastpmul gen gser postproc weingarten'.split():
        if not (ROOT/'src'/f'{module}.py').is_file(): problems.append('Missing shared module ' + module)
        if (ROOT/C1/'src'/f'{module}.py').exists(): problems.append('Duplicate shared module ' + module)
    print('SOURCE CHECK: ' + ('FAILED' if problems else 'OK'))
    for problem in problems: print(problem)
    missing = dependency_status(stages)
    print('This checks source/configuration only; no numerical or symbolic physics result was recomputed.')
    return 1 if problems else (2 if missing else 0)


def command(step):
    kind, script, args = step['kind'], step['script'], step['args']
    if kind == 'python': return [sys.executable, '-B', script, *args]
    if kind in ('wolfram','zmd'): return [os.environ.get('CROSSCHECK_WOLFRAMSCRIPT','wolframscript'), '-file', script, *args]
    if kind == 'make': return [os.environ.get('CROSSCHECK_MAKE','make'), '-C', script, *args]
    raise ValueError(kind)


def execute(step):
    cwd = ROOT/step['cwd']
    for directory in ('results','cache','logs','ibp'):
        (cwd/directory).mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', CROSSCHECK_CACHE_ROOT=str(cwd/'cache'))
    env.update(step['env'])
    cmd = command(step)
    if step['kind'] == 'zmd':
        # zmd_post needs raw InputForm lines, so capture just this run into a temporary file.
        with tempfile.TemporaryDirectory(prefix='fourloop-zmd-') as tmp:
            captured = Path(tmp)/'zmd_onshell.txt'
            with captured.open('w', encoding='utf-8') as handle:
                subprocess.run(cmd, cwd=cwd, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True)
            subprocess.run([cmd[0], '-file', 'src/zmd_post.wl', captured.as_posix()], cwd=cwd, env=env, check=True)
        return
    completed = []
    io_failure = False
    process = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               text=True, encoding='utf-8', errors='replace')
    for line in process.stdout:
        print(line, end='', flush=True)
        if step['kind'] == 'wolfram' and any(marker in line for marker in ('Get::noopen', 'Import::nffil', 'Syntax::', 'configuration file')):
            io_failure = True
        match = re.match(r'^  (\S.*\S) (\d+\.\d)s$', line.rstrip('\r\n'))
        if match: completed.append(match.group(1))
    returncode = process.wait()
    if step['completed']:
        record = {'script':step['script'], 'args':step['args'], 'env':step['env'],
                  'returncode':returncode, 'completed_diagrams':completed}
        (cwd/step['completed']).write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    if returncode: raise subprocess.CalledProcessError(returncode, cmd)
    if io_failure: raise RuntimeError('Wolfram reported an input/configuration error despite exit status 0')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=(*STAGES, 'all'), default='all')
    parser.add_argument('--jobs', type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--plan', action='store_true')
    mode.add_argument('--check', action='store_true')
    mode.add_argument('--execute', action='store_true', help='Actually run the selected expensive calculations')
    args = parser.parse_args()
    if args.jobs < 1: parser.error('--jobs must be positive')
    stages = STAGES if args.stage == 'all' else (args.stage,)
    steps = [step for stage in stages for step in recipe(stage, args.jobs)]
    if args.check: return check(stages, steps)
    if not args.execute:
        print('Independent checks of script/ results; the four-loop assembly uses MS0. See coverage.md for comparison scope.')
        print('Dependencies: masters requires secdec results; four-loop requires completed masters for numeric assembly.')
        for number, step in enumerate(steps,1):
            display = [step['kind'], step['script'], *step['args']]
            print(f'{number:03d} [{step["cwd"]}] ' + json.dumps(display, ensure_ascii=False)
                  + (' env=' + json.dumps(step['env']) if step['env'] else ''))
        return 0
    if dependency_status(stages):
        print('BLOCKED: install/configure the missing dependencies; no calculation started.')
        return 2
    # Prevent a successful-looking numeric assembly without the selected upstream stage.
    if args.stage == 'masters':
        required = ['secdec/'+n+'_result.json' for n in ('J19','J19it','KITEd3','TOP')]
    elif args.stage == 'four-loop': required = ['results/masters_values.m']
    else: required = []
    absent = [name for name in required if not (ROOT/name).is_file()]
    if absent:
        print('BLOCKED: missing upstream outputs: ' + ', '.join(absent)); return 2
    for number, step in enumerate(steps,1):
        print(f'[{number}/{len(steps)}] {step["cwd"]}/{step["script"]}', flush=True)
        execute(step)
    return 0

if __name__ == '__main__':
    sys.exit(main())
