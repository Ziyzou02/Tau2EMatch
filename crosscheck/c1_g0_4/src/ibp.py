"""
FIRE6 (C++) reduction driver for c1_g0_4 (own family directories under c1_g0_4/ibp/; no LiteRed).
usage:
  python3 -B src/ibp.py setup <FAM> '<loops comma sep>' '<props ; sep>'
  python3 -B src/ibp.py reduce <FAM> <tag> <integrals.txt> [threads]
Every external command is logged to logs/ibp_<FAM>.log with start time, wall time and the real exit status.
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import os, sys, subprocess, time

WS = os.environ.get("CROSSCHECK_WOLFRAMSCRIPT", "wolframscript")
FIREDIR = os.environ.get("FIRE6_ROOT", "")
FIREM = os.path.join(FIREDIR, "FIRE6.m").replace("\\", "/") if FIREDIR else "FIRE6.m"
FIREBIN = os.environ.get("FIRE6_BIN", os.path.join(FIREDIR, "bin", "FIRE6") if FIREDIR else "FIRE6")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))


def run(cmd, cwd, log):
    os.makedirs(os.path.dirname(os.path.abspath(log)), exist_ok=True)
    t0 = time.time()
    with open(log, 'a') as fh:
        fh.write('\n### %s  cwd=%s  start=%s\n' % (' '.join(cmd), cwd, time.ctime()))
        fh.flush()
        p = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
        fh.write('### exit=%d  wall=%.1fs\n' % (p.returncode, time.time() - t0))
    if p.returncode:
        raise subprocess.CalledProcessError(p.returncode, cmd)
    return p.returncode


def setup(name, loops, props):
    fd = os.path.join(ROOT, 'ibp', name)
    os.makedirs(fd, exist_ok=True)
    log = os.path.join(ROOT, 'logs', 'ibp_%s.log' % name)
    with open(os.path.join(fd, 'topology.wl'), 'w') as fh:
        fh.write('Internal = {%s};\nExternal = {};\nPropagators = {%s};\nReplacements = {};\n'
                 % (', '.join(loops), ', '.join(props)))
    with open(os.path.join(fd, 'FIRE_start.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\nPrepareIBP[];\n'
                 'Prepare[AutoDetectRestrictions -> True, Parallel -> False];\nSaveStart["%s"];\n'
                 'Print["FIRE start saved"];\nQuit[];\n' % (FIREM, name))
    return run([WS, '-file', 'FIRE_start.wl'], fd, log)


def reduce(name, tag, ints, threads=2):
    fd = os.path.join(ROOT, 'ibp', name)
    log = os.path.join(ROOT, 'logs', 'ibp_%s.log' % name)
    with open(os.path.join(fd, tag + '.target'), 'w') as fh:
        fh.write('{' + ','.join('{0,{%s}}' % ','.join(map(str, t)) for t in ints) + '}')
    with open(os.path.join(fd, tag + '.config'), 'w') as fh:
        fh.write('#threads %d\n#variables d\n#start\n#problem 0 %s.start\n#integrals %s.target\n#output %s.tables\n'
                 % (threads, name, tag, tag))
    rc1 = run([FIREBIN, '-c', tag], fd, log)
    with open(os.path.join(fd, tag + '_result.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\n'
                 'rules = Tables2Rules["%s.tables", Together, True];\n'
                 'rules = rules /. G[0, a_] :> j[%s, Sequence @@ a];\n'
                 'masters = Union[Cases[Values[rules], _j, Infinity]];\n'
                 'Put[{masters, rules}, "%s_reduction.m"];\n'
                 'Print["masters: ", masters];\nPrint["nrules: ", Length[rules]];\nQuit[];\n'
                 % (FIREM, tag, name, tag))
    rc2 = run([WS, '-file', tag + '_result.wl'], fd, log)
    return rc1, rc2


if __name__ == '__main__':
    if sys.argv[1] == 'setup':
        name = sys.argv[2]
        loops = [x.strip() for x in sys.argv[3].split(',')]
        props = [x.strip() for x in sys.argv[4].split(';')]
        print('setup exit', setup(name, loops, props))
    elif sys.argv[1] == 'reduce':
        name, tag, fl = sys.argv[2], sys.argv[3], sys.argv[4]
        th = int(sys.argv[5]) if len(sys.argv) > 5 else 2
        ints = [tuple(int(x) for x in l.split(',')) for l in open(fl).read().split('\n') if l.strip()]
        print('reduce exit', reduce(name, tag, ints, th), 'n', len(ints))
