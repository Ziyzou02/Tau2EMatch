"""Write family definitions and reduction targets for a separate FIRE6 installation."""
import os, subprocess, time

WS = os.environ.get("CROSSCHECK_WOLFRAMSCRIPT", "wolframscript")
FIREDIR = os.environ.get("FIRE6_ROOT", "")
FIREM = os.path.join(FIREDIR, "FIRE6.m").replace("\\", "/") if FIREDIR else "FIRE6.m"
FIREBIN = os.environ.get("FIRE6_BIN", os.path.join(FIREDIR, "bin", "FIRE6") if FIREDIR else "FIRE6")

def run(cmd, cwd, log, timeout=None):
    os.makedirs(os.path.dirname(os.path.abspath(log)), exist_ok=True)
    t0 = time.time()
    with open(log, 'a') as fh:
        fh.write('\n### %s  cwd=%s  start=%s\n' % (' '.join(cmd), cwd, time.ctime()))
        fh.flush()
        p = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)
        fh.write('### exit=%d  wall=%.1fs\n' % (p.returncode, time.time() - t0))
    if p.returncode:
        raise subprocess.CalledProcessError(p.returncode, cmd)
    return p.returncode

def setup_family(famdir, name, loops, props, log):
    """Generate a FIRE start file for this family."""
    os.makedirs(famdir, exist_ok=True)
    with open(os.path.join(famdir, 'topology.wl'), 'w') as fh:
        fh.write('Internal = {%s};\nExternal = {};\nPropagators = {%s};\nReplacements = {};\n'
                 % (', '.join(loops), ', '.join(props)))
    with open(os.path.join(famdir, 'FIRE_start.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\nPrepareIBP[];\n'
                 'Prepare[AutoDetectRestrictions -> True, Parallel -> False];\nSaveStart["%s"];\n'
                 'Print["FIRE start saved"];\nQuit[];\n' % (FIREM, name))
    return [run([WS, '-file', 'FIRE_start.wl'], famdir, log)]

def reduce(famdir, name, integrals, threads, log, tag='red'):
    """integrals: list of index tuples. writes <tag>.target, runs FIRE, converts to Mathematica rules"""
    tgt = os.path.join(famdir, tag + '.target')
    with open(tgt, 'w') as fh:
        fh.write('{' + ','.join('{0,{%s}}' % ','.join(map(str, t)) for t in integrals) + '}')
    cfg = os.path.join(famdir, tag + '.config')
    with open(cfg, 'w') as fh:
        fh.write('#threads %d\n#variables d\n#start\n#problem 0 %s.start\n'
                     '#integrals %s.target\n#output %s.tables\n' % (threads, name, tag, tag))
    rc1 = run([FIREBIN, '-c', tag], famdir, log)
    with open(os.path.join(famdir, tag + '_result.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\n'
                 'rules = Tables2Rules["%s.tables", Together, True];\n'
                 'rules = rules /. G[0, a_] :> j[%s, Sequence @@ a];\n'
                 'masters = Union[Cases[Values[rules], _j, Infinity]];\n'
                 'Put[{masters, rules}, "%s_reduction.m"];\n'
                 'Print["masters: ", masters];\nPrint["nrules: ", Length[rules]];\nQuit[];\n'
                 % (FIREM, tag, name, tag))
    rc2 = run([WS, '-file', tag + '_result.wl'], famdir, log)
    return rc1, rc2
