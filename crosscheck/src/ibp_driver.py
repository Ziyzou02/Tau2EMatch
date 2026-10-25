"""
FIRE6 (C++) + LiteRed 1.84 reduction driver, modelled on the AMFlow FIRE+LiteRed interface.
usage (python):
    setup_family(famdir, name, loops, props)          # FIRE start + LiteRed symmetries + sbases
    reduce(famdir, name, integrals, threads)          # writes tables and results/reduction.m
All Mathematica runs use a clean kernel via wolframscript; logs and exit codes are recorded.
"""
import os, subprocess, time, json

WS = os.environ.get("CROSSCHECK_WOLFRAMSCRIPT", "wolframscript")
FIREDIR = os.environ.get("FIRE6_ROOT", "")
FIREM = os.path.join(FIREDIR, "FIRE6.m").replace("\\", "/") if FIREDIR else "FIRE6.m"
FIREBIN = os.environ.get("FIRE6_BIN", os.path.join(FIREDIR, "bin", "FIRE6") if FIREDIR else "FIRE6")
LITERED = os.environ.get("LITERED_PATH", "").replace("\\", "/")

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

def wl(s):
    return s

def setup_family(famdir, name, loops, props, log):
    os.makedirs(famdir, exist_ok=True)
    with open(os.path.join(famdir, 'topology.wl'), 'w') as fh:
        fh.write('Internal = {%s};\nExternal = {};\nPropagators = {%s};\nReplacements = {};\n'
                 % (', '.join(loops), ', '.join(props)))
    with open(os.path.join(famdir, 'FIRE_start.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\nPrepareIBP[];\n'
                 'Prepare[AutoDetectRestrictions -> True, Parallel -> False];\nSaveStart["%s"];\n'
                 'Print["FIRE start saved"];\nQuit[];\n' % (FIREM, name))
    with open(os.path.join(famdir, 'litered_start.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nAppendTo[$Path, "%s"];\nGet["LiteRed.m"];\nGet["%s"];\n'
                 'Get["topology.wl"];\nCreateNewBasis[%s, Directory -> "litered"];\nGenerateIBP[%s];\n'
                 'AnalyzeSectors[%s];\nFindSymmetries[%s, EMs -> True];\nDiskSave[%s];\n'
                 'Print["LiteRed done ", Length[UniqueSectors[%s]]];\nQuit[];\n'
                 % (LITERED, FIREM, name, name, name, name, name, name))
    with open(os.path.join(famdir, 'litered_cxx.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nLoadStart["%s", 0];\n'
                 'TransformRules["litered", "%s.lbases", 0];\nSaveSBases["%s"];\nPrint["sbases saved"];\nQuit[];\n'
                 % (FIREM, name, name, name))
    rc = [run([WS, '-file', 'FIRE_start.wl'], famdir, log),
          run([WS, '-file', 'litered_start.wl'], famdir, log),
          run([WS, '-file', 'litered_cxx.wl'], famdir, log)]
    return rc

def setup_family_nolr(famdir, name, loops, props, log):
    """FIRE start only; the restored final reduction route does not require LiteRed."""
    os.makedirs(famdir, exist_ok=True)
    with open(os.path.join(famdir, 'topology.wl'), 'w') as fh:
        fh.write('Internal = {%s};\nExternal = {};\nPropagators = {%s};\nReplacements = {};\n'
                 % (', '.join(loops), ', '.join(props)))
    with open(os.path.join(famdir, 'FIRE_start.wl'), 'w') as fh:
        fh.write('SetDirectory[DirectoryName[$InputFileName]];\nGet["%s"];\nGet["topology.wl"];\nPrepareIBP[];\n'
                 'Prepare[AutoDetectRestrictions -> True, Parallel -> False];\nSaveStart["%s"];\n'
                 'Print["FIRE start saved"];\nQuit[];\n' % (FIREM, name))
    return [run([WS, '-file', 'FIRE_start.wl'], famdir, log)]

def reduce(famdir, name, integrals, threads, log, tag='red', use_lbases=False):
    """integrals: list of index tuples. writes <tag>.target, runs FIRE, converts to Mathematica rules"""
    tgt = os.path.join(famdir, tag + '.target')
    with open(tgt, 'w') as fh:
        fh.write('{' + ','.join('{0,{%s}}' % ','.join(map(str, t)) for t in integrals) + '}')
    cfg = os.path.join(famdir, tag + '.config')
    with open(cfg, 'w') as fh:
        if use_lbases:
            fh.write('#threads %d\n#variables d\n#start\n#problem 0 %s.sbases\n#lbases %s.lbases\n'
                     '#integrals %s.target\n#output %s.tables\n' % (threads, name, name, tag, tag))
        else:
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
