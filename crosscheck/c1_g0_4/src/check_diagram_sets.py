"""Compare generated diagrams with fresh completion JSON; legacy text-log input remains supported.
Usage: python src/check_diagram_sets.py ttee|tta_A|tta_B|oed_X|oed_W completed.json [...]
"""
import os
import sys
import re
import json
from collections import Counter
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.append(str(HERE.parents[1] / 'src'))
os.environ.setdefault('CROSSCHECK_CACHE_ROOT', str(HERE.parent / 'cache'))
os.chdir(HERE.parent)

def generated(which):
    if which == 'ttee':
        import e1_ttee as module
        diagrams = module.diagrams(True)
    elif which in ('tta_A', 'tta_B'):
        import e1_tta as module
        diagrams = getattr(module, 'class' + which[-1])(True)
    elif which in ('oed_X', 'oed_W'):
        import oed_two as module
        diagrams = getattr(module, 'class' + which[-1])(True)
    else:
        raise ValueError('Unknown diagram set: ' + which)
    return [d.name for d in diagrams]

def main():
    which, *files = sys.argv[1:]
    if not files:
        raise ValueError('Supply fresh completion JSON or logs')
    expected = generated(which)
    done = []
    for filename in files:
        path = Path(filename)
        if path.suffix == '.json':
            record = json.loads(path.read_text())
            if record.get('returncode') != 0:
                raise ValueError('Incomplete command: ' + filename)
            done.extend(record['completed_diagrams'])
        else:
            for line in path.read_text().splitlines():
                match = re.match(r'^  (\S.*\S) (\d+\.\d)s$', line)
                if match:
                    done.append(match.group(1))
    missing = sorted(set(expected) - set(done))
    extra = sorted(set(done) - set(expected))
    duplicates = sorted(n for n, count in Counter(done).items() if count > 1)
    ok = not (missing or extra or duplicates) and len(set(expected)) == len(expected)
    print(json.dumps({'set': which, 'generated': len(expected), 'completed': len(done),
                      'missing': missing, 'extra': extra, 'duplicates': duplicates, 'ok': ok}, indent=2))
    return 0 if ok else 1

if __name__ == '__main__':
    sys.exit(main())
