"""Check whether two specific faults are caught by universal.py.
Uses temporary copies and the Python standard library only. Python 3.10+.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import json, sys
here = Path(__file__).resolve().parent
source = (here / 'universal.py').read_text()
joint = 'assert not any(pole.sums.values()) and not any(mean.sums.values())'
split = 'assert not any(pole.sums.values())\n    assert not any(mean.sums.values())'
if source.count(joint) != 1:
    raise RuntimeError('Unexpected verifier. Check version before running the controls.')
with TemporaryDirectory() as name:
    work = Path(name)
    script = work / 'universal.py'
    def execute(code):
        script.write_text(code)
        return run([sys.executable, '-B', str(script)], cwd=work, capture_output=True, text=True)
    for label in ('unchanged', 'pole', 'mean'):
        data = json.loads((here / 'universal.json').read_text())
        if label == 'pole':
            data['coefficients'][0] += 1     # c_1
        if label == 'mean':
            data['scale'] += 1               # d
        (work / 'universal.json').write_text(json.dumps(data))
        r = execute(source)
        if label == 'unchanged':
            if r.returncode or 'PASS: positive scale' not in r.stdout:
                raise RuntimeError(r.stderr or r.stdout)
            print('Original accepted.')
            continue
        if r.returncode == 0 or 'AssertionError' not in r.stderr or joint not in r.stderr:
            raise RuntimeError(r.stderr or 'Altered data did not fail at joint check.')
        # The original combines both checks. Identify the first failure in a diagnostic copy.
        t = execute(source.replace(joint, split))
        target = 'assert not any(' + label + '.sums.values())'
        if t.returncode == 0 or 'AssertionError' not in t.stderr or target not in t.stderr:
            raise RuntimeError(t.stderr or 'Unexpected diagnostic result.')
        print('Altered copy rejected. First failed check in diagnostic copy = ' + label + '.')
