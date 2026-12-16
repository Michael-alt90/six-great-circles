"""Exact Cartesian replay for the spherical cubature certificate. See README.md."""
from pathlib import Path
from itertools import permutations
from hashlib import sha256
import json, subprocess, sys, tempfile

here = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv)>1 else here.parent / "proof" / "universal.json"
raw = src.read_bytes()
print("Input SHA-256", sha256(raw).hexdigest(), flush=True)
d = json.loads(raw)
C, D = d["coefficients"], d["scale"]
def require(ok):
    if not ok:
        raise ValueError("Unexpected input")
require(type(D) is int and D>0)
require(len(C)==377 and len(d["tests"])==158 and len(d["squares"])==8)
def check(s,deg):
    require(isinstance(s,str) and sorted(s)==list(''.join(str(i)*k for i,k in enumerate(deg))))
tests = []
for s,c in zip(d["tests"], C[:158]):
    check(s,[3]*6+[6])
    require(type(c) is int)
    tests.append((c,s))

# The scale term and the eight squares. Form every ordered pair before
# averaging, *never* averaging F individually. All dot products commute.
def ordered(s):
    return ''.join(sorted(''.join(sorted(e)) for e in zip(s[::2],s[1::2])))
right = {ordered("000011112222333344445555"):D}
for b,f in zip(C[-8:],d["squares"]):
    require(type(b) is int and b>0)
    for a,s in f:
        check(s,[2]*6)
        require(type(a) is int)
    for a,s in f:
        for e,t in f:
            k = ordered(s+t)
            right[k] = right.get(k,0) + b*a*e
# Save time only on the right side by combining dot products equivalent
# under the six-normal average. The computation below still fully expands
# each remaining term in actual xyz coordinates. No Gram minors are used.
def combine(right):
    maps = [str.maketrans("012345",''.join(p)) for p in permutations("012345")]
    while right:
        s,c=right.popitem()
        for m in maps:
            c += right.pop(ordered(s.translate(m)),0)
        if c:
            yield (c,s)
rhs=list(combine(right))
print("Input terms",len(tests), "and right-side orbit representatives",len(rhs),flush=True)
if len(sys.argv)>3: raise SystemExit("Expected a certificate and at most one control.")
if len(sys.argv)>2:
    if sys.argv[2]=="alter-test": tests[0] = (tests[0][0]+1,tests[0][1])
    elif sys.argv[2]=="alter-scale": rhs.append((1,"000011112222333344445555"))
    else: raise SystemExit("Controls are alter-test or alter-scale.")
    print("Intentional perturbation",sys.argv[2],flush=True)
payload=''.join(f"{c} {s}\n" for c,s in tests+rhs)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'expand'
    subprocess.run(["g++","-std=c++17","-O3",str(here/"cartesian.cpp"),"-o",str(exe),"-lgmpxx","-lgmp"],check=True)
    sys.exit(subprocess.run([str(exe)],input=payload,text=True).returncode)
