#!/usr/bin/env python3
"""Exact degree-twelve obstruction on six circles and their poles.

Run with Python 3.10+ and universal.json in this directory. No dependencies.
A string "0123" denotes (n0.n1)(n2.n3). In the tests only, n6=x.
A graph represents the average over relabelings. The two output spaces
average over six normals or over the five labels other than marked pole 5.
The input for each square is an ordinary polynomial BEFORE symmetrization.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
from math import prod
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def edge(i, j):
    return 7*max(i, j) + min(i, j)

def graph(s, degrees=None):
    if degrees is not None:
        assert Counter(map(int, s)) == Counter(dict(enumerate(degrees)))
    assert len(s) % 2 == 0
    return tuple(edge(int(i), int(j)) for i, j in zip(s[::2], s[1::2]))

class Average:
    """Accumulate a linear combination of orbit averages, using integer coefficients."""
    def __init__(self, n):
        self.cache = {}
        self.sums = Counter()
        self.perms = []
        for p in permutations(range(n)):
            p = p + tuple(range(n,7))
            self.perms.append(tuple(edge(i,j) for i in p for j in p))

    def add(self, c, g):
        g = tuple(sorted(g))
        if g not in self.cache:
            for relabel in self.perms:
                self.cache[tuple(sorted(map(relabel.__getitem__, g)))] = g
        self.sums[self.cache[g]] += c

def pole_test(c, g, out):
    # 6 * q(n5). Send each possible source label in turn to the marked pole.
    for k in range(6):
        p = list(range(6)) + [5]
        p[k], p[5] = p[5], p[k]
        out.add(c, (edge(p[e//7],p[e%7]) for e in g))

def pairings(c, legs, g, out):
    # Wick expansion. Equal labels are still distinct pairing choices.
    if not legs:
        out.add(c, g)
        return
    first, rest = legs[0], legs[1:]
    for i, other in enumerate(rest):
        if i and other == rest[i-1]:
            continue
        pairings(c*rest.count(other), rest[:i]+rest[i+1:],
                 g+(edge(first,other),), out)

def sphere_test(c, g, out):
    # 13!! * integral of Lq with area normalized to one. Delete |x|^2 factors.
    loops = g.count(edge(6,6))
    c *= prod(13-2*i for i in range(loops))
    legs = list(range(6)) + [e%7 for e in g if e//7==6 and e%7!=6]
    assert len(legs)==12-2*loops
    pairings(c, sorted(legs), tuple(e for e in g if e//7<6), out)

def minor(c, data, degrees, out):
    # A Gram minor has rank at most three in R^3, even for different row and column sets.
    rows, cols, rem = data
    assert len(rows)==len(cols)==4
    assert Counter(map(int,rows+cols+rem))==Counter(dict(enumerate(degrees)))
    for perm in permutations(range(4)):
        inversions = sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])
        diag = tuple(edge(int(rows[i]),int(cols[j])) for i,j in enumerate(perm))
        out.add(c*(-1)**inversions,graph(rem)+diag)

def verify():
    data = json.loads(Path(__file__).with_name('universal.json').read_text())
    pole, mean = Average(5), Average(6)
    coeff = data['coefficients']
    assert len(coeff)==377 and all(type(c) is int for c in coeff)
    scale = data['scale']
    assert type(scale) is int and scale>0
    for c,s in zip(coeff[:158],data['tests'],strict=True):
        g=graph(s,[3]*6+[6])
        pole_test(c,g,pole)
        sphere_test(c,g,mean)
    for c,d in zip(coeff[158:248],data['pole_relations'],strict=True):
        minor(c,d,[3]*5+[9],pole)
    for c,d in zip(coeff[248:369],data['mean_relations'],strict=True):
        minor(c,d,[4]*6,mean)
    for c,terms in zip(coeff[369:],data['squares'],strict=True):
        assert c>0
        assert all(type(a) is int for a,s in terms)
        f=[(a,graph(s,[2]*6)) for a,s in terms]
        for i,(a,g) in enumerate(f):
            for j in range(i+1):
                b,h=f[j]
                mean.add(-c*a*b*(1 if j==i else 2),g+h)
    mean.add(-scale,graph('000011112222333344445555',[4]*6))
    assert len(pole.sums)==190 and len(mean.sums)==187
    assert not any(pole.sums.values()) and not any(mean.sums.values())
    print('PASS: all 190 marked and 187 mean coefficients cancel exactly.')
    print('PASS: positive scale and all eight square coefficients strictly positive.')
    print('Scale =',scale)
    print('Square coefficients =',coeff[369:])
if __name__ == '__main__':
    verify()
