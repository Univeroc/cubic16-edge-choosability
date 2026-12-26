"""Exact check for the graph of Example 7.10 in Galié, v3."""
from collections import defaultdict
from itertools import combinations, permutations
from collections import Counter
from pathlib import Path
import csv
import sys
from functools import lru_cache

FACES = "102 207 324 824 548 568 163 016 213 537 435 637 605 507 678 728".split()
E = [(i, j) for i, j in combinations(range(16), 2)
     if len(set(FACES[i]) & set(FACES[j])) == 2]
ORDER = (0, 7, 6, 8, 1, 12, 13, 9, 11, 5, 14, 15, 2, 3, 4, 10)
I = range(24)
STARS = [[i for i in I if v in E[i]] for v in ORDER]
PERM = {k: [(p, (-1)**sum(a > b for a,b in combinations(p,2)))
            for p in permutations(range(k))] for k in range(4)}

def check(test, message):
    if not test:
        raise ValueError(message)

def coefficient(target, removed=0):
    """At the first endpoint store the exponent owed at the other, plus 1.

    Three nonzero two-bit codes represent 0,1,2. Inactive edges have code 0.
    Each star contributes the determinant with powers 0,...,d-1.
    """
    todo = {0: 1}
    for star in STARS:
        active = [e for e in star if not (removed >> e) & 1]
        out = defaultdict(int)
        for key, value in todo.items():
            if value == 0:
                continue
            for exp, sign in PERM[len(active)]:
                state = key
                for e,d in zip(active, exp):
                    shift = 2*e
                    z = (key >> shift) & 3
                    if z:
                        if d+1 != z:
                            break
                        state -= z << shift
                    else:
                        r = target[e]-d
                        if not 0 <= r <= 2:
                            break
                        state += (r+1) << shift
                else:
                    out[state] += sign*value
        todo = out
    return todo.get(0, 0)

def moments():
    def entry(i,j):
        return coefficient([2-(t==i)+(t==j) for t in I])
    return [[entry(i,j) for j in I] for i in I]

def candidates(A):
    """Meet in the middle. The two sets of twelve columns sum to opposites."""
    def halves(start, sign):
        cols = [tuple(sign*row[j] for row in A) for j in range(start,start+12)]
        vals = [(0,)*24]
        for col in cols:
            vals += [tuple(a+b for a,b in zip(x,col)) for x in vals]
        return vals
    table = defaultdict(list)
    for lo,x in enumerate(halves(0,1)):
        table[x].append(lo)
    return [lo+(hi<<12) for hi,y in enumerate(halves(12,-1))
            for lo in table.get(y,[]) if lo or hi]

@lru_cache(None)
def matchings(mask, k):
    """All k-edge matchings in the given edge mask."""
    if k == 0:
        return (0,)
    if mask.bit_count() < k:
        return ()
    e = (mask & -mask).bit_length()-1
    rest = mask ^ (1<<e)
    disjoint = rest & DISJOINT[e]
    return (tuple((1<<e) | m for m in matchings(disjoint,k-1))
            + matchings(rest,k))

DISJOINT = [sum(1<<j for j in I if set(E[i]).isdisjoint(E[j])) for i in I]


PIVOT = 6
EXCEPTIONS = {224,32836}
HEADER = ['support_hex','matching_hex','coefficient']

def generate():
    check(len(FACES)==16 and len(E)==24 and sorted(ORDER)==list(range(16))
          and all(len(s)==3 for s in STARS) and E[PIVOT]==(2,8), "input")
    A = moments()
    check(all(A[i][i]==0 for i in I), "top coefficient")
    C = sorted(candidates(A))
    through = [s for s in C if (s >> PIVOT) & 1]
    print("Nonempty supports:", len(C), " Through edge 6:",len(through))
    print("By size:", sorted(Counter(s.bit_count() for s in through).items()))
    check(len(C)==3715 and len(through)==1858, "support counts")
    rows = []
    for s in through:
        if s in EXCEPTIONS:
            continue
        check(s.bit_count()%3 == 0, "size")
        cap = [2-((s>>i)&1) for i in I]
        for m in matchings(s,s.bit_count()//3):
            z = coefficient(cap,m)
            if z:
                rows.append((f'{s:06x}',f'{m:06x}',str(z)))
                break
        else:
            raise ValueError(f'no witness at {s:06x}')
    print("Single-colour certificates:",len(rows))
    for v,s,m in [(2,224,96),(8,32836,68)]:
        check({e for e in I if s>>e&1}=={i for i in I if v in E[i]}, "star")
        cap = [2-2*((s>>i)&1)-(i==0) for i in I]
        z = coefficient(cap,m)
        check(z == -2, "two-colour coefficient")
        print("Repeated star:",v," Coefficient:",z)
    return rows

if __name__ == '__main__':
    from contextlib import redirect_stdout
    with redirect_stdout(sys.stderr):
        result = generate()
    if sys.argv[1:] == ['--csv']:
        writer = csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow(HEADER)
        writer.writerows(result)
    else:
        check(not sys.argv[1:], "usage: python generate.py [--csv]")
        with Path(__file__).with_name("certificate.csv").open(encoding="ascii",newline="") as f:
            check(list(csv.reader(f)) == [HEADER]+[list(r) for r in result], "CSV mismatch")
        print("PASS")
