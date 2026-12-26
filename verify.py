"""Standalone certificate verifier. Python 3.10+, standard library only.

Read edges as printed. Compute coefficients by recursive boundary assignment.
Enumerate all binary solutions of the moment equations by rational elimination.
No imports from the generator or third-party packages.
"""
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

EDGES = [(0,1),(0,7),(0,8),(1,13),(1,15),(2,3),(2,8),(2,10),
         (3,4),(3,15),(4,5),(4,10),(5,12),(5,14),(6,7),(6,8),
         (6,11),(7,12),(9,10),(9,11),(9,13),(11,14),(12,13),(14,15)]
V = range(16)
J = range(24)
ALL = frozenset(J)
# A different traversal from the generator. Order inside each star stays fixed.
ORDER = (10,4,3,2,15,14,5,11,9,13,12,1,8,6,7,0)
STAR = [tuple(i for i in J if v in EDGES[i]) for v in ORDER]

def require(ok, detail):
    if not ok:
        raise ValueError(detail)

def members(s):
    require(0 <= s < (1<<24), "mask out of range")
    return frozenset(i for i in J if (1<<i) & s)

def coeff(removed, target):
    # At level j, residuals contains the powers still needed on the
    # edges with exactly one endpoint processed. Other powers are implicit.
    if sum(target[i] for i in ALL-removed) != sum(
            d*(d-1)//2 for d in (len(set(st)-removed) for st in STAR)):
        raise ValueError("degree mismatch")
    boundary = [()]
    for st in STAR:
        boundary.append(tuple(sorted(set(boundary[-1]) ^ (set(st)-removed))))

    @lru_cache(None)
    def visit(j, residuals):
        if j == 16:
            return int(not residuals)
        need = dict(zip(boundary[j], residuals))
        inc = [i for i in STAR[j] if i not in removed]
        # Powers at second endpoints are forced. Permute only the unused ones.
        free = [i for i in inc if i not in need]
        used = {need[i] for i in inc if i in need}
        d = len(inc)
        if len(used)+len(free) != d or not used <= set(range(d)):
            return 0
        ans = 0
        for p in permutations(set(range(d))-used):
            powers = dict(zip(free,p))
            powers.update(need)
            sign = 1
            for a,b in combinations(inc,2):
                if powers[a] > powers[b]:
                    sign = -sign
            state = tuple(need[i] if i in need else target[i]-powers[i]
                          for i in boundary[j+1])
            if all(0 <= t <= 2 for t in state):
                ans += sign*visit(j+1,state)
        return ans
    val = visit(0,())
    visit.cache_clear()
    return val

def possible():
    # Coefficients of P with one exponent lowered and one raised.
    B = []
    for i in J:
        row = []
        for j in J:
            a = [2]*24
            a[i] -= 1
            a[j] += 1
            row.append(Fraction(coeff(set(),a)))
        require(row[i] == 0,"central coefficient")
        B.append(row)
    pivots = []
    for j in J:
        k = len(pivots)
        pivot = next((i for i in range(k,24) if B[i][j]),None)
        if pivot is None:
            continue
        B[k],B[pivot] = B[pivot],B[k]
        B[k] = [x/B[k][j] for x in B[k]]
        for i in J:
            if i != k and B[i][j]:
                B[i] = [x-B[i][j]*y for x,y in zip(B[i],B[k])]
        pivots.append(j)
    free = sorted(ALL-set(pivots))
    print("Moment rank:",len(pivots)," Free positions:",len(free))
    require(len(free)==16, "unexpected nullity")
    # Enumerate the free coordinates in binary order, accumulating fractions.
    sums = [(Fraction(0),)*len(pivots)]
    for j in free:
        sums += [tuple(x[i]-B[i][j] for i in range(len(pivots))) for x in sums]
    masks = set()
    for bits,x in enumerate(sums):
        if all(y in (0,1) for y in x):
            s = sum(1<<j for i,j in enumerate(free) if bits>>i&1)
            s |= sum(1<<j for j,y in zip(pivots,x) if y)
            if s:
                masks.add(s)
    through = {s for s in masks if 6 in members(s)}
    print("Nonempty supports:",len(masks)," Through edge 6:",len(through))
    print("By size:",sorted(Counter(s.bit_count() for s in through).items()))
    require(len(masks)==3715 and len(through)==1858,"unexpected counts")
    return through

def verify(path):
    T = "102 207 324 824 548 568 163 016 213 537 435 637 605 507 678 728".split()
    require(EDGES==[(i,j) for i,j in combinations(V,2)
                    if len(set(T[i]) & set(T[j]))==2], "face dual")
    require(sorted(ORDER)==list(V) and all(len(s)==3 for s in STAR)
            and EDGES[6]==(2,8), "wrong graph")
    pending = possible()
    with path.open(encoding='ascii',newline='') as f:
        data = csv.reader(f)
        require(next(data)==['support_hex','matching_hex','coefficient'], "header")
        for a,b,c in data:
            s,m,z = int(a,16),int(b,16),int(c)
            require(s in pending, "duplicate or extraneous row")
            S,M = members(s),members(m)
            require(M <= S and 3*len(M)==len(S), "matching size or support")
            require(len({v for i in M for v in EDGES[i]})==2*len(M), "not a matching")
            require(z != 0 and coeff(M,[2-int(i in S) for i in J])==z,
                    f"wrong coefficient at {a}")
            pending.remove(s)
    require(pending=={224,32836}, "wrong exception set")
    print("Verified 1856 nonzero single-colour witnesses.")
    for v,s,pair in [(2,224,(5,6)),(8,32836,(2,6))]:
        S = members(s)
        require(S=={i for i in J if v in EDGES[i]}, "wrong star")
        M = set(pair)
        require(M < S and len(M)==2 and 0 not in S, "wrong pair")
        z = coeff(M,[2-2*int(i in S)-int(i==0) for i in J])
        print("Repeated star:",v," Coefficient:",z)
        require(z==-2, "repeated star witness")
    print("PASS")

if __name__ == '__main__':
    verify(Path(__file__).with_name('certificate.csv'))
