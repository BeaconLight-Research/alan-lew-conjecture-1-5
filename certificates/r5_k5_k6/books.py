"""Exact dimension-five largest-star certificate."""

import sys
from collections import Counter

from functools import cache, lru_cache
from math import comb, gcd, isqrt, sumprod
from functools import reduce

UNIT, GRID = 64, 4096
K = int(sys.argv[1])
ERROR = [0,0,0,0,16,24,32]
if K==6:
    ERROR[5]=0  # The rank-five sharp scan is the preceding induction step.
ERROR[K] = int(sys.argv[2])
CUT, GAP = 72, 14
GOAL = (5*K + comb(K,2))*UNIT + ERROR[K]
DELTA = (K+4)*UNIT + ERROR[K]-ERROR[K-1]
MIN_DEG = (UNIT+DELTA-6*UNIT)//UNIT+1
ORDER_LOW, ORDER_HIGH = (24 if K==5 else 31 if K==6 else 15),0
FACET_FIRST = sys.argv[-1] in ("facets","degree","mass")
ALL, DIFFUSE = -2, -1


def ceildiv(x, y):
    return -(-x // y)


def root(x):
    return isqrt(x - 1) + 1 if x else 0


def border(x, y, square):
    return ceildiv(x + y + root((x - y) ** 2 + 4 * square), 2)


def excess(a, j):
    return (a - 1) * j + comb(j, 2)


@cache
def scaled(a, j):
    return UNIT*excess(a, j)+(ERROR[j] if a==6 else 0)


def local(a,j,count):
    if a==6 and j in (4,5,6) and count<={4:19,5:29,6:38}[j]:
        return UNIT*excess(a,j)
    return scaled(a,j)


@cache
def moments(a, n, cap, star):
    """Caps for unordered contacts and the signed third adjacency moment."""
    if n < 2 or cap <= 1:
        return 0, 0
    b = min(n, cap)
    d = n - b
    e, k = moments(a, d, min(b, d), star)
    hits = min(2 * d, (a - 1) * b * (b - 1), 2 * ((a - 1) * (star - b) // (a - 2)))
    pairs = min(
        comb(b, 2) + e + hits, a * n * (b - 1) // 2, a * n * (star - 1) // (2 * (a - 1))
    )
    # The mixed cubic is piecewise linear; enumerate its integer knots.
    knots = [0, d, hits]
    if b > 2:
        knots += [2 * e // (b - 2), ceildiv(2 * e, b - 2)]
    knots = [min(hits, max(0, x)) for x in knots]
    mixed = max(3 * min(2 * e, (b - 2) * h) - 6 * max(0, h - d) for h in knots)
    cube = min(2 * (b - 2) * pairs, b * (b - 1) * (b - 2) + k + mixed)
    old_e, old_k = moments(a, n, b - 1, star)
    return max(pairs, old_e), max(cube, old_k)


def variance(j, trace, dim, square):
    v = max(0, dim * square - trace**2)
    return ceildiv(j * trace * UNIT + root(j * (dim - j) * v * UNIT**2), dim)


def cubic(j, current, twice_level, moment):
    rhs = j * j * moment * UNIT**3
    level = j * twice_level * UNIT // 2
    lo = level
    if current <= lo or current * (2 * current - 2 * level) ** 2 <= rhs:
        return current
    hi = current
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid * (2 * mid - 2 * level) ** 2 >= rhs:
            hi = mid
        else:
            lo = mid
    return hi


@cache
def raw(a, n, b, c, star, only_last=False):
    """Prefix upper bounds with a marked b-book and remainder degree <= c."""
    r, d = a - 1, n - b
    if d == 0:
        return (0,) + tuple((min(j, n) * r + b) * UNIT for j in range(1, K + 1))
    if b == 1:
        return tuple(min(j, n) * a * UNIT for j in range(K + 1))
    c = min(b, c, d)
    e, k = moments(a, d, c, star)
    active = min(d, (a - 1) * (star - b) // (a - 2))
    hits = min(2 * active, r * b * (b - 1))
    total = min(
        e + hits,
        a * n * (b - 1) // 2 - comb(b, 2),
        a * n * (star - 1) // (2 * r) - comb(b, 2),
    )
    assert total >= 0
    e, hits = min(e, total), min(hits, total)
    dim = d + min(b, d + K + 1)
    out = [0] + [(a * n - r * max(0, b - j)) * UNIT for j in range(1, K + 1)]
    for z in {0, b // 4, b // 2, 3 * b // 4, b}:
        trace = z + d
        square = z * z + d + 2 * total
        cube = (
            z**3
            + d
            + 6 * e
            + k
            + 3 * hits
            + 3 * min(2 * e, max(0, min(c, b - 1) - 1) * hits)
            + ceildiv(3 * z * active, b)
        )
        for j in range(K if only_last else 1, min(n, K) + 1):
            v = variance(j, trace, dim, square) + j * r * UNIT
            for y in range(-2 * r, r + 1):
                m = (
                    4 * cube
                    + (4 * r - 4 * y) * square
                    + (y * y - 4 * r * y) * trace
                    + r * y * y * dim
                )
                v = cubic(j, v, 2 * r + y, m)
            out[j] = min(out[j], v + (b - z) * UNIT)
    if not only_last or K==1:
        from head import head
        out[1]=min(out[1],head(a,n,b,c))
    return tuple(out)


@cache
def improved(a,n,b,c):
    from head import contrast_prefix, bordered_head
    r,d=a-1,n-b
    base=raw(a,n,b,c,n)
    if not d or b==1:
        return base, (0,)+tuple(min(j,b-1)*r*UNIT for j in range(1,K+1))
    rem=improved_caps(a,d,min(c,d))
    hits=min(2*d,r*b*(b-1))
    comp=[0]
    out=list(base)
    for j in range(1,K+1):
        comp.append(contrast_prefix(r,j,rem,hits*UNIT**2))
        out[j]=min(out[j],border(comp[j],(b+r)*UNIT+comp[j-1],ceildiv(d*UNIT**2,b)))
    out[1]=min(out[1],bordered_head(r,b,d,rem[1]))
    if n<=76:
        out=list(map(min,zip(out,pair_caps(a,n,b,min(d,c)))))
    return tuple(out),tuple(comp)

@cache
def pair_caps(a,n,b,p):
    from head import join_prefix,two_books
    u=n-b-p
    rem=improved_caps(a,u,p)
    pair=two_books(a,b,p)
    current=tuple(join_prefix(j,pair,rem,u,4*u*UNIT**2) for j in range(K+1))
    if p==1:return current
    return tuple(map(max,zip(current,pair_caps(a,n,b,p-1))))

@cache
def improved_caps(a,n,c):
    if n==0:return (0,)*(K+1)
    c=min(n,c)
    this=improved(a,n,c,c)[0]
    old=improved_caps(a,n,c-1) if c>1 else (0,)*(K+1)
    return tuple(min(n*UNIT+local(a,j,n),max(this[j],old[j])) if j else 0 for j in range(K+1))

@cache
def caps(a, n, cap):
    if not n:
        return (0,) * (K + 1)
    b = min(cap, n)
    v = raw(a, n, b, b, n)
    old = caps(a, n, b - 1) if b > 1 else (0,) * (K + 1)
    return tuple(
        min(n * UNIT + local(a,j,n), max(v[j], old[j])) for j in range(K + 1)
    )


def cut_rays(rows):
    """Double description in successive gaps, optional count, and scale."""
    dim = len(rows[0])
    rays = {
        tuple(int(i == j) for i in range(dim)): ((1 << dim) - 1) ^ (1 << j)
        for j in range(dim)
    }
    for idx, row in enumerate(rows, dim):
        products = {v: sumprod(v,row) for v in rays}
        pos = [v for v, p in products.items() if p > 0]
        neg = [v for v, p in products.items() if p < 0]
        keep = {
            v: mask | ((1 << idx) if products[v] == 0 else 0)
            for v, mask in rays.items()
            if products[v] >= 0
        }
        incidence = [0]*idx
        if pos and neg:
            for i, active in enumerate(rays.values()):
                while active:
                    bit = active & -active
                    incidence[bit.bit_length()-1] |= 1 << i
                    active ^= bit
        all_members = (1 << len(rays))-1
        for a in pos:
            for b in neg:
                face = rays[a] & rays[b]
                if face.bit_count() < dim - 2:
                    continue
                mask, members = face, all_members
                while mask and members.bit_count()>2:
                    bit = mask & -mask
                    members &= incidence[bit.bit_length()-1]
                    mask ^= bit
                if members.bit_count()!=2:
                    continue
                crossing = [products[a] * y - products[b] * x for x, y in zip(a, b)]
                div = reduce(gcd, crossing)
                keep[tuple(x // div for x in crossing)] = face | (1 << idx)
        rays = keep
    return rays


def tail_gap(a,n):
    return min(80,n//4) if n>72 else (20 if K==6 and a==5 else GAP)


@cache
def profile(a, n, b=ALL, tail=False, second=0):
    r, d = a - 1, n - b
    if b > 0 and not d:
        return (
            tuple(((b + r) if i == 0 else (r if i < b else 0)) * GRID for i in range(K))
            + (n * GRID,),
        )
    ray = tail and b < 0
    rows = {}

    def add(first, last, coef, count, rhs):
        # coef * sum(lambda[first:last]) <= (count*N+rhs)/UNIT
        w = tuple(-coef * UNIT * max(0, min(i, last) - first) for i in range(1, K + 1))
        if ray:
            w += (count,)
        else:
            rhs += count * n
        rows[w] = min(rows.get(w, rhs), rhs)

    if ray:
        add(0, 0, 0, UNIT, -n * UNIT)
    for j in range(1, K + 1):
        add(0, j, 1, UNIT, scaled(a, j) if tail else local(a,j,n))
        if not tail:
            v = improved(a,n,b,b)[0][j] if b > 0 else improved_caps(a,n,n)[j]
            add(0, j, 1, 0, v)
            if j > n:
                add(j - 1, j, 1, 0, 0)
    add(0, K, 1, a * UNIT, 0)
    if b == DIFFUSE:
        add(0, 1, 1, UNIT, -tail_gap(a,n) * UNIT)
    if b > 0:
        c = second or (d if tail else min(b, d))
        P = improved_caps(a, d, c)
        if second:
            from head import bordered_head
            add(0,1,1,0,bordered_head(r,b,d,raw(a,d,c,c,d)[1]))
            P = tuple(map(min,zip(P,improved(a,d,c,c)[0])))
        e, _ = moments(a, d, c, d)
        hits = 2 * d if tail else min(2 * d, r * b * (b - 1))
        dim = 2 * d if tail else d + min(d, b - 1)
        Q = [0]
        for j in range(1, K + 1):
            upper = min(
                P[j],
                max(
                    variance(i, d, dim, d + 2 * (e + hits))
                    for i in range(1, min(j, d) + 1)
                ),
            )
            for g in (2, 4, 6, 8, 10, 12, 16, 20, 24, 32):
                upper = min(
                    upper,
                    max(
                        (j - i) * g * (UNIT // 4)
                        + P[i]
                        - i * r * UNIT
                        + (ceildiv(4 * hits * UNIT, g) if i else 0)
                        for i in range(min(j, d) + 1)
                    ),
                )
            if tail and second and 0<d<=12:
                from complement import upper as complement_upper
                upper=min(upper,complement_upper(a,d,c)[j])
            from head import contrast_prefix
            Q.append(min(j * r * UNIT + upper,contrast_prefix(r,j,P,hits*UNIT**2)))
            if j < K:
                add(1, 1 + j, 1, 0, Q[j])
            if j > d + 1:
                add(j - 1, j, 1, 0, r * UNIT)
            add(
                0,
                j,
                1,
                0,
                border(Q[j], (b + r) * UNIT + Q[j - 1], ceildiv(d * UNIT**2, b)),
            )
            if not tail:
                add(0, j, 1, 0, improved(a,n,b,c)[0][j])
        add(0, 1, -1, 0, -(b + r) * UNIT)
        if tail:
            assert (b + r) * UNIT >= Q[1]
            add(0, 1, 1, 0, border((b + r) * UNIT, Q[1], ceildiv(d * UNIT**2, b)))
        if second > 0:
            assert not tail or b>=K
            rem = improved_caps(a,d-c,c)
            from head import join_prefix,two_books
            pair=two_books(a,b,c)
            for j in range(1,K+1):
                add(0,j,1,0,join_prefix(j,pair,rem,d-c,4*(d-c)*UNIT**2))
            add(0, 2, -1, 0, -(b+c+2*r)*UNIT)
            add(1, 2, -1, 0, -(c+r)*UNIT+root(ceildiv(c*UNIT**2,b)))
            for j in range(1,K-1):
                add(2,2+j,1,0,(r+2)*j*UNIT+rem[j])
            for j in range(3,K+1):
                add(0,j,1,0,(b+c+max(r*j+2,2*r+1+a*(j-2)))*UNIT+rem[j])
            if b==c:
                add(0,1,1,0,(b+r+2)*UNIT+rem[1])
    inequalities = [w + (rhs,) for w, rhs in rows.items()]
    out = set()
    for v in cut_rays(inequalities):
        slots = [sum(v[i:K]) for i in range(K)]
        if not v[-1]:
            assert ray and sum(slots) <= v[-2]
            continue
        count = v[-2] * GRID // v[-1] if ray else n * GRID
        out.add(tuple(ceildiv(x * GRID, v[-1]) for x in slots) + (count,))
    ordered = sorted(out, reverse=True)
    # Bit i represents the i-th generator. Intersect coordinate filters to
    # find a previously retained point which dominates the current one.
    filters = []
    for j in range(K+1):
        by_value = {}
        for i,p in enumerate(ordered):
            by_value[p[j]] = by_value.get(p[j],0) | (1<<i)
        running = 0
        for v in sorted(by_value,reverse=j<K):
            running |= by_value[v]
            by_value[v] = running
        filters.append(by_value)
    kept = []
    previous = 0
    for i,p in enumerate(ordered):
        candidates = previous
        for j,axis in enumerate(filters):
            candidates &= axis[p[j]]
            if not candidates:
                break
        if not candidates:
            kept.append(p)
            previous |= 1<<i
    assert kept, (a, n, b, tail)
    return tuple(kept)


@lru_cache(maxsize=131072)
def kernel(x, y, denominator):
    return ceildiv(x + y + GRID + root((x + GRID - y)**2 + (ceildiv(4*y*GRID*(denominator-x),denominator) if denominator else 4*y*GRID)), 2)


class PackedColumn:
    def __init__(self,levels):
        coefficients = {}
        for i,y in enumerate(levels):
            coefficients[y] = coefficients.get(y,0) | (1<<(40*i))
        self.coefficients = tuple(coefficients.items())

@lru_cache(maxsize=256)
def packed_exterior(points):
    unit = sum(1 << (40*j) for j in range(len(points)))
    cost = int.from_bytes(b''.join(p[K].to_bytes(5,'little') for p in points),'little')
    levels = tuple(PackedColumn(p[j] for p in points) for j in range(K))
    return unit, cost, levels

@lru_cache(maxsize=32768)
def packed_column(column,x,den):
    return sum(kernel(x,y,den)*coefficient for y,coefficient in column.coefficients)

def packed_fits(L,E,den,goal):
    unit, cost, cols = packed_exterior(E)
    guard = unit << 39
    # Each lane has its own guard bit. The checked scalar ranges prevent carries
    # or borrows between lanes, including on an unsuccessful comparison.
    assert max(p[K] for p in L)+max(p[K] for p in E)+goal < 1<<39
    assert K*(max(p[0] for p in L)+max(p[0] for p in E)+GRID) < 1<<39
    for l in L:
        gain = sum(packed_column(col,x,den) for col,x in zip(cols,reversed(l[:K])))
        if ((guard+cost+(l[K]+goal)*unit-gain)&guard) != guard:
            return False
    return True

class SpectrumNode:
    def __init__(self, points):
        self.points = points
        self.size = len(points)
        self.upper = tuple(map(max,zip(*points)))[:K]
        self.cost = min(p[K] for p in points)
        self.children = ()
        if self.size > 4:
            axis = max(range(K),key=lambda j:self.upper[j]-min(p[j] for p in points))
            ordered = sorted(points,key=lambda p:p[axis])
            mid = len(ordered)//2
            self.children = SpectrumNode(ordered[:mid]),SpectrumNode(ordered[mid:])

@lru_cache(maxsize=512)
def spectral_tree(points):
    return SpectrumNode(points)

@lru_cache(maxsize=32768)
def angular(L, E, order=0):
    if not L or not E:
        return True
    denominator = max(order*GRID, max(x[0] for x in L), max(x[0] for x in E)) if order else 0
    goal = GOAL*(GRID//UNIT)
    def gain(l,e):
        return sum(kernel(x,y,denominator) for x,y in zip(reversed(l[:K]),e))
    if gain(L[0],E[0]) > L[0][K]+E[0][K]+goal:
        return False
    if len(L)*len(E) <= 48:
        return all(gain(l,e)<=l[K]+e[K]+goal for l in L for e in E)
    if len(L)*len(E) >= 256:
        return packed_fits(L,E,denominator,goal)
    def fits(left,right):
        if gain(left.upper,right.upper) <= left.cost+right.cost+goal:
            return True
        if left.children and left.size>=right.size:
            return all(fits(child,right) for child in left.children)
        if right.children:
            return all(fits(left,child) for child in right.children)
        return all(gain(l,e)<=l[K]+e[K]+goal for l in left.points for e in right.points)
    return fits(spectral_tree(L),spectral_tree(E))


@lru_cache(maxsize=8192)
def signed(L, E, energy):
    if energy < 0:
        return False
    # Exact optimal Young price by sorting the absolute gaps.
    square = ceildiv(4 * energy * GRID**2 * UNIT, DELTA)
    if len(L)*len(E)>=256:
        from grid import signed as signed_grid
        return signed_grid(L,E,square,(GOAL-K*UNIT)*(GRID//UNIT))
    for l in L:
        for e in E:
            gaps = sorted(abs(l[K - 1 - i] - e[i]) for i in range(K))
            slack = (
                l[K]
                + e[K]
                + (GOAL - K*UNIT) * (GRID//UNIT)
                - sum(max(l[K - 1 - i], e[i]) for i in range(K))
            )
            if slack < 0:
                return False
            total = squares = 0
            for j, g in enumerate(gaps, 1):
                total += g
                squares += g * g
                num = 2 * slack + total
                if j == K or num <= j * gaps[j]:
                    if num * num < j * (square + squares):
                        return False
                    break
    return True


@cache
def one_book(b, defect):
    q = 5 * defect // 4
    for singles in range(q + 1):
        h = 2 * q - singles
        den = DELTA - 5*UNIT
        if (
            min(den * b - h*UNIT, den**2 - h*UNIT**2) < 0
            or b * (den * b - h*UNIT) * (den**2 - h*UNIT**2) < den**2 * singles * UNIT
        ):
            return False
    return True


def vertex_variance(s, m, unbounded):
    offset = (m - 6*K)*UNIT + GOAL
    return (
        m >= K
        and 5 * offset**2 >= 6 * K * (s - 1) * (m - K)*UNIT**2
        and (not unbounded or 10 * offset >= 6 * K * (s - 1)*UNIT)
    )


@cache
def whole(s, m):
    from recursive import book
    return all(
        one_book(b, s - b) or raw(6, m, b, b, s, True)[K] <= m*UNIT + GOAL
        or (m<=64 and book(m,s,b)[K]<=m*UNIT+GOAL)
        for b in range(1, s + 1)
    )


def first_sizes(a, n, tail):
    if not tail:
        return range(1, n + 1)
    gap = tail_gap(a,n)
    max_d = gap + 2 * a - 6 + ceildiv(4 * (n - 1), n - gap - a)
    return [DIFFUSE, *range(n - max_d, n + 1)]


def check(s,t,st,tt,counts,refine=None,star_high=0,ambient=0,exterior_high=0):
    fin = not st and not tt
    m = s + t
    if K in (5,6) and ((not tt and t<={5:5,6:9}[K]) or (not st and s<={5:16,6:18}[K])
        or (fin and m<={5:29,6:38}[K]) or (ORDER_HIGH and ORDER_HIGH<={5:23,6:30}[K])):
        return True
    if t == 0 or (t == 1 and K-1 >= 6) or 5*m*UNIT <= GOAL:
        counts["base"] += 1
        return True
    if not st and vertex_variance(s, m, tt):
        counts["variance"] += 1
        return True
    if fin and whole(s, m):
        counts["whole moments"] += 1
        return True
    if tt and s < CUT and s <= 25:
        end = t
        while not vertex_variance(s, s + end, True):
            end += 1
        if all(
            vertex_variance(s, s + i, False) or whole(s, s + i)
            for i in range(t, end)
        ):
            counts["finite tail subdivision"] += 1
            return True
    energy = -1 if tt else 9 * t
    n0 = m+3+int(FACET_FIRST) if fin else 0
    if ambient:n0=min(n0,ambient) if n0 else ambient
    if ORDER_HIGH:n0=min(n0,ORDER_HIGH-1) if n0 else ORDER_HIGH-1
    if fin and (n0+1 <= 14 or K*(n0+1)*UNIT <= m*UNIT+GOAL):
        counts["small order"] += 1
        return True
    L = profile(5, s, tail=st)
    E = profile(6, t, tail=tt)
    if angular(L, E, n0) or signed(L, E, energy):
        counts["aggregate"] += 1
        return True
    counts["first book splits"] += 1
    for b in first_sizes(5, s, st):
        d = s - b
        if ORDER_HIGH and b+5>ORDER_HIGH:continue
        if b > 0 and one_book(b, d):
            continue
        if not FACET_FIRST and b > 0 and not tt and (b > (d+t)+(d+t)//(MIN_DEG-1) or 5+(d+t)+(d+t)//(MIN_DEG-1) < ORDER_LOW):
            counts["single spine"] += 1
            continue
        A = profile(5, s, b, tail=st)
        n1 = 4 + (d+t)+(d+t)//(MIN_DEG-1) if not FACET_FIRST and b > 0 and not tt else n0
        if n0:
            n1 = min(n0,n1)
        if angular(A, E, n1) or signed(A, E, energy):
            continue
        for c in first_sizes(6, t, tt):
            if ORDER_HIGH and c+5>ORDER_HIGH:continue
            limit=s if not st else star_high
            if limit and c>0 and (c>limit or one_book(c,limit-c)):
                continue
            if fin and all(
                raw(6, m, v, v, s, True)[K] <= m*UNIT + GOAL
                for v in range(max(b, c), min(s, max(b, c + 1)) + 1)
            ):
                continue
            B = profile(6, t, c, tail=tt)
            order = n1
            if limit and c>0 and not FACET_FIRST:
                outsiders=limit+t-c
                N=4+outsiders+outsiders//(MIN_DEG-1)
                order=min(order,N) if order else N
            if not FACET_FIRST and b > 0 and c > 0 and c > d:
                u = d+t-c
                n = 10+u+u//(MIN_DEG-1)
                if n < max(b,c)+5 or n < ORDER_LOW or K*n*UNIT <= m*UNIT+GOAL:
                    counts["support"] += 1
                    continue
                order = min(order,n-1) if order else n-1
            if angular(A, B, order):
                counts["first angular"] += 1
                continue
            from localized import pays as shadow_pays
            shadow_order=c+5+2*(t-c) if not tt else (exterior_high+5+t-c if exterior_high and c>0 else 0)
            if shadow_order and shadow_pays(A,B,shadow_order):
                counts["shadow"] += 1
                continue
            h = energy
            if not tt and b > 0:
                hits = min(3 * t, 2 * min(d, t) + d * c)
                y, r = divmod(hits, t)
                h = t*y*(6-y) + r*(5-2*y)
            if signed(A, B, h):
                counts["first signed"] += 1
                continue
            from rebate import pays as rebate_pays
            if not tt and rebate_pays(A,B,h,c+5+2*(t-c)):
                counts["rebate"] += 1
                continue
            if K==6 and tt and c>=K and 0<t-c<=12:
                def paid_second(q):
                    pts=profile(6,t,c,True,q)
                    return angular(A,pts,order) or (shadow_order and shadow_pays(A,pts,shadow_order))
                if all(paid_second(q) for q in range(1,min(c,t-c)+1)):
                    continue
            if refine and fin and refine(s,t,b,c):
                continue
            return False
    return True

