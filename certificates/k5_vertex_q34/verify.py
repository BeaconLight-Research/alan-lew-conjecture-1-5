# Exact integer verifier: rank-5 vertex-omission test for q = 3 and q = 4 exterior facets.
# No floating point anywhere.  Charges are in units of 1/256.
#
# Model (all integers).  An exterior component is a ridge-connected set of q facets, each a
# (d+1)-subset of labels.  Every (facet, label) pair carries a selection bit: the deleted
# facet is a link facet of the vertex star.  E, H, W = U^T U are Gram matrices of boundary
# chains; the charge is the rounded-up count of positive levels of the vertex-cut comparator
#   T = [[0, U/sqrt p], [U^T/sqrt p, (VP)/p]],  VP = p(x0-a) I + w(E - x0 I) + H,
# i.e. the positive roots z of det(p z^2 I - z VP - W) on the 1/256 grid.
import sys

NG = 256
K4_RECEIPT = {
    5: ((584, 381, 230, 144), (1158, 791, 513, 343)),
    6: ((597, 401, 256, 167), (1190, 834, 565, 386)),
    7: ((612, 422, 277, 187), (1229, 878, 606, 424)),
    8: ((627, 441, 301, 208), (1262, 916, 650, 465)),
    9: ((642, 460, 320, 226), (1297, 956, 688, 499)),
}


def tri(n):
    return n * (n - 1) // 2


# ---------------------------------------------------------------- exact inertia (order <= 4)
def det3(a, b, c, d_, e_, f, g, h, i):
    return a * (e_ * i - f * h) - b * (d_ * i - f * g) + c * (d_ * h - e_ * g)


def det4(m):
    s = 0
    for c in range(4):
        if m[0][c] == 0:
            continue
        r = [[m[i][j] for j in range(4) if j != c] for i in range(1, 4)]
        t = det3(r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2])
        s += (-1 if c & 1 else 1) * m[0][c] * t
    return s


def esyms(m, q):
    # sums of principal minors of order 1..q
    if q == 1:
        return [m[0][0]]
    if q == 2:
        return [m[0][0] + m[1][1], m[0][0] * m[1][1] - m[0][1] * m[0][1]]
    if q == 3:
        e1 = m[0][0] + m[1][1] + m[2][2]
        e2 = (m[0][0] * m[1][1] - m[0][1] * m[0][1] + m[0][0] * m[2][2] - m[0][2] * m[0][2]
              + m[1][1] * m[2][2] - m[1][2] * m[1][2])
        e3 = det3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2])
        return [e1, e2, e3]
    e1 = m[0][0] + m[1][1] + m[2][2] + m[3][3]
    e2 = 0
    e3 = 0
    for i in range(4):
        for j in range(i + 1, 4):
            e2 += m[i][i] * m[j][j] - m[i][j] * m[i][j]
    for i in range(4):
        for j in range(i + 1, 4):
            for k in range(j + 1, 4):
                e3 += det3(m[i][i], m[i][j], m[i][k], m[j][i], m[j][j], m[j][k], m[k][i], m[k][j], m[k][k])
    return [e1, e2, e3, det4(m)]


def pos_count(m):
    # number of positive eigenvalues of a symmetric integer matrix (real-rooted: Descartes is exact)
    q = len(m)
    if q == 0:
        return 0
    es = esyms(m, q)
    co = [1]
    for k in range(q):
        co.append(es[k] if (k + 1) % 2 == 0 else -es[k])
    co = [c for c in co if c != 0]
    v = 0
    for i in range(len(co) - 1):
        if (co[i] > 0) != (co[i + 1] > 0):
            v += 1
    return v


def gcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def nullspace(m):
    n = len(m)
    rows = [r[:] for r in m]
    piv = []
    r = 0
    for c in range(n):
        pr = -1
        for i in range(r, n):
            if rows[i][c] != 0:
                pr = i
                break
        if pr < 0:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        for i in range(n):
            if i != r and rows[i][c] != 0:
                f1 = rows[r][c]
                f2 = rows[i][c]
                rows[i] = [f1 * x - f2 * y for x, y in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        lcm = 1
        for i, pc in enumerate(piv):
            ap = abs(rows[i][pc])
            lcm = lcm * ap // gcd(lcm, ap)
        v = [0] * n
        v[f] = lcm
        for i, pc in enumerate(piv):
            v[pc] = -rows[i][f] * (lcm // rows[i][pc])
        basis.append(v)
    return basis


def rank_and_posker(W, VP):
    q = len(W)
    ns = nullspace(W)
    rank = q - len(ns)
    if not ns:
        return rank, 0
    K = [[sum(u[i] * VP[i][j] * v[j] for i in range(q) for j in range(q)) for v in ns] for u in ns]
    return rank, pos_count(K)


# ---------------------------------------------------------------- charge of one component
def vp_matrix(k, d, j, e, E, H):
    q = len(E)
    x0 = d + k - 1
    w = d + 2
    p = w + x0 - e
    a = d + j
    return p, [[(p * (x0 - a) - w * x0 if i == jj else 0) + w * E[i][jj] + H[i][jj]
                for jj in range(q)] for i in range(q)]


def level_neg(q, p, n, VP, W):
    G = [[-((p * n * n if i == jj else 0) - n * NG * VP[i][jj] - NG * NG * W[i][jj])
          for jj in range(q)] for i in range(q)]
    return pos_count(G)


def charge(k, d, j, e, E, H, W):
    q = len(E)
    p, VP = vp_matrix(k, d, j, e, E, H)
    r, pk = rank_and_posker(W, VP)
    n0 = r + pk
    if n0 == 0:
        return 0
    cache = {}

    def N(n):
        if n == 0:
            return n0
        if n not in cache:
            cache[n] = level_neg(q, p, n, VP, W)
        return cache[n]

    hi = 1
    while N(hi) > 0:
        hi *= 2
    total = 0
    top = hi
    for kk in range(1, n0 + 1):
        lo = 0
        up = top
        while up - lo > 1:
            mid = (lo + up) // 2
            if N(mid) >= kk:
                lo = mid
            else:
                up = mid
        total += 1 + lo
        top = up
    return total


# ---------------------------------------------------------------- singleton / adjacent pair (closed forms)
# These are the order-1 and order-2 charges of the previous pillar; below they are cross-checked
# against the general engine, which treats them as the q = 1 and q = 2 components.
def neg2(m00, m01, m11):
    det = m00 * m11 - m01 * m01
    tr = m00 + m11
    if det > 0:
        return 2 if tr < 0 else 0
    if det < 0:
        return 1
    return 1 if tr < 0 else 0


def pos2(m00, m01, m11):
    return neg2(-m00, -m01, -m11)


def charge_single(k, d, j, h):
    x0 = d + k - 1
    e = d + 1
    w = d + 2
    p = w + x0 - e
    a = d + j
    uu = h * (d + 1 - h)
    vp = p * (x0 - a) + w * (e - x0) + h
    if uu != 0:
        tot = 1
    else:
        tot = 1 if vp > 0 else 0
    n = 1
    while True:
        c = p * (n + NG * (a - x0))
        g = n * (c + NG * (w * (x0 - e) - h)) - NG * NG * uu
        if g >= 0:
            break
        tot += 1
        n += 1
    return tot


def charge_pair(k, d, j, b0, i, jj, l, e_pair):
    x0 = d + k - 1
    w = d + 2
    p = w + x0 - e_pair
    a = d + j
    ed = d + 1
    h1 = b0 + i
    h2 = b0 + jj
    off = l if b0 == 0 else d - i - jj + l
    u00 = h1 * (d + 1 - h1)
    u01 = off
    u11 = h2 * (d + 1 - h2)
    vp0 = p * (x0 - a) + w * (ed - x0) + h1
    vp1 = w * 1 + b0
    vp2 = p * (x0 - a) + w * (ed - x0) + h2
    det = u00 * u11 - u01 * u01
    if det > 0:
        tot = 2
    elif u00 == 0 and u01 == 0 and u11 == 0:
        tot = pos2(vp0, vp1, vp2)
    else:
        if u00 != 0 or u01 != 0:
            v0, v1 = u01, -u00
        else:
            v0, v1 = u11, -u01
        qf = vp0 * v0 * v0 + 2 * vp1 * v0 * v1 + vp2 * v1 * v1
        tot = 1 + (1 if qf > 0 else 0)
    n = 1
    while True:
        c = p * (n + NG * (a - x0))
        g0 = n * (c + NG * (w * (x0 - ed) - h1)) - NG * NG * u00
        g1 = n * NG * (-w * 1 - b0) - NG * NG * u01
        g2 = n * (c + NG * (w * (x0 - ed) - h2)) - NG * NG * u11
        cnt = neg2(g0, g1, g2)
        if cnt == 0:
            break
        tot += cnt
        n += 1
    return tot


def single_max(k, d, j):
    best = 0
    for h in range(d + 2):
        c = charge_single(k, d, j, h)
        if c > best:
            best = c
    return best


def pair_max(k, d, j, e_pair):
    best = 0
    for b0 in (0, 1):
        for i in range(d + 1):
            for jj in range(i, d + 1):
                lo = max(0, i + jj - d)
                hi = min(i, jj)
                for l in range(lo, hi + 1):
                    c = charge_pair(k, d, j, b0, i, jj, l, e_pair)
                    if c > best:
                        best = c
    return best


# ---------------------------------------------------------------- facet-set geometries
def perm_mask(perm, mask, q):
    r = 0
    for a in range(q):
        if (mask >> a) & 1:
            r |= 1 << perm[a]
    return r


def all_perms(q):
    # lexicographic permutations of range(q)
    res = []

    def rec(pre, rest):
        if not rest:
            res.append(tuple(pre))
            return
        for x in rest:
            rec(pre + [x], [y for y in rest if y != x])

    rec([], list(range(q)))
    return res


def canon_key(q, pats):
    # pats: sorted list of (mask, count); canonical form under relabelling of the q facets
    best = None
    for perm in all_perms(q):
        items = sorted((perm_mask(perm, mk, q), c) for mk, c in pats)
        key = tuple(items)
        if best is None or key < best:
            best = key
    return best


def enum_geoms(q):
    """All ridge-connected systems of q distinct (d+1)-sets, as label-pattern counts.
    A label's mask = set of facets NOT containing it (T-complement picture): |T_a| = t for all a,
    facets a, b are ridge-adjacent iff |T_a & T_b| = t-1."""
    masks = list(range(1, (1 << q) - 1))
    found = {}
    for t in range(1, q):
        out = []

        def rec(i, counts, tcount):
            if i == len(masks):
                if all(x == t for x in tcount):
                    out.append([(mk, c) for mk, c in zip(masks, counts) if c])
                return
            mk = masks[i]
            maxc = t
            for a in range(q):
                if (mk >> a) & 1:
                    maxc = min(maxc, t - tcount[a])
            for c in range(maxc + 1):
                nt = list(tcount)
                for a in range(q):
                    if (mk >> a) & 1:
                        nt[a] += c
                rec(i + 1, counts + [c], nt)

        rec(0, [], [0] * q)
        for pats in out:
            labmask = []
            for mk, c in pats:
                labmask += [mk] * c
            Ts = [frozenset(i for i, mk in enumerate(labmask) if (mk >> a) & 1) for a in range(q)]
            if len(set(Ts)) < q:
                continue
            seen = [0]
            stack = [0]
            while stack:
                x = stack.pop()
                for y in range(q):
                    if y != x and y not in seen and len(Ts[x] & Ts[y]) == t - 1:
                        seen.append(y)
                        stack.append(y)
            if len(seen) < q:
                continue
            found[canon_key(q, pats)] = 1
    return sorted(found)


class Geo:
    def __init__(self, q, key, d):
        self.q = q
        self.d = d
        self.key = key
        lm = []
        for mk, c in key:
            lm += [mk] * c
        self.lm = lm
        t = 0
        for mk in lm:
            if mk & 1:
                t += 1
        self.n0 = d + 1 - len(lm) + t
        n0 = self.n0
        self.valid = n0 >= 0
        if not self.valid:
            return
        self.facets = []
        for a in range(q):
            self.facets.append(list(range(n0)) + [n0 + i for i, mk in enumerate(lm) if not ((mk >> a) & 1)])
        self.fs = [set(F) for F in self.facets]
        self.rho = [dict((l, i) for i, l in enumerate(F)) for F in self.facets]
        self.adj = []   # (a, b, alpha, beta)
        self.d2 = []    # (a, b, Da, Db)
        for a in range(q):
            for b in range(a + 1, q):
                Da = sorted(self.fs[a] - self.fs[b])
                Db = sorted(self.fs[b] - self.fs[a])
                if len(Da) == 1:
                    self.adj.append((a, b, Da[0], Db[0]))
                elif len(Da) == 2:
                    self.d2.append((a, b, Da, Db))
        self.eps = [(-1) ** (self.rho[a][al] + self.rho[b][be]) for (a, b, al, be) in self.adj]
        # selection-bit variables (a, z) for non-core labels z in facet a; classes by shared ridge
        self.vars = [(a, z) for a in range(q) for z in self.facets[a] if z >= n0]
        par = dict((v, v) for v in self.vars)

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        for (a, b, al, be) in self.adj:
            ra = find((a, al))
            rb = find((b, be))
            if ra != rb:
                if ra < rb:
                    par[rb] = ra
                else:
                    par[ra] = rb
        self.find = find
        self.classes = sorted(set(find(v) for v in self.vars))
        self.cidx = dict((c, i) for i, c in enumerate(self.classes))
        E = [[0] * q for _ in range(q)]
        for a in range(q):
            E[a][a] = d + 1
        for idx, (a, b, al, be) in enumerate(self.adj):
            E[a][b] = E[b][a] = self.eps[idx]
        self.E = E

    def nc_bits(self, bits, a):
        return sum(bits[self.cidx[self.find((a, z))]] for z in self.facets[a] if z >= self.n0)

    def evaluate(self, bits, m, m2):
        """Exact E, H, W.  bits: tuple over classes; m[a]: selected core labels of facet a;
        m2[idx]: selected core overlap for adjacency idx."""
        q = self.q
        d = self.d
        n0 = self.n0

        def s(a, z):
            return bits[self.cidx[self.find((a, z))]]

        h = [m[a] + self.nc_bits(bits, a) for a in range(q)]
        H = [[0] * q for _ in range(q)]
        W = [[0] * q for _ in range(q)]
        for a in range(q):
            H[a][a] = h[a]
            W[a][a] = h[a] * (d + 1 - h[a])
        for idx, (a, b, al, be) in enumerate(self.adj):
            e = self.eps[idx]
            bb = s(a, al)
            H[a][b] = H[b][a] = e * bb
            C = n0 * bb - bb * (m[a] + m[b]) + m2[idx]
            tot = e * C
            for y in sorted(self.fs[a] & self.fs[b]):
                if y < n0:
                    continue
                lo, hi = (al, y) if al < y else (y, al)
                ua = (-1) ** (self.rho[a][lo] + self.rho[a][hi]) * (s(a, hi) - s(a, lo))
                lo, hi = (be, y) if be < y else (y, be)
                ub = (-1) ** (self.rho[b][lo] + self.rho[b][hi]) * (s(b, hi) - s(b, lo))
                tot += ua * ub
            W[a][b] = W[b][a] = tot
        for (a, b, Da, Db) in self.d2:
            lo, hi = Da
            ua = (-1) ** (self.rho[a][lo] + self.rho[a][hi]) * (s(a, hi) - s(a, lo))
            lo, hi = Db
            ub = (-1) ** (self.rho[b][lo] + self.rho[b][hi]) * (s(b, hi) - s(b, lo))
            W[a][b] = W[b][a] = ua * ub
        return [r[:] for r in self.E], H, W


def tight_e(g):
    # smallest integer e with E <= e I
    e = g.d
    q = g.q
    while pos_count([[g.E[i][j] - (e if i == j else 0) for j in range(q)] for i in range(q)]) > 0:
        e += 1
    return e


# ---------------------------------------------------------------- explicit chain complex (independent check)
def sgn(i):
    return -1 if i & 1 else 1


def explicit_gram(facets, selected):
    """facets: sorted label lists; selected: set of tuples (sorted d-subsets) that are link facets."""
    q = len(facets)
    dF = []
    cC = []
    for F in facets:
        bd = {}
        cb = {}
        for i in range(len(F)):
            r = tuple(F[:i] + F[i + 1:])
            bd[r] = sgn(i)
            if r in selected:
                cb[r] = sgn(i)
        dF.append(bd)
        cC.append(cb)

    def gram_of(cols):
        return [[sum(cols[a].get(r, 0) * v for r, v in cols[b].items()) for b in range(q)] for a in range(q)]

    U = []
    for a in range(q):
        col = {}
        for L, cf in cC[a].items():
            for i in range(len(L)):
                r = tuple(L[:i] + L[i + 1:])
                col[r] = col.get(r, 0) + cf * sgn(i)
        U.append(col)
    return gram_of(dF), gram_of(cC), gram_of(U)


def explicit_selection(g, bits, coresel):
    sel = set()
    for a in range(g.q):
        F = g.facets[a]
        for z in F:
            if z < g.n0:
                on = coresel[a][z]
            else:
                on = bits[g.cidx[g.find((a, z))]]
            if on:
                sel.add(tuple(x for x in F if x != z))
    return sel


# ---------------------------------------------------------------- realizability of core overlap data
def realize(q, n0, m, adjpairs, m2):
    """Find class counts N_c >= 0 (c a subset of facets) with sum n0, per-facet totals m,
    and overlaps m2 on the given adjacent pairs.  Returns the list N or None."""
    cons = [(1 << a, m[a]) for a in range(q)]
    for idx, (a, b) in enumerate(adjpairs):
        cons.append(((1 << a) | (1 << b), m2[idx]))
    cons.append((0, n0))
    classes = sorted(range(1 << q), key=lambda c: -bin(c).count('1'))
    masks = [S for S, _ in cons]
    res = [0] * (1 << q)

    def rec(i, rem):
        if i == len(classes):
            for r in rem:
                if r != 0:
                    return False
            return True
        c = classes[i]
        rest = classes[i + 1:]
        idx = [t for t, S in enumerate(masks) if (c & S) == S]
        mx = min(rem[t] for t in idx)
        for v in range(mx, -1, -1):
            nr = list(rem)
            for t in idx:
                nr[t] -= v
            ok = True
            for t, S in enumerate(masks):
                if nr[t] < 0:
                    ok = False
                    break
                if nr[t] > 0:
                    any_ = False
                    for cc in rest:
                        if (cc & S) == S:
                            any_ = True
                            break
                    if not any_:
                        ok = False
                        break
            if ok:
                res[c] = v
                if rec(i + 1, nr):
                    return True
        res[c] = 0
        return False

    if rec(0, [v for _, v in cons]):
        return res
    return None


def core_selection_from_classes(q, n0, N):
    # label y gets the class vector; labels assigned to classes in increasing class order
    cs = [[0] * n0 for _ in range(q)]
    y = 0
    for c in range(1 << q):
        for _ in range(N[c]):
            for a in range(q):
                cs[a][y] = (c >> a) & 1
            y += 1
    return cs


# ---------------------------------------------------------------- branch and bound over core overlap data
def aut_class_perms(g):
    """Facet permutations preserving the label-pattern multiset, with the induced permutation
    of selection-bit classes.  Used to keep one bit assignment per orbit."""
    q = g.q
    n0 = g.n0
    for mk, c in g.key:
        if c != 1:
            raise ValueError("pattern multiplicity")
    masks = [mk for mk, c in g.key]
    mask2lab = dict((mk, n0 + i) for i, mk in enumerate(g.lm))
    out = []
    for perm in all_perms(q):
        ok = True
        for mk in masks:
            if perm_mask(perm, mk, q) not in mask2lab:
                ok = False
                break
        if not ok:
            continue
        mp = []
        for (a, z) in g.classes:
            p2 = perm_mask(perm, g.lm[z - n0], q)
            mp.append(g.cidx[g.find((perm[a], mask2lab[p2]))])
        out.append((perm, mp))
    return out


def sort_blocks(g, bv):
    """Facets exchangeable by a symmetry of the whole configuration (geometry and bit vector):
    transposition (a b) in the stabiliser.  Returns lists of facets, each to be sorted by m."""
    q = g.q
    stab = set()
    for perm, mp in aut_class_perms(g):
        img = [0] * len(bv)
        for i, v in enumerate(bv):
            img[mp[i]] = v
        if tuple(img) == tuple(bv):
            stab.add(perm)
    par = list(range(q))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    for a in range(q):
        for b in range(a + 1, q):
            t = list(range(q))
            t[a], t[b] = b, a
            if tuple(t) in stab:
                ra = find(a)
                rb = find(b)
                if ra != rb:
                    par[max(ra, rb)] = min(ra, rb)
    blocks = {}
    for a in range(q):
        blocks.setdefault(find(a), []).append(a)
    return [blocks[r] for r in sorted(blocks) if len(blocks[r]) > 1]


def bit_orbit_reps(g):
    cps = [mp for (perm, mp) in aut_class_perms(g)]
    nb = len(g.classes)
    reps = []
    for x in range(1 << nb):
        bv = tuple((x >> (nb - 1 - i)) & 1 for i in range(nb))
        keep = True
        for mp in cps:
            img = [0] * nb
            for i, v in enumerate(bv):
                img[mp[i]] = v
            if tuple(img) < bv:
                keep = False
                break
        if keep:
            reps.append(bv)
    return reps


def triangles(g):
    pairs = [(a, b) for (a, b, al, be) in g.adj]
    res = []
    for a in range(g.q):
        for b in range(a + 1, g.q):
            for c in range(b + 1, g.q):
                if (a, b) in pairs and (a, c) in pairs and (b, c) in pairs:
                    res.append((pairs.index((a, b)), pairs.index((a, c)), pairs.index((b, c)), a, b, c))
    return res


def tighten(g, m, m2, tris, sorted_pairs):
    n0 = g.n0
    for _ in range(3):
        ch = False
        for (a, b) in sorted_pairs:
            # m[a] >= m[b]
            if m[a][0] < m[b][0]:
                m[a][0] = m[b][0]
                ch = True
            if m[b][1] > m[a][1]:
                m[b][1] = m[a][1]
                ch = True
            if m[a][0] > m[a][1] or m[b][0] > m[b][1]:
                return False
        for idx, (a, b, al, be) in enumerate(g.adj):
            lo = max(m2[idx][0], 0, m[a][0] + m[b][0] - n0)
            hi = min(m2[idx][1], m[a][1], m[b][1])
            if lo > hi:
                return False
            if lo != m2[idx][0] or hi != m2[idx][1]:
                ch = True
            m2[idx] = [lo, hi]
        for (ix, iy, iz, a, b, c) in tris:
            X = m2[ix]
            Y = m2[iy]
            Z = m2[iz]
            for (P, Q, R, ma) in ((X, Y, Z, m[a]), (X, Z, Y, m[b]), (Y, Z, X, m[c])):
                nl = P[0] + Q[0] - ma[1]
                if nl > R[0]:
                    R[0] = nl
                    ch = True
                nh = R[1] + ma[1] - Q[0]
                if nh < P[1]:
                    P[1] = nh
                    ch = True
                nh = R[1] + ma[1] - P[0]
                if nh < Q[1]:
                    Q[1] = nh
                    ch = True
                if P[0] > P[1] or Q[0] > Q[1] or R[0] > R[1]:
                    return False
        if not ch:
            break
    return True


def noncore_pair_term(g, bits, a, b, al, be):
    def s(f, z):
        return bits[g.cidx[g.find((f, z))]]

    tot = 0
    for y in sorted(g.fs[a] & g.fs[b]):
        if y < g.n0:
            continue
        lo, hi = (al, y) if al < y else (y, al)
        ua = (-1) ** (g.rho[a][lo] + g.rho[a][hi]) * (s(a, hi) - s(a, lo))
        lo, hi = (be, y) if be < y else (y, be)
        ub = (-1) ** (g.rho[b][lo] + g.rho[b][hi]) * (s(b, hi) - s(b, lo))
        tot += ua * ub
    return tot


def box_matrices(g, bits, m, m2, slack):
    """Loewner upper bounds (H_ub, W_ub) valid for every core datum inside the box."""
    q = g.q
    d = g.d
    n0 = g.n0

    def s(f, z):
        return bits[g.cidx[g.find((f, z))]]

    nc = [g.nc_bits(bits, a) for a in range(q)]
    H = [[0] * q for _ in range(q)]
    W = [[0] * q for _ in range(q)]
    half = (d + 1) // 2
    for a in range(q):
        hlo = m[a][0] + nc[a]
        hhi = m[a][1] + nc[a]
        H[a][a] = hhi
        cands = [hlo, hhi]
        for x in (half, d + 1 - half):
            if hlo <= x <= hhi:
                cands.append(x)
        W[a][a] = max(h * (d + 1 - h) for h in cands)
    rad = [0] * q
    for idx, (a, b, al, be) in enumerate(g.adj):
        ee = g.eps[idx]
        bb = s(a, al)
        H[a][b] = H[b][a] = ee * bb
        lo2, hi2 = m2[idx]
        if bb:
            clo = lo2 - (m[a][1] + m[b][1]) + n0
            chi = hi2 - (m[a][0] + m[b][0]) + n0
        else:
            clo, chi = lo2, hi2
        nonc = noncore_pair_term(g, bits, a, b, al, be)
        if ee > 0:
            wlo, whi = clo + nonc, chi + nonc
        else:
            wlo, whi = -chi + nonc, -clo + nonc
        c = (wlo + whi) // 2
        r = max(whi - c, c - wlo)
        W[a][b] = W[b][a] = c
        rad[a] += r
        rad[b] += r
    for (a, b, Da, Db) in g.d2:
        lo, hi = Da
        ua = (-1) ** (g.rho[a][lo] + g.rho[a][hi]) * (s(a, hi) - s(a, lo))
        lo, hi = Db
        ub = (-1) ** (g.rho[b][lo] + g.rho[b][hi]) * (s(b, hi) - s(b, lo))
        W[a][b] = W[b][a] = ua * ub
    if slack:
        for a in range(q):
            W[a][a] += rad[a]
    return H, W


class Counter:
    nodes = 0


MW = 100


def core_bb(g, bits, e, budgets, tris, k=5, slack=True, symbreak=True):
    """Depth-first search over boxes of core data.  Returns None if every realizable datum has
    charge <= budget on every slope, else (m, m2, N, [(j, charge)]) for the first violating datum."""
    q = g.q
    n0 = g.n0
    d = g.d
    na = len(g.adj)
    adjpairs = [(a, b) for (a, b, al, be) in g.adj]
    sorted_pairs = []
    if symbreak:
        for blk in sort_blocks(g, bits):
            for i in range(len(blk) - 1):
                sorted_pairs.append((blk[i], blk[i + 1]))

    def rec(m, m2, active):
        Counter.nodes += 1
        if not tighten(g, m, m2, tris, sorted_pairs):
            return None
        Hb, Wb = box_matrices(g, bits, m, m2, slack)
        E = g.E
        over = []
        for j in active:
            c = charge(k, d, j, e, E, Hb, Wb)
            if c > budgets[j]:
                over.append((j, c))
        if not over:
            return None
        act = [j for j, c in over]
        best = None
        for a in range(q):
            key = (MW * (m[a][1] - m[a][0]), 0, a)
            if best is None or key > best:
                best = key
        for idx in range(na):
            key = (m2[idx][1] - m2[idx][0], 1, idx)
            if best is None or key > best:
                best = key
        if best[0] == 0:
            mm = [m[a][0] for a in range(q)]
            mm2 = [m2[i][0] for i in range(na)]
            N = realize(q, n0, mm, adjpairs, mm2)
            if N is not None:
                return (mm, mm2, N, over)
            return None
        typ = best[1]
        idx = best[2]
        lo, hi = m[idx] if typ == 0 else m2[idx]
        mid = (lo + hi) // 2
        for (l, h) in ((mid + 1, hi), (lo, mid)):
            cm = [list(x) for x in m]
            cm2 = [list(x) for x in m2]
            if typ == 0:
                cm[idx] = [l, h]
            else:
                cm2[idx] = [l, h]
            r = rec(cm, cm2, act)
            if r is not None:
                return r
        return None

    m = [[0, n0] for _ in range(q)]
    m2 = [[0, n0] for _ in range(na)]
    return rec(m, m2, [4, 3, 2, 1, 0])


def run_component(q, d, key, e_mode, budgets, k=5, slack=True):
    g = Geo(q, key, d)
    if not g.valid:
        return None
    e = tight_e(g) if e_mode == 0 else d + q
    tris = triangles(g)
    reps = bit_orbit_reps(g)
    n_before = Counter.nodes
    wit = None
    for bv in reps:
        r = core_bb(g, bv, e, budgets, tris, k, slack)
        if r is not None:
            wit = (bv, r)
            break
    return g, e, len(reps), wit, Counter.nodes - n_before


# ---------------------------------------------------------------- deterministic generator (no random module)
class Lcg:
    def __init__(self, seed):
        self.x = seed

    def next(self, n):
        self.x = (self.x * 1103515245 + 12345) % 2147483648
        return (self.x // 65536) % n


# ---------------------------------------------------------------- driver pieces
def single_selection(d, h):
    F = list(range(d + 1))
    return [F], set(tuple(x for x in F if x != z) for z in range(h))


def pair_selection(d, b0, i, jj, l):
    # R = labels 0..d-1, alpha = d, beta = d+1; side masks of sizes i, jj overlapping in l
    R = list(range(d))
    F1 = R + [d]
    F2 = R + [d + 1]
    s1 = [1 if x < i else 0 for x in R]
    s2 = [1 if (x < l or (i <= x < i + jj - l)) else 0 for x in R]
    sel = set()
    if b0:
        sel.add(tuple(R))
    for x in R:
        if s1[x]:
            sel.add(tuple(y for y in F1 if y != x))
        if s2[x]:
            sel.add(tuple(y for y in F2 if y != x))
    return [F1, F2], sel


def check_engine_vs_closed_forms(out, k, dlist):
    ok = True
    for d in dlist:
        nbad = 0
        ncase = 0
        for j in range(5):
            for h in range(d + 2):
                fac, sel = single_selection(d, h)
                E, H, W = explicit_gram(fac, sel)
                ncase += 1
                if charge(k, d, j, d + 1, E, H, W) != charge_single(k, d, j, h):
                    nbad += 1
        for j in range(5):
            for b0 in (0, 1):
                for i in range(d + 1):
                    for jj in range(i, d + 1):
                        lo = max(0, i + jj - d)
                        hi = min(i, jj)
                        for l in range(lo, hi + 1):
                            if (i + jj + l + b0 + j + d) % 7 != 0:
                                continue
                            fac, sel = pair_selection(d, b0, i, jj, l)
                            E, H, W = explicit_gram(fac, sel)
                            ncase += 1
                            if charge(k, d, j, d + 2, E, H, W) != charge_pair(k, d, j, b0, i, jj, l, d + 2):
                                nbad += 1
        out.append("engine vs closed forms k=%d d=%d cases %d mismatches %d" % (k, d, ncase, nbad))
        ok = ok and nbad == 0
    return ok


def check_compact_vs_explicit(out, mutate):
    ok = True
    for q in (2, 3, 4):
        keys = enum_geoms(q)
        for d in (6, 7):
            nbad = 0
            ncase = 0
            for gi, key in enumerate(keys):
                g = Geo(q, key, d)
                if not g.valid:
                    continue
                rng = Lcg(1000 * q + 10 * d + gi)
                for trial in range(6):
                    bits = tuple(rng.next(2) for _ in g.classes)
                    cs = [[rng.next(2) for _ in range(g.n0)] for _ in range(q)]
                    m = [sum(cs[a]) for a in range(q)]
                    m2 = [sum(x * y for x, y in zip(cs[a], cs[b])) for (a, b, al, be) in g.adj]
                    E1, H1, W1 = g.evaluate(bits, m, m2)
                    if mutate and len(g.adj) > 0:
                        H1[g.adj[0][0]][g.adj[0][1]] = -H1[g.adj[0][0]][g.adj[0][1]] - 1
                    sel = explicit_selection(g, bits, cs)
                    E0, H0, W0 = explicit_gram(g.facets, sel)
                    ncase += 1
                    if (E0, H0, W0) != (E1, H1, W1):
                        nbad += 1
            out.append("compact vs explicit chain q=%d d=%d geometries %d cases %d mismatches %d" % (q, d, len(keys), ncase, nbad))
            ok = ok and nbad == 0
    return ok


def fmt_list(xs):
    return " ".join(str(x) for x in xs)



def compositions(total, parts):
    if parts == 1:
        return [(total,)]
    res = []
    for i in range(total + 1):
        for rest in compositions(total - i, parts - 1):
            res.append((i,) + rest)
    return res


def brute_max(g, e, k=5):
    """Exact maximum charge per slope over every bit assignment and every core selection pattern."""
    q = g.q
    best = [0] * 5
    seen = set()
    nb = len(g.classes)
    comps = compositions(g.n0, 1 << q)
    for x in range(1 << nb):
        bits = tuple((x >> (nb - 1 - i)) & 1 for i in range(nb))
        for comp in comps:
            m = [sum(comp[c] for c in range(1 << q) if (c >> a) & 1) for a in range(q)]
            m2 = [sum(comp[c] for c in range(1 << q) if (c >> a) & 1 and (c >> b) & 1) for (a, b, al, be) in g.adj]
            key = (bits, tuple(m), tuple(m2))
            if key in seen:
                continue
            seen.add(key)
            E, H, W = g.evaluate(bits, m, m2)
            for j in range(5):
                c = charge(k, g.d, j, e, E, H, W)
                if c > best[j]:
                    best[j] = c
    return best


def check_bb_vs_brute(out):
    ok = True
    big = 10 ** 9
    for (q, d) in ((3, 5), (3, 6), (4, 4)):
        keys = enum_geoms(q)
        for gi, key in enumerate(keys):
            g = Geo(q, key, d)
            if not g.valid or len(g.classes) > 6 or g.n0 > 6:
                continue
            e = tight_e(g)
            mx = brute_max(g, e)
            tris = triangles(g)
            reps = bit_orbit_reps(g)
            good = True
            for j in range(5):
                bud = [big] * 5
                bud[j] = mx[j]
                for bv in reps:
                    if core_bb(g, bv, e, bud, tris) is not None:
                        good = False
                bud[j] = mx[j] - 1
                wit = None
                for bv in reps:
                    wit = core_bb(g, bv, e, bud, tris)
                    if wit is not None:
                        break
                if wit is None or dict(wit[3])[j] != mx[j]:
                    good = False
            ok = ok and good
            out.append("brute force vs branch and bound q=%d d=%d geom %d n0=%d max %s %s" % (
                q, d, gi, g.n0, fmt_list(mx), "AGREE" if good else "DISAGREE"))
    return ok


def component_block(out, q, d, budgets, tag, e_mode, stop_on_fail=True):
    keys = enum_geoms(q)
    allpass = True
    ok_internal = True
    for gi in range(len(keys) - 1, -1, -1):
        key = keys[gi]
        r = run_component(q, d, key, e_mode, budgets)
        if r is None:
            out.append("%s d=%d geom %d skipped (n0<0)" % (tag, d, gi))
            continue
        g, e, nreps, wit, nodes = r
        head = "%s d=%d geom %d n0=%d adj=%d e=d+%d bitreps=%d nodes=%d" % (
            tag, d, gi, g.n0, len(g.adj), e - d, nreps, nodes)
        if wit is None:
            out.append(head + " PASS")
            continue
        allpass = False
        bv, (mm, mm2, N, over) = wit
        cs = core_selection_from_classes(q, g.n0, N)
        sel = explicit_selection(g, bv, cs)
        E0, H0, W0 = explicit_gram(g.facets, sel)
        conf = True
        for (j, c) in over:
            if charge(5, d, j, e, E0, H0, W0) != c:
                conf = False
        ok_internal = ok_internal and conf
        out.append(head + " FAIL")
        out.append("  witness bits %s m %s overlaps %s" % (fmt_list(bv), fmt_list(mm), fmt_list(mm2)))
        out.append("  witness slopes " + " ".join("j%d:%d>%d" % (j, c, budgets[j]) for (j, c) in over)
                   + " explicit-chain %s" % ("CONFIRMED" if conf else "MISMATCH"))
        if stop_on_fail:
            break
    return allpass, ok_internal


def family(out, e_mode, pre, S, A, B, dmax4):
    """Component searches for q = 3 and q = 4.  Returns (internal-ok, ex3, ex4)."""
    ok = True
    ex3 = {}
    ex4 = {}
    elabel = "e = tight integer bound on E" if e_mode == 0 else "e = d+q uniform"
    out.append("q=3 components: connected triples, budget q=3, %s" % elabel)
    for d in range(6, 14):
        allp, oki = component_block(out, 3, d, B[3], pre + "q3", e_mode)
        ok = ok and oki
        prod = all(A[d][j] + S[d][j] <= B[3][j] and 3 * S[d][j] <= B[3][j] for j in range(5))
        ex3[d] = allp and prod
        out.append("%sq3 d=%d triples %s products %s => q=3 %s" % (
            pre, d, "PASS" if allp else "FAIL", "PASS" if prod else "FAIL", "EXCLUDED" if ex3[d] else "NOT EXCLUDED"))
    out.append("q=4 components: connected quadruples (budget q=4) and triples with a singleton (budget q=4 minus singleton), %s" % elabel)
    for d in range(6, dmax4 + 1):
        if d > 6 and not ex4.get(d - 1, False):
            break
        allq, oki1 = component_block(out, 4, d, B[4], pre + "q4", e_mode)
        th = [B[4][j] - S[d][j] for j in range(5)]
        out.append("%sq4 d=%d triple+singleton budgets %s" % (pre, d, fmt_list(th)))
        allt, oki2 = component_block(out, 3, d, th, pre + "q4t", e_mode)
        ok = ok and oki1 and oki2
        prod = all(2 * A[d][j] <= B[4][j] and A[d][j] + 2 * S[d][j] <= B[4][j] and 4 * S[d][j] <= B[4][j]
                   for j in range(5))
        ex4[d] = allq and allt and prod
        out.append("%sq4 d=%d quadruples %s triple+single %s products %s => q=4 %s" % (
            pre, d, "PASS" if allq else "FAIL", "PASS" if allt else "FAIL", "PASS" if prod else "FAIL",
            "EXCLUDED" if ex4[d] else "NOT EXCLUDED"))
    return ok, ex3, ex4


def last_ok(ex):
    r = 5
    while ex.get(r + 1, False):
        r += 1
    return r


def main():
    mutate = "--mutate" in sys.argv[1:]
    e_pair = (lambda d: d + 1) if mutate else (lambda d: d + 2)
    out = []
    ok = True
    out.append("rank-5 vertex omission verifier for q = 3, 4 exterior facets, charges in 1/256 units")
    out.append("control k=4 (receipt comparison, singleton and adjacent pair)")
    for d in sorted(K4_RECEIPT):
        s = tuple(single_max(4, d, j) for j in range(4))
        a = tuple(pair_max(4, d, j, e_pair(d)) for j in range(4))
        good = (s, a) == K4_RECEIPT[d]
        ok = ok and good
        out.append("k4 d=%d single %s adjacent %s %s" % (d, fmt_list(s), fmt_list(a), "MATCH" if good else "MISMATCH"))
    out.append("geometry census (ridge-connected facet systems up to relabelling)")
    for q in (2, 3, 4):
        out.append("q=%d connected geometries %d" % (q, len(enum_geoms(q))))
    out.append("engine cross-checks")
    ok = check_engine_vs_closed_forms(out, 5, (6, 7)) and ok
    ok = check_compact_vs_explicit(out, mutate) and ok
    if mutate:
        out.append("mutation run: component search skipped")
        sys.stdout.write("\n".join(out) + "\n")
        return 0 if ok else 1
    ok = check_bb_vs_brute(out) and ok
    S = {}
    A = {}
    for d in range(6, 14):
        S[d] = [single_max(5, d, j) for j in range(5)]
        A[d] = [pair_max(5, d, j, e_pair(d)) for j in range(5)]
        out.append("k5 d=%d single %s adjacent %s" % (d, fmt_list(S[d]), fmt_list(A[d])))
    B = {}
    for q in (1, 2, 3, 4):
        B[q] = [(q + tri(5 - j)) * NG for j in range(5)]
        out.append("budget q=%d %s" % (q, fmt_list(B[q])))
    ex = {1: {}, 2: {}}
    for d in range(6, 14):
        ex[1][d] = all(S[d][j] <= B[1][j] for j in range(5))
        ex[2][d] = all(A[d][j] <= B[2][j] and 2 * S[d][j] <= B[2][j] for j in range(5))
    oki, ex[3], ex[4] = family(out, 0, "", S, A, B, 13)
    ok = ok and oki
    rng_ = {}
    for q in (1, 2, 3, 4):
        rng_[q] = last_ok(ex[q])
        out.append("q%d excluded for 6<=d<=%d%s" % (q, rng_[q], " (scan stops at 13)" if q <= 2 else ""))
    r4 = min(rng_[1], rng_[2], rng_[3])
    r5 = min(r4, rng_[4])
    out.append("every vertex misses >=4 facets (q<=3 excluded) for 6<=d<=%d" % r4)
    out.append("every vertex misses >=5 facets (q<=4 excluded) for 6<=d<=%d" % r5)
    out.append("sensitivity: cruder uniform bound e = d+q on every component")
    oku, ux3, ux4 = family(out, 1, "u", S, A, B, rng_[4] + 1)
    ok = ok and oku
    ru3 = last_ok(ux3)
    ru4 = last_ok(ux4)
    out.append("uniform e: q3 excluded for 6<=d<=%d, q4 excluded for 6<=d<=%d" % (ru3, ru4))
    claim = (rng_[1] == 13 and rng_[2] == 13 and rng_[3] == EXPECT_R3 and rng_[4] == EXPECT_R4
             and ru3 == EXPECT_U3 and ru4 == EXPECT_U4)
    ok = ok and claim
    out.append("claim q3:6..%d q4:6..%d uniform-e q3:6..%d q4:6..%d %s" % (
        EXPECT_R3, EXPECT_R4, EXPECT_U3, EXPECT_U4, "HOLDS" if claim else "BROKEN"))
    sys.stdout.write("\n".join(out) + "\n")
    return 0 if ok else 1


EXPECT_R3 = 12
EXPECT_R4 = 10
EXPECT_U3 = 12
EXPECT_U4 = 10

if __name__ == "__main__":
    sys.exit(main())
