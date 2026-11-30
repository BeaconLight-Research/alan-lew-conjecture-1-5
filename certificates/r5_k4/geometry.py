"""Component support and spectral comparisons for two marked spines."""
from functools import cache
import books as B


@cache
def ordinary(star, exterior, overlap, bridge, saturated):
    """Maximum ordinary labels contributed by the remaining components."""
    if star + exterior == 0:
        return 0 if bridge or overlap >= 3 else -1000
    best = -1000
    for x in range(star + 1):
        for y in range(exterior + 1):
            size = x + y
            if not size:
                continue
            for mark in (1, 2, 3):  # touches first, second, or both
                if size-1+(4 if mark==3 else 2) < B.MIN_DEG:
                    continue
                common = 0 if saturated else overlap
                need = 8 - common if mark == 3 else 4
                if mark == 2 and x:
                    need += 1  # the apex is outside the exterior spine
                if need <= size + 5:
                    best = max(best, size + 5 - need + ordinary(
                        star - x, exterior - y, overlap, bridge or mark == 3, saturated))
    return best


@cache
def direct(link, outside, hits, m):
    for l in link:
        for e in outside:
            slots = [(x + B.GRID, y) for x, y in zip(reversed(l[:B.K]), e[:B.K])]
            slack = (m * B.UNIT + B.GOAL) * (B.GRID // B.UNIT) - sum(max(x, y) for x, y in slots)
            if slack < 0:
                return False
            gaps = sorted(abs(x - y) for x, y in slots)
            num, squares = 2 * slack, 4 * hits * B.GRID**2
            for j, g in enumerate(gaps, 1):
                num += g
                squares += g*g
                if j == B.K or num <= j * gaps[j]:
                    if num*num < j*squares:
                        return False
                    break
    return True


def branch(s, t, b, c, i, p, q, extra):
    a, e = s - b, t - c
    cover = c + extra
    spare = s - b - cover
    if extra and (a == 0 or i == 4) or i and spare < 0:
        return 'degree'
    u = a + e - extra
    if i >= 2 and spare == 0 and u:
        return 'disconnected'
    # At most one exceptional column hits the two books on four shared vertices.
    if i == 4 and spare <= 1 and u >= 2:
        return 'rank-one cut'
    n = s+t+5 if B.FACET_FIRST else min(s + t + 4, 10 - i + (min(b, cover) if i == 4 else 0) +
            ordinary(a-extra, e, i, False, i > 0 and spare == 0))
    if i == 4 and not B.FACET_FIRST:
        # A component contributing more ordinary labels than facets spends
        # at least four incidences on the common spine vertices (report).
        n = min(n, 6 + min(b, cover) + u + min(u, spare))
    if n < max(B.ORDER_LOW, ((s+t)*B.UNIT+B.GOAL)//(B.K*B.UNIT) + 1, b+5, cover+5):
        return 'support'
    central = 0 if i < 3 else 2 if i == 3 else min(2*c, b+c)
    other = a + ((c-1) if extra else 0)
    if i == 4:
        other = min(other, 4 * spare // 3)
    hits = min(6*t, 2*min(a,t)+a*c,
               central+other+min(6*e, 2*e+a*min(c,e)))
    link = B.profile(5, s, b, second=p)
    outside = B.profile(6, t, c, second=q)
    if B.ORDER_HIGH:n=min(n,B.ORDER_HIGH)
    if B.angular(link, outside, n-1):
        return 'angular'
    v, r = divmod(min(hits, 3*t), t)
    if B.signed(link, outside, t*v*(6-v)+r*(5-2*v)):
        return 'signed'
    if direct(link, outside, hits, s+t):
        return 'direct'
    from double_peel import pays
    return 'exterior peel' if pays(s,t,b,c,i,p,q,extra) else 'unpaid'


def sizes(n, b):
    return range(1, min(b, n-b)+1) if n>b else (0,)
