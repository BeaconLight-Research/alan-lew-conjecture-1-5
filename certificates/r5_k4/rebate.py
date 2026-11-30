"""Signed pencil with part of the missing-boundary penalty retained."""
from functools import lru_cache
import books as B

@lru_cache(maxsize=16384)
def prices(points, shift):
    return tuple(tuple(x+shift for x in p[:B.K])+(p[-1],) for p in points)

def pays(link, exterior, energy, order):
    if energy<0:
        return False
    from grid import signed
    allowance=(B.GOAL-B.K*B.UNIT)*(B.GRID//B.UNIT)
    for discount in (2,1,3,4,5,6,8):
        shift=B.ceildiv(order*discount**2*B.GRID,256)
        squared=B.ceildiv(4*energy*B.GRID**2*B.UNIT*(16-discount)**2,B.DELTA*256)
        if signed(prices(link,shift),exterior,squared,allowance):
            return True
    return False
