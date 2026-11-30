"""Angular comparison localized to the exterior shadow."""
from functools import lru_cache
import books as B

@lru_cache(maxsize=131072)
def gain(x,y,N,A):
    d=min(x,A*x//(N+x))
    return x-d+B.kernel(d,y,A)

def pays(L,E,N):
    scale=B.GRID
    n=N*scale
    top=max(e[0] for e in E)
    for h in (16,24,12,32,8,48,6,64,4):
        A=max(n+h*scale,top)
        if all(sum(gain(l[B.K-1-i],e[i],n,A) for i in range(B.K))
               <=l[-1]+e[-1]+B.GOAL*(scale//B.UNIT) for l in L for e in E):
            return True
    return False
