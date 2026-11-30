"""Checked integer batches for the signed Young comparison."""
from functools import lru_cache
import numpy as np

@lru_cache(maxsize=512)
def matrix(points):
    return np.asarray(points,dtype=np.int64)

def signed(L,E,cost,allowance):
    k = len(L[0])-1
    level = max(max(v[0] for v in L),max(v[0] for v in E))
    budget = max(v[k] for v in L)+max(v[k] for v in E)+allowance
    # Python integers check all upper bounds before the int64 operations.
    # Negative slack is rejected before forming the squared numerator.
    if max(2*budget+k*level, k*level, cost) >= 1<<62 or max(
            (2*budget+k*level)**2, k*(cost+k*level**2)) >= 1<<63:
        raise OverflowError("signed Young certificate outside int64 bounds")
    lmat,emat = matrix(L),matrix(E)
    step=max(1,32768//len(E))
    e=emat[None,:,:k]
    for block in range(0,len(L),step):
        rows=lmat[block:block+step]
        l=rows[:,None,k-1::-1]
        slack=(rows[:,k,None]+emat[None,:,k]+allowance)-np.maximum(l,e).sum(axis=2)
        if np.any(slack<0):
            return False
        gaps=np.sort(np.abs(l-e),axis=2)
        numerator=2*slack
        square=cost
        remaining=np.ones(slack.shape,dtype=bool)
        for i in range(k):
            g=gaps[:,:,i]
            numerator=numerator+g
            square=square+g*g
            stop=remaining if i+1==k else remaining & (numerator<=(i+1)*gaps[:,:,i+1])
            if np.any(stop & (numerator*numerator<(i+1)*square)):
                return False
            remaining=remaining & ~stop
            if not np.any(remaining):
                break
    return True
