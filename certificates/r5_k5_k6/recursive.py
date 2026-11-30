"""Certified prefixes for bounded-size subfamilies with a common degree cap."""
from functools import cache
import books as B
from head import contrast_prefix, bordered_head

@cache
def caps(m,degree,maximum):
    if not m:return (0,)*(B.K+1)
    b=min(m,degree,maximum)
    old=caps(m,degree,b-1) if b>1 else (0,)*(B.K+1)
    current=book(m,degree,b)
    return (0,)+tuple(min(m*B.UNIT+B.local(6,j,m),max(old[j],current[j]))
                      for j in range(1,B.K+1))

@cache
def book(m,degree,b):
    U=B.UNIT
    d=m-b
    base=B.raw(6,m,b,b,degree)
    if not d or b==1:return base
    R=caps(d,degree,b)
    q=min(d,5*(degree-b)//4)
    hits=min(2*q,5*b*(b-1))
    out=list(base)
    out[1]=min(out[1],bordered_head(5,b,q,R[1]))
    comp=[0]+[contrast_prefix(5,j,R,hits*U**2) for j in range(1,B.K+1)]
    for j in range(2,B.K+1):
        out[j]=min(out[j],B.border(comp[j],(b+5)*U+comp[j-1],B.ceildiv(q*U**2,b)))
        # Compare with each possible single-hit count; the trace correction
        # is affine and the scalar border is concave in its squared entry.
        def paid(x):
            gap=x-out[j-1]-5*U
            if gap<=0:return False
            for single in range(q+1):
                paid_trace=min(hits,2*q-single)*b-single
                a=(x-R[j])*b*gap-paid_trace*U**2
                h=(x-(b+5)*U-R[j-1])*b*gap-paid_trace*U**2
                if min(a,h)<0 or a*h<single*b*gap*gap*U**2:return False
            return True
        if paid(out[j]):
            lo,hi=out[j-1]+5*U-1,out[j]
            while hi-lo>1:
                mid=(lo+hi)//2
                if paid(mid):hi=mid
                else:lo=mid
            out[j]=hi
    return tuple(out)
