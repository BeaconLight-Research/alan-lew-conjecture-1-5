"""Refine a terminal label by finite bands and a final unbounded band."""
from collections import Counter
import books as B

def bands(count):
    if count<B.CUT:
        return [(count,count)]
    cuts=[72,88,104,128,160,192,224,256,320]
    return list(zip(cuts,[x-1 for x in cuts[1:]]+[0]))

def rectangle(a,A,b,D,refine,diagnose):
    N=8*A+3 if A else 0
    if A and D:N=min(N,A+D+3)
    if A and b>=8*A:return True
    if B.check(a,b,a>=72,b>=72,Counter(),refine,A,N,D):return True
    if A>a and (not D or A-a>=D-b):
        mid=(a+A)//2
        return rectangle(a,mid,b,D,refine,diagnose) and rectangle(mid+1,A,b,D,refine,diagnose)
    if D>b:
        mid=(b+D)//2
        return rectangle(a,A,b,mid,refine,diagnose) and rectangle(a,A,mid+1,D,refine,diagnose)
    if A>a:
        mid=(a+A)//2
        return rectangle(a,mid,b,D,refine,diagnose) and rectangle(mid+1,A,b,D,refine,diagnose)
    # A finite singleton can use its exact spectrum envelope.
    if (A==a and 72<=a<=144) or (D==b and 72<=b<=144):
        if B.check(a,b,a>=72 and (not A or a>144),b>=72 and (not D or b>144),Counter(),refine,A,N,D):
            return True
    if diagnose:print('open rectangle',a,A,b,D,flush=True)
    return False

def pays(s,t,refine,diagnose=False):
    return all(rectangle(a,A,b,D,refine,diagnose) for a,A in bands(s) for b,D in bands(t))

def finite_orders(s,t,refine):
    old_lo,old_hi=B.ORDER_LOW,B.ORDER_HIGH
    m=s+t
    low=max(old_lo,B.ceildiv(6*m,s),(m+B.GOAL//B.UNIT)//B.K+1)
    def cover(lo,hi):
        if lo>hi:return True
        B.ORDER_LOW,B.ORDER_HIGH=lo,hi
        if B.check(s,t,False,False,Counter(),refine):return True
        if lo==hi:return False
        mid=(lo+hi)//2
        return cover(lo,mid) and cover(mid+1,hi)
    try:
        return cover(low,m+4)
    finally:
        B.ORDER_LOW,B.ORDER_HIGH=old_lo,old_hi
