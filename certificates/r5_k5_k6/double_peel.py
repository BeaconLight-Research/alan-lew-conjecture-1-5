"""Peel a full exterior book, or two noninteracting books, above the failure threshold."""
from functools import cache
import books as B
from recursive import caps

def border_row(row,b,active):
    U=B.UNIT
    cost=B.ceildiv(active*U**2,b)
    return (0,)+tuple(B.border(row[j],(5+b)*U+row[j-1],cost)
                      for j in range(1,B.K+1))

@cache
def pays(s,t,b,c,i,p,q,j):
    if s+t>70:
        return False
    U=B.UNIT
    target=(s+t)*U+B.GOAL
    # At overlap four it is unknown whether the union page is in the first
    # book. Each possible length of the full exterior book must pay.
    for extra in ((0,1) if i==4 else (j,)):
        length=c+extra
        if length>s:continue
        outsiders=s+t-length
        active=min(outsiders,5*(s-length)//4)
        if i<=2:
            active=min(active,outsiders-b)
        rem=caps(outsiders,s,max(b,q+1))
        def single_ok():
            for ell in range(active+1):
                energy=(2*active-ell)*length-ell
                gap=B.DELTA-5*U
                trace=B.ceildiv(energy*U**2,length*gap)
                if B.border(rem[B.K],(length+5)*U+rem[B.K-1],B.ceildiv(ell*U**2,length))+trace>target:
                    return False
            return True
        if single_ok():continue
        if i>2:return False
        u=outsiders-b
        rem=caps(u,s,max(1,p,q+1))
        h1=min(u,5*(s-b)//4)
        h2=min(u,active)
        distinct=min(u,h1+h2) if i<=1 else h1+h2
        for ell1 in range(h1+1):
            for ell2 in range(min(h2,distinct-ell1)+1):
                correction=B.ceildiv(((2*distinct-ell1-ell2)*b*length-ell1*length-ell2*b)*U**2,
                                     b*length*(B.DELTA-5*U))
                heads=border_row(rem,b,ell1)
                final=B.border(heads[B.K],(length+5)*U+heads[B.K-1],B.ceildiv(ell2*U**2,length))
                if final+correction>target:return False
    return True
