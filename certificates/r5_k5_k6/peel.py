"""Border the marked book after paying its contrasts against the residual spectra."""
from functools import cache
import books as B

@cache
def residual(a,t,p,c,star):
    m=a+t
    if not m:return (0,)*(B.K+1)
    deg=min(star,max(p,c+1))
    bounds=[0]+[min(6*m*B.UNIT,m*B.UNIT+B.scaled(6,j)) for j in range(1,B.K+1)]
    for j in range(1,B.K+1):
        bounds[j]=min(bounds[j],max(B.raw(6,m,v,v,star)[j]
                        for v in range(max(1,p,c),deg+1)))
    return tuple(bounds)

@cache
def cut(lo,hi,h,r):
    """Rank bounds for a piece of each size and a cross block of rank <= r."""
    if h==0:return True
    k=B.K
    target=(lo+hi)*B.UNIT+B.GOAL
    def limit(n,j):
        if not j:return 0
        return min(6*n*B.UNIT,n*B.UNIT+B.scaled(6,j))
    slack=[target-limit(lo,j)-limit(hi,k-j) for j in range(k+1)]
    if min(slack)>=0 and min(slack)**2>=min(r,k)*h*B.UNIT**2:
        return True
    # Sector transition, SVD cancellation and the number of available moves.
    old,cur=1,slack[0]
    for j in range(k):
        if cur<=0:return False
        old,cur=cur,slack[j+1]*cur-old*min(r,j+1,k-j)*h*B.UNIT**2
    return cur>=0

@cache
def max_active(s,t,b,c,i,j):
    """Upper bound surviving layer cuts. The book consists of all P pages."""
    a=s-b
    for u4 in range(min(a+t,5*a//4),-1,-1):
        left=a+t-u4
        cap=5*a-4*u4
        for u3 in range(min(left,cap//3)+1):
            for u2 in range(min(left-u3,(cap-3*u3)//2)+1):
                for u1 in range(min(left-u3-u2,cap-3*u3-2*u2)+1):
                    levels=(left-u3-u2-u1,u1,u2,u3,u4,b)
                    if any(levels[z]==0 and sum(levels[:z]) for z in range(1,5)):
                        continue
                    if levels[0]>t or levels[i]+levels[i+1]<c or (j and not levels[i+1]):
                        continue
                    if not any(cut(sum(levels[:z+1]),sum(levels[z+1:]),
                                   levels[z]*min(levels[z+1],(6-z)*(5-z)),
                                   min(levels[z:z+2])) for z in range(4) if levels[z]):
                        return u4
    return -1

@cache
def layered(s,t,b,c,i,j,p):
    a=s-b
    r=residual(a,t,p,c,s)
    U=B.UNIT
    q=max_active(s,t,b,c,i,j)
    for singles in range(q+1):
        corr=B.ceildiv((2*q-singles)*U*U,B.DELTA-5*U)
        x=(s+t)*U+B.GOAL-r[B.K]-corr
        y=(s+t)*U+B.GOAL-(b+5)*U-r[B.K-1]-corr
        if min(x,y)<0 or b*x*y<singles*U*U:return False
    return True
