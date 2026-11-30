"""Upper bounds after projecting a book onto its mean and its contrasts."""
from functools import cache
from math import isqrt

U = 64

def ceildiv(x,y):
    return -(-x//y)

def border(x,y,cost):
    rad=(x-y)**2+4*cost
    lower=isqrt(rad)
    return ceildiv(x+y+lower+(lower*lower!=rad),2)

@cache
def head_cap(width,count,maximum):
    if not count:
        return 0
    return max(head(width,count,b,b) for b in range(1,min(count,maximum)+1))

@cache
def head(width,count,b,c):
    r=width-1
    d=count-b
    if not d or b==1:
        return (b+r)*U
    outside=head_cap(width,d,c)
    return bordered_head(r,b,d,outside)

def bordered_head(r,b,d,outside):
    # The contrast and coherent parts of the same cross matrix have correlated
    # norms. Condition on the number of nonzero single-hit columns.
    result=0
    for singles in {0, d, max(0,d-r)}:
        norm=min(2*d-singles,d+r)
        # At threshold h above the book, its exact Schur contribution is
        # C'C/(h-r) + b C'P C/((h-r)(h-r-b)).
        lo=max((r+b)*U,outside)-1
        hi=max((r+b)*U,outside)+2*d*U+U
        while hi-lo>1:
            point=(lo+hi)//2
            a=point-r*U
            g=a-b*U
            if g>=0 and (point-outside)*a*g>=norm*U**2*g+singles*U**3:
                hi=point
            else:
                lo=point
        # At g=0 the contrast inequality must also hold by continuity.
        if hi==(r+b)*U and (hi-outside)*(hi-r*U)<norm*U**2:
            hi=border(outside,r*U,norm*U**2)
        result=max(result,hi)
    return result

def contrast_prefix(r, j, caps, cost):
    """Variational bound with Frobenius energy in integer squared grid units."""
    levels=[caps[i+1]-caps[i]-r*U for i in range(j)]
    baseline=j*r*U+sum(max(v,0) for v in levels)
    if not cost:
        return baseline
    gaps=sorted(abs(v) for v in levels)
    # Allocate total squared coupling to the smallest gaps. The common
    # final gap solves sum((final^2-gap^2)/4) = cost on the active set.
    square=4*cost
    total=0
    for i,gap in enumerate(gaps,1):
        square+=gap*gap
        total+=gap
        if i==j or square<=i*gaps[i]**2:
            rad=i*square
            return baseline+ceildiv(isqrt(rad-1)+1-total,2)
    raise AssertionError

def join_prefix(j,left,right,count,cost):
    """Ky Fan cap when only count orthogonal directions exist on the right."""
    top=min(j,count)
    if not top:
        return left[j]
    base=left[j]
    gaps=[]
    for i in range(1,top+1):
        slope=right[i]-right[i-1]-left[j-i+1]+left[j-i]
        base+=max(slope,0)
        gaps.append(abs(slope))
    gaps.sort()
    square=4*cost
    total=0
    for i,g in enumerate(gaps,1):
        square+=g*g
        total+=g
        if i==top or square<=i*gaps[i]**2:
            return base+ceildiv(isqrt(i*square-1)+1-total,2) if square else base
    raise AssertionError

@cache
def two_books(a,b,c):
    import books as B
    r=a-1
    slots=sorted([b+r,c+r]+[r]*(b+c-2),reverse=True)
    out=[0]
    for j in range(1,B.K+1):
        if j>=b+c:
            out.append(a*(b+c)*U)
            continue
        transverse=sum(slots[:j])+2
        graph=(b+c+2*r+1+(j-2)*a) if j>=2 else b+c+2*r+1
        cap=max(transverse,graph)*U
        if j==1:
            cap=min(cap,bordered_head(r,b,c,(c+r)*U))
        out.append(cap)
    return tuple(out)
