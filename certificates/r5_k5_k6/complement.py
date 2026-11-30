"""Positive-prefix moment bound after subtracting a full book ridge row."""
from functools import cache
import books as B
from frontier import first

@cache
def upper(width,d,p):
    r=width-1
    U=B.UNIT
    dim=2*d
    counts=first(width,d,p,d)
    result=[0]*(B.K+1)
    # Add rI after keeping d outsider and d book directions. Unused
    # directions of the centered book block have eigenvalue zero.
    T=r*dim+d
    for e,acube in counts.items():
        for h in range(2*d+1):
            square=d+2*(e+h)
            cube=d+6*e+acube+3*h+3*min(2*e,(p-1)*h)
            Q=r*r*dim+2*r*d+square
            C=r**3*dim+3*r*r*d+3*r*square+cube
            for i in range(1,min(d,B.K)+1):
                v=B.variance(i,d,dim,square)+r*i*U
                # Price at a putative prefix x. The optimal cubic is a
                # rational inequality after clearing denominators.
                def pays(x):
                    return x>=T*U or (i*Q*U<=T*x and
                        (x**3-i*i*C*U**3)*(T*U-x)+(i*Q*U**2-x*x)**2>=0)
                lo=max(result[i]+r*i*U,i*T*U//dim)
                if lo<v and not pays(lo):
                    hi=v
                    while hi-lo>1:
                        mid=(lo+hi)//2
                        if pays(mid):hi=mid
                        else:lo=mid
                    v=hi
                else:v=min(lo,v)
                result[i]=max(result[i],v-r*i*U)
    return tuple(max(result[:min(j,d)+1]) for j in range(B.K+1))
