"""Two-spine count and signed-moment bounds for a minimum failure."""
from functools import cache
import books as B
from frontier import first, cube_cap

def pairs(x):
    return x*(x-1)//2

def balanced(h, bins):
    q,r=divmod(h,bins)
    return bins*pairs(q)+r*q

def concentrated(h, cap):
    q,r=divmod(h,cap)
    return q*pairs(cap)+pairs(r)

def cubic(k,m,edges,cube,x):
    """Continuous optimal positive-Gram cubic price at prefix target x."""
    trace=6*m
    square=36*m+2*edges
    third=216*m+36*edges+cube
    return (k*square<=trace*x and
            (x**3-k*k*third)*(trace-x)+(k*square-x*x)**2>=0)

@cache
def candidates(k,s,t,b,c,i,j,order_low):
    """Return True if every integral moment triple in this branch pays."""
    m=s+t
    goal=B.GOAL//B.UNIT
    assert m>k and 6*m>m+goal
    n=max(order_low,(m+goal)//k+1,b+5,c+j+5)
    a,e=s-b,t-c
    spare=a-c-j
    if i and spare<0 or j and (not a or i==4):
        return True
    if i>=2 and not spare and a+e-j:
        return True
    if i==4 and spare<=1 and a+e-j>=2 and min(b+c+j,a+e-j)>=2:
        return True
    # The exterior spine Q is a selected five-vertex link face when its star page is present.
    # At i=4 that page, if present, belongs to the first book.
    exceptional_q=j or i==4
    marked=(0,0,0,2,min(2*c,b+c))[i]
    left=a+((c-1) if j else 0)
    if i==4:
        left=min(left,4*spare//3)
    h0=min(6*c,marked+left)
    h1=min(6*e,2*min(e,a)+a*min(c,e))
    degree=min(s,max(b,c+1))
    shadow=degree*(6*m-5*n+24)//2
    # A pair of exterior pages contributes to a row wedge only if their
    # common five-vertex face was actually selected. In particular all pairs
    # of the marked book disappear when Q was omitted.
    for es,cs in first(5,s,b,s).items():
        for et,ct in first(6,t,c,min(s,t)).items():
            base=es+et
            cap=min(h0+h1,6*t,(s-b)*c+2*min(a,t),shadow-base)
            lo=max(0,m*(m+goal-6*k)**2//(2*k*(m-k))-base+1)
            for h in range(lo,cap+1):
                column=balanced(h,t)
                rowmax=min(concentrated(h,c),et-(0 if exceptional_q else pairs(c)))
                if column>es or balanced(h,s)>rowmax:
                    continue
                # Split the two sides at the marked book. Distinct columns
                # (rows) on the opposite side cannot reuse an adjacent pair.
                low=max(0,h-h1)
                high=min(h,h0)
                if low>high:
                    continue
                opt=min(high,max(low,h*c//t))
                col=min(balanced(l,c)+(balanced(h-l,e) if e else 0)
                        for l in {opt,min(high,opt+1)})
                if col>es:
                    continue
                E=base+h
                C=cube_cap(m,E,2*(degree-2)*E,cs+ct+6*(rowmax-col))
                if not cubic(k,m,E,C,m+goal):
                    return False
    return True
