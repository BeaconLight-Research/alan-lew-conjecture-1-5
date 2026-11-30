#!/usr/bin/env python3
"""Directed integer certificates. All bounds are upper bounds unless indicated."""
from math import comb, isqrt

Q = 10**9
FLOOR = 96000
SWITCH = 47500
COEFF = 58

def check(x):
    if not x:
        raise ArithmeticError("unproved comparison")

def up(n,d):
    return -(-n//d)

def mul(a,b):
    return up(a*b,Q)

def div(a,b):
    return up(a*Q,b)

def root(a):
    x=isqrt(a*Q)
    return x+(x*x<a*Q)

def logceil(n):
    return (max(1,n)-1).bit_length()

def bands(first,last,den):
    while first<=last:
        end=min(last,first+max(1,first//den))
        yield first,end
        first=end+1

def purchase(lo,hi,needed=0,tail=7*Q):
    u=div(1,lo)
    f=root(u)
    L=logceil(hi)
    T,z=tail,Q
    for _ in range(32):
        nt=up(T*hi*hi,Q)
        lt=logceil(nt)
        eta=min((i*Q//100000 for i in (40,60,90,135,200,300,450,675,1000,1500,2250,3375,5000)),
                key=lambda v:v+root(u+up(T*u,v)))
        initial=u+up(7*f,2)+eta+root(u+up(T*u,eta))
        best=None
        for a in range(max(3,4*L//5-2),4*L//5+3):
            h=1
            while comb(a+h+1,a+1)<=nt+2*hi*(a+h+2):
                h+=1
            D=2*a*h+min(h*(1+lt),up(h*(lt+L+2),2))
            cc=root((4*a*h+h*L)*Q)
            tt=4*a*h+h*lt
            M=root(2*D*Q)
            F=root(D*Q)
            az=mul(f,z)
            tz=root(mul(mul(T,z),u))
            bulk=0
            for i in range(32):
                y0=i*Q//32
                y=up((i+1)*Q,32)
                # Maximum of sqrt(y(1-y)) on the interval.
                mid=max(y0,min(Q//2,y))
                cr=root(mul(mid,Q-mid))
                op=mul(az,mul(cc,Q-y0)+2*mul(M,cr))
                fr=min(root((tt+2*D)*Q),mul(root((tt+4*D)*Q),root(y)),
                       mul(root(tt*Q),root(y))+2*mul(F,cr))
                rare=mul(root((4+2*a)*Q),root(mul(mul(u,z),Q-y0)))
                bulk=max(bulk,op+mul(tz,fr)+rare)
            gram=mul(root(a*(a-1)*Q),az)+root(mul(mul(a*(a-1)*T+4*a*Q,z),u))
            E=initial+bulk+gram+(a*a+2*a)*mul(u,z)
            best=E if best is None else min(best,E)
        E=best
        if E<=needed:
            return E
        newT=min(T,E-needed)
        newz=min(z,root(mul(z,u)+2*E+mul(27*z+9*mul(z,root(z)),f)))
        if (T,z)==(newT,newz):
            break
        T,z=newT,newz
    return E

def tail_constants(lo,hi,delta):
    n=up(delta*hi*hi,Q)
    L=logceil(n)
    # Independent incidence peeling on a family of at most n tail facets.
    best=None
    for a in range(max(2,L//3-2),L//2+3):
        b=1
        while comb(a+b+1,a+1)<=n:
            b+=1
        val=a*Q+root((a*a+4*a*b+b*L)*Q)
        if best is None or val<best[0]:
            best=(val,a)
    return best

def graph_cut(u,f,H,delta,tail_slope,tail_error,edges,ratio):
    xi=Q//250
    pmax=div(delta,H)
    theta=99*H//100
    extra=(100+6*250)*u+6*f+root(mul(pmax,u))
    kink=Q-ratio
    target0=(2*Q-2*u-kink)*kink//(2*Q)
    target1=Q//2-u+edges
    todo=[(0,pmax,0,Q,0)]
    visits=0
    while todo:
        p0,p,z0,z,depth=todo.pop()
        visits+=1
        q=delta-H*p0//Q
        tau=up(p,2)+extra
        if tau>theta:return 0
        saving=(theta-tau)*p0//Q
        mid=max(z0,min(Q//2,z))
        cross=2*root(mul(2*p,mul(mid,Q-mid)))
        small=tail_error+mul(2*root(3*Q)+2*root(div(2*p,H)),f)
        D=cross+mul(small,root(z))
        square=mul(D,D)
        c=p+xi
        ok=False
        for part in (0,Q//2,Q):
            h=mul(Q-part,H)+mul(part,up(z,2))+tail_slope
            base=max(mul(c,Q-z0)+mul(h,z0),mul(c,Q-z)+mul(h,z))
            cap=Q-part+saving*Q//max(1,q)
            if cap<=0:continue
            for x in (Q,kink):
                optimum=root(div(mul(square,x),4*max(1,q)))
                lam=max(1,min(cap,max(Q-part,optimum)))
                off=mul(lam-Q+part,q)-saving
                check(off<=0)
                B=base+div(square,4*lam)
                slope=max(B,theta+xi)
                if mul(slope,kink)+off<=target0 and slope+off<=target1:
                    ok=True
                    break
                if tau+xi<=B<theta+xi:
                    second=mul(lam-Q+part,q)-(B-xi-tau)*p0//Q
                    if second<=0 and mul(B,kink)+second<=target0 and B+second<=target1:
                        ok=True
                        break
            if ok:break
        if ok:continue
        if depth==18:return 0
        if depth%2==0:
            mid=(p0+p)//2
            todo.extend([(p0,mid,z0,z,depth+1),(mid,p,z0,z,depth+1)])
        else:
            mid=(z0+z)//2
            todo.extend([(p0,p,z0,mid,depth+1),(p0,p,mid,z,depth+1)])
    return visits

def graph_test(u,v):
    B=(Q-u)//2
    cut=Q//100
    eta=Q//100
    reserve=mul(v,div(3*Q,B-cut)+div(2*u,cut*eta//Q))
    s0=div(reserve,B-Q//4-eta)
    i=s0+u
    m=(Q//2-u)//2
    check(m*m>=12*Q*(v+mul(m,u)))
    return i,2*(root(2*mul(i,v))+reserve)

def pencils(lo,hi,A):
    # Codimension window graph-prefix test: use v = 1/A^2.
    u=div(1,lo)
    v=div(1,A*A)
    i,required=graph_test(u,v)
    candidates=[]
    for w1000 in range(40,160):
        w=w1000*Q//1000
        if w<=i: continue
        g=i+div(required,w-i)
        extra=up(g+root(mul(g,g)+16*u),4)
        candidates.append(max(w,extra))
    return min(candidates)

def power_band(lo,hi,A):
    u=div(1,lo)
    B=(Q-u)//2
    cap=div(hi,A*A)
    delta=cap-B
    if delta<=0:return -1
    p=145*Q//1000
    l1=(Q-p-u)//2
    l2=(p-u)//2
    check(lo*l2*l2>=12*Q*(delta+l2))
    cut=Q//100
    eta=Q//100
    graph=mul(div(delta+l1,l1-eta), div(3*delta,B-cut)+div(2*mul(delta,u),mul(cut,eta)-1))
    dual=div(3*delta,B-3*u)
    neg=div(2*delta,B-2*u)
    e=Q//40
    tau=Q//40
    bb=(Q-e)*(B-u)//Q
    outer=div(cap,(Q-tau)*bb//Q)
    coeff=mul(outer,div(4*Q,B-u-cut)+div(2*u,e*(B-u)*cut//(Q*Q)))
    offset=mul(outer,div(mul(u,cap),4*tau*bb//Q))
    deg=up(cap+neg+root(mul(cap+neg,cap+neg)+16*delta),2)
    t2=div(graph+dual+4*offset+2*mul(coeff,delta),Q-2*mul(coeff,u))
    t3=max(9*cap+div(4*delta,B-4*u),36*u)
    lin=up(mul(delta,t2),lo)
    const=up(mul(mul(mul(delta,delta),delta),u+deg+t3),lo)
    z=min(mul(delta,delta),up(lin+root(mul(lin,lin)+4*const),2))
    Z=up(z,lo)
    v=up(delta,lo)
    i,required=graph_test(u,v)
    best=None
    for n in range(12,36):
        w=n*Q//100
        if w<=i:continue
        g=i+div(required,w-i)
        gn=up(div(2*dual,w),lo)
        if w<=up(max(g,gn),2):continue
        pos=div(root(Z),w-up(g,2))
        negcost=div(root(Z),w-up(gn,2))
        repair=up(root(v)+root(v+4*(mul(pos,pos)+mul(negcost,negcost))),2)
        rho=w+u
        rv=mul(rho,v)
        dl=rv+root(mul(rv,rv)+4*mul(v,Z))
        light=root(mul(rho,rho)+root(8*Z+mul(6*rho+2*u,dl))+2*root(Z))
        extra=up(g+root(mul(g,g)+16*u),4)
        gap=u+pos+repair+light+extra-B
        best=gap if best is None else min(best,gap)
    check(best is not None)
    return best

def uniform():
    intervals=list(bands(FLOOR,130000,32))+[(130001,160000),(160001,220000),
        (220001,350000),(350001,700000),(700001,2**21-1),
        (2**21,2**23-1),(2**23,2**26-1),(2**26,2**29-1)]
    costs=[purchase(lo,hi) for lo,hi in intervals]
    maximum=max(costs)
    f=root(div(1,FLOOR))
    u=div(1,FLOOR)
    tail_slope=tail_error=0
    for lo,hi in intervals:
        hb,flags=tail_constants(lo,hi,2*Q)
        tail_slope=max(tail_slope,(1+flags)*div(1,lo))
        tail_error=max(tail_error,mul(hb,root(div(1,lo))))
    cases=visits=0
    def test(left,right):
        nonlocal cases,visits
        E=max((purchase(lo,hi,tail=min(cost,right)) for (lo,hi),cost in zip(intervals,costs)
               if cost>=left),default=0)
        if E<left:return True
        loss=E-left
        d=Q-u-2*loss
        v=max(0,d-div(4*u,d)) if d>0 else 0
        exc=Q-v
        if v>2*u:exc=min(exc,div(loss,v-2*u))
        edges=max(0,(Q-u)//2-up(mul(exc,exc),2)-2*mul(u,exc)-loss)
        ratio=edges
        if v:ratio=max(ratio,min(Q-up(v,2)-div(loss+3*u,v),Q//2-loss-3*u))
        for hm in (600,650,550,690,500,575,625,675,525,475):
            H=hm*Q//1000
            delta=min(min(right,E)+mul(H,exc),E+mul(exc,max(0,H-v+2*u)))
            check(0<=delta<=2*Q)
            count=graph_cut(u,f,H,delta,tail_slope,tail_error,edges,ratio)
            if count:
                cases+=1
                visits+=count
                return True
        return False
    todo=[(0,maximum,0)]
    while todo:
        left,right,depth=todo.pop()
        if test(left,right):continue
        if depth==10:
            raise ArithmeticError(("unresolved miss interval",left,right))
        mid=(left+right)//2
        todo.extend([(mid,right,depth+1),(left,mid,depth+1)])
    print("uniform",FLOOR,len(intervals),maximum,tail_slope,tail_error,cases,visits)

def geometry():
    def incidence(f,r):
        return 1-2*((f & ((f^r)-1)).bit_count()%2)
    def contact(f,g):
        r=f&g
        return incidence(f,r)*incidence(g,r) if (f^g).bit_count()==2 else 0
    books=triangles=0
    for n in range(4,10):
        for d in range(2,n):
            layer=[f for f in range(1<<n) if f.bit_count()==d]
            for depth in (1,2):
                core=(1<<(d-depth))-1
                pages=[g for g in layer if g&core==core]
                for f in layer:
                    if f&core==core:continue
                    near=[g for g in pages if contact(f,g)]
                    check(len(near)<=depth+1)
                    for mask in range(1<<len(near)):
                        totals={}
                        for j,g in enumerate(near):
                            if not (mask>>j)&1:continue
                            outside=g^core
                            while outside:
                                bit=outside & -outside
                                outside-=bit
                                r=g^bit
                                totals[r]=totals.get(r,0)+contact(f,g)*incidence(g,r)
                        if depth==1:
                            check(abs(totals.get(core,0))<=1)
                            books+=1
                        else:
                            check(sum(t*t for t in totals.values())<=2)
                            triangles+=1
    for m in (54,55):
        bracket=424+160*m
        check(((2**14*bracket)**2<=2**m)==(m==55))
    print("signed restrictions",books,triangles,"old first dyadic exponent",55)

def run():
    geometry()
    # This exact overlap avoids a separate low-rank enumeration.
    start=(COEFF**6)//16**6
    check(start*16**6<=COEFF**6)
    gaps=[power_band(l,h,COEFF) for l,h in bands(start+1,SWITCH-1,256)]
    print("quadratic low",start,len(gaps),max(gaps))
    check(max(gaps)<=0)
    gaps=[]
    for l,h in bands(SWITCH,FLOOR-1,32):
        needed=(Q-div(1,l))//2-pencils(l,h,COEFF)
        gaps.append(purchase(l,h,needed)-needed)
    print("quadratic middle",SWITCH,len(gaps),max(gaps))
    check(max(gaps)<=0)
    uniform()
    print("PASS")
if __name__=="__main__":run()
