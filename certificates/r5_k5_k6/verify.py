"""Check the selected rank and the inclusive range of largest-star labels."""
import sys
from collections import Counter, defaultdict
from itertools import combinations
import books as B
from geometry import branch,sizes
from peel import layered
from sieve import candidates

def refine(s,t,b,c):
    for i in range(5):
        for j in (0,1):
            failed=None
            for p in sizes(s,b):
                if layered(s,t,b,c,i,j,p):
                    continue
                for q in sizes(t,c):
                    if branch(s,t,b,c,i,p,q,j)=="unpaid":
                        failed=(s,t,b,c,i,j,p,q)
                        break
                if failed:break
            if failed and not (s+t<=52 and candidates(B.K,s,t,b,c,i,j,B.ORDER_LOW)):
                B.FIRST_GAP=failed
                return False
    return True

def attainment():
    k=B.K
    edges=list(combinations(range(4,k+5),2))
    rows=defaultdict(dict)
    for col,edge in enumerate(edges):
        f=(0,1,2,3)+edge
        for j in range(6):
            rows[f[:j]+f[j+1:]][col]=(-1)**j
    private=[0]*len(edges)
    graph=[]
    for ridge,row in sorted(rows.items()):
        if ridge[:4]==(0,1,2,3):
            graph.append(row)
        else:
            (idx,value),=row.items()
            private[idx]+=value*value
    assert private==[4]*len(edges) and len(graph)==k+1
    for i,row in enumerate(graph):
        for j,col in enumerate(graph):
            assert sum(v*col.get(key,0) for key,v in row.items())==(k if i==j else -1)
    g=5*k+k*(k-1)//2
    assert k*(k+5)-len(edges)==g
    print("attained",k,"facets",len(edges),"excess",g,flush=True)

def scan():
    cell = len(sys.argv)==7 and sys.argv[5]=="cell"
    bounded_order = sys.argv[-1:] == ["order"]
    mass = sys.argv[-1:] == ["mass"]
    near = sys.argv[-1:] == ["near"]
    degree = sys.argv[-1:] == ["degree"]
    if not __debug__ or (not cell and len(sys.argv)!=5+int(B.FACET_FIRST or bounded_order or near or degree or mass)):raise ValueError("use verify.py K ERROR64 FIRST LAST with assertions")
    lower,upper=map(int,sys.argv[3:5])
    assert 4<=B.K<=6 and 0<=B.ERROR[B.K]<B.UNIT and 1<=lower and upper<=B.CUT and (cell or lower<=upper)
    attainment()
    for j in range(B.K+1):
        assert B.scaled(6,j)+B.scaled(6,B.K-j)<=B.GOAL
        assert B.scaled(6,j)-5*j*B.UNIT<=B.GOAL-5*B.K*B.UNIT
    if cell:
        k=B.K
        b,c,p,q={5:(10,4,9,4),6:(6,10,6,3)}[k]
        n=int(sys.argv[6])
        link=B.profile(5,lower,b,second=p)
        out=B.profile(6,upper,c,second=q)
        level=max(sum(B.kernel(x,y,(n-1)*B.GRID) for x,y in zip(reversed(l[:k]),e))
                  for l in link for e in out)
        budget=(lower+upper)*B.GRID+B.GOAL*(B.GRID//B.UNIT)
        assert level<=budget
        print("rank",k,"angular product",len(link)*len(out),"maximum",level,"budget",budget)
        s,t=lower,upper
        B.ORDER_LOW=B.ORDER_HIGH=n=int(sys.argv[6])
        assert B.ERROR[B.K]==0 and 1<=t<B.CUT and s<B.CUT and n>=15
        assert (s+t)*B.UNIT+B.GOAL<B.K*n*B.UNIT and 6*(s+t)<=s*n
        if B.check(s,t,False,False,Counter(),refine):
            print("rank",B.K,"order",n,"paid")
        else:
            print("rank",B.K,"order",n,"unresolved",*B.FIRST_GAP)
        return
    if degree:
        assert lower==1 and not B.ERROR[B.K]
        for s in range(1,upper+1):
            m=s
            while not B.vertex_variance(s,m,True):
                assert B.check(s,m-s,False,False,Counter(),refine),(s,m)
                m+=1
        print("rank",B.K,"every maximum vertex degree through",upper)
        return
    if near:
        import localized, rebate
        mass_limit={4:19,5:29,6:38}[B.K]
        assert lower==1 and upper<=mass_limit and not B.ERROR[B.K]
        for t in range(1,upper+1):
            for s in range(1,B.CUT+1):
                st=s==B.CUT
                if not st and s+t<=mass_limit:continue
                link=B.profile(5,s,tail=st)
                for c in range(1,t+1):
                    exterior=B.profile(6,t,c)
                    n=c+5+2*(t-c)
                    def paid(a):
                        return (localized.pays(a,exterior,n) or B.signed(a,exterior,9*t)
                                or rebate.pays(a,exterior,9*t,n))
                    if paid(link):continue
                    for b in B.first_sizes(5,s,st):assert paid(B.profile(5,s,b,tail=st)),(s,t,b,c)
        print("rank",B.K,"every star with exterior count through",upper)
        return
    if bounded_order:
        assert lower==15 and B.ERROR[B.K]==0
        checked=0
        for m in range(lower-4,B.K*upper-B.GOAL//B.UNIT):
            for s in range(B.ceildiv(6*m,upper),m+1):
                lo=max(lower,B.ceildiv(6*m,s),(m+B.GOAL//B.UNIT)//B.K+1)
                hi=min(upper,m+4)
                if lo>hi:continue
                checked+=1
                B.ORDER_LOW,B.ORDER_HIGH=lo,hi
                if B.check(s,m-s,False,False,Counter(),refine):continue
                for n in range(lo,hi+1):
                    B.ORDER_LOW=B.ORDER_HIGH=n
                    assert B.check(s,m-s,False,False,Counter(),refine),(n,m,s)
        print("rank",B.K,"every supporting order through",upper,"count cells",checked)
        return
    if B.FACET_FIRST:
        assert lower==1 and B.ERROR[B.K]==0
        for m in range(1,upper+1):
            for s in range(1,m+1):
                if not B.check(s,m-s,False,False,Counter(),refine):
                    if mass:raise RuntimeError(("open mass",m,s,B.FIRST_GAP))
                    print("rank",B.K,"every facet count through",m-1,"first open m",m,"star",s)
                    return
        if mass:
            print("rank",B.K,"every facet count through",upper)
            return
        raise RuntimeError("increase facet-count search horizon")
    for s in range(lower,upper+1):
        open_cells=[]
        for t in range(B.CUT+1):
            if B.check(s,t,s==B.CUT,t==B.CUT,Counter(),refine):continue
            if t==B.CUT and s<B.CUT:
                u=t
                while not B.vertex_variance(s,s+u,True) and B.check(s,u,False,False,Counter(),refine):u+=1
                if B.vertex_variance(s,s+u,True):continue
            if s<B.CUT and t<B.CUT:
                from rectangles import finite_orders
                if finite_orders(s,t,refine):continue
            if s==B.CUT or t==B.CUT:
                from rectangles import pays
                if pays(s,t,refine):continue
            assert B.ERROR[B.K]==0,(B.K,s,t)
            open_cells.append(t)
        print("rank",B.K,"excess64",B.ERROR[B.K],"star",s,"open",*open_cells,flush=True)
if __name__=="__main__":scan()
