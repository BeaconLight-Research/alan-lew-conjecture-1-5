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
    if not __debug__:
        raise RuntimeError("certificate requires Python assertions")
    args = sys.argv[1:]
    cell = args == ["cell17"]
    bounded_order = args == ["order17"]
    if cell:
        lower, upper = 14, 6
    elif bounded_order:
        lower, upper = 15, 17
    elif len(args) == 3 and args[0] == "scan":
        lower, upper = map(int, args[1:])
        assert 1 <= lower <= upper <= B.CUT
    else:
        raise ValueError("use cell17, order17, or scan FIRST LAST")
    attainment()
    for j in range(B.K+1):
        assert B.scaled(6,j)+B.scaled(6,B.K-j)<=B.GOAL
        assert B.scaled(6,j)-5*j*B.UNIT<=B.GOAL-5*B.K*B.UNIT
    if cell:
        k=B.K
        b,c,p,q=7,3,6,2
        n=17
        link=B.profile(5,lower,b,second=p)
        out=B.profile(6,upper,c,second=q)
        assert max(row[0] for row in link+out) <= (n-1)*B.GRID
        level=max(sum(B.kernel(x,y,(n-1)*B.GRID) for x,y in zip(reversed(l[:k]),e))
                  for l in link for e in out)
        budget=(lower+upper)*B.GRID+B.GOAL*(B.GRID//B.UNIT)
        assert level<=budget
        print("rank",k,"angular product",len(link)*len(out),"maximum",level,"budget",budget)
        s,t=lower,upper
        B.ORDER_LOW=B.ORDER_HIGH=n=17
        assert 1<=t<B.CUT and s<B.CUT and n>=15
        assert (s+t)*B.UNIT+B.GOAL<B.K*n*B.UNIT and 6*(s+t)<=s*n
        if B.check(s,t,False,False,Counter(),refine):
            print("rank",B.K,"order",n,"paid")
        else:
            raise RuntimeError(("unresolved", n, B.FIRST_GAP))
        return
    if bounded_order:
        assert lower==15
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
            open_cells.append(t)
        print("rank",B.K,"excess64",0,"star",s,"open",*open_cells,flush=True)
        assert not open_cells, (s, open_cells)
if __name__=="__main__":scan()
