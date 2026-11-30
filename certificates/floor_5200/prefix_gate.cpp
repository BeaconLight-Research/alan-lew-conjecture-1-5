#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using I = std::int64_t;
using U = std::uint64_t;
using Band = std::pair<I,I>;
constexpr I Q=1000000000, FLOOR=96000, SWITCH=47500, COEFF=58;
void check(bool v) { if (!v) throw std::runtime_error("unproved integer comparison"); }
I up(I a,I b) { check(a>=0 && b>0); return a/b+(a%b!=0); }

// Portable full-product division. The slow path maintains a quotient and
// remainder one binary digit at a time without forming a two-word product.
std::pair<U,U> qr(U a,U b,U d) {
    check(d!=0);
    if (!b || a<=std::numeric_limits<U>::max()/b) return {a*b/d,a*b%d};
    U whole=a/d, add=a%d, q=0, r=0, mask=1;
    while (mask<=b/2) mask*=2;
    for (;mask;mask/=2) {
        q*=2;
        if (r>=d-r) { r-=d-r; ++q; } else r+=r;
        if (mask & b) {
            if (r>=d-add) { r-=d-add; ++q; } else r+=add;
        }
    }
    check(!whole || b<=(std::numeric_limits<U>::max()-q)/whole);
    return {whole*b+q,r};
}
I md(I a,I b,I d,bool ceil=false) {
    check(a>=0 && b>=0 && d>0);
    auto [n,r]=qr(U(a),U(b),U(d));
    check(n<=U(std::numeric_limits<I>::max())-U(ceil && r));
    return I(n)+I(ceil && r);
}
I mul(I a,I b) {return md(a,b,Q,true);}
I divq(I a,I b) {return md(a,Q,b,true);}
I root(I a) {
    if (!a) return 0;
    I x=1;
    // sqrt(a*Q) via integer Newton iteration from a binary upper bound.
    U n=U(a); int bits=0;
    for (;n;n/=2) ++bits;
    x <<= (bits+30+1)/2;
    for (;;) {
        I y=(x+md(a,Q,x))/2;
        if (y>=x) break;
        x=y;
    }
    auto [q,r]=qr(U(x),U(x),U(Q));
    return x+(q!=U(a) || r!=0);
}
I lg(I n) {I v=std::max<I>(n,1)-1, l=0; for (;v;v/=2) ++l; return l;}
bool choose_exceeds(I n,I k,I limit) {
    k=std::min(k,n-k);
    I x=1;
    for (I i=1;i<=k;++i) {
        // For the first crossing compare against the limit before division.
        if (qr(U(limit),U(i),U(n-i+1)).first<U(x)) return true;
        x=md(x,n-i+1,i);
    }
    return x>limit;
}
std::vector<Band> bands(I lo,I hi,I den) {
    std::vector<Band> out;
    while (lo<=hi) {
        I end=std::min(hi,lo+std::max<I>(1,lo/den));
        out.emplace_back(lo,end);lo=end+1;
    }
    return out;
}

I purchase(I lo,I hi,I needed=0,I tail=7*Q) {
    I u=divq(1,lo), f=root(u), L=lg(hi), T=tail,z=Q,E=0;
    for (int it=0;it<32;++it) {
        I nt=md(T,hi*hi,Q,true), lt=lg(nt);
        I regular=std::numeric_limits<I>::max();
        for (I i : {40,60,90,135,200,300,450,675,1000,1500,2250,3375,5000}) {
            I eta=i*Q/100000;
            regular=std::min(regular,eta+root(u+md(T,u,eta,true)));
        }
        I initial=u+up(7*f,2)+regular;
        E=std::numeric_limits<I>::max();
        for (I a=std::max<I>(3,4*L/5-2);a<=4*L/5+2;++a) {
            I h=1;
            while (!choose_exceeds(a+h+1,a+1,nt+2*hi*(a+h+2))) ++h;
            I D=2*a*h+std::min(h*(1+lt),up(h*(lt+L+2),2));
            I cc=root((4*a*h+h*L)*Q),tt=4*a*h+h*lt;
            I M=root(2*D*Q),F=root(D*Q), az=mul(f,z),tz=root(mul(mul(T,z),u));
            I bulk=0, ft=root(tt*Q), ft1=root((tt+2*D)*Q),ft2=root((tt+4*D)*Q);
            for (I i=0;i<32;++i) {
                I y0=i*Q/32,y=up((i+1)*Q,32);
                I middle=std::clamp(Q/2,y0,y), cr=root(mul(middle,Q-middle));
                I op=mul(az,mul(cc,Q-y0)+2*mul(M,cr));
                I fr=std::min({ft1,mul(ft2,root(y)),mul(ft,root(y))+2*mul(F,cr)});
                I rare=mul(root((4+2*a)*Q),root(mul(mul(u,z),Q-y0)));
                bulk=std::max(bulk,op+mul(tz,fr)+rare);
            }
            I gram=mul(root(a*(a-1)*Q),az)+root(mul(mul(a*(a-1)*T+4*a*Q,z),u));
            E=std::min(E,initial+bulk+gram+(a*a+2*a)*mul(u,z));
        }
        if (E<=needed) return E;
        I tnext=std::min(T,E-needed);
        I znext=std::min(z,root(mul(z,u)+2*E+mul(27*z+9*mul(z,root(z)),f)));
        if (tnext==T && znext==z) break;
        T=tnext;z=znext;
    }
    return E;
}
Band tail_constants(I lo,I hi,I delta) {
    (void)lo;
    I n=md(delta,hi*hi,Q,true),L=lg(n);
    Band best{std::numeric_limits<I>::max(),0};
    for (I a=std::max<I>(2,L/3-2);a<L/2+3;++a) {
        I b=1;
        while (!choose_exceeds(a+b+1,a+1,n)) ++b;
        best=std::min(best,Band{a*Q+root((a*a+4*a*b+b*L)*Q),a});
    }
    return best;
}
I graph_cut(I u,I f,I H,I delta,I tail_slope,I tail_error,I edges,I ratio) {
    I xi=Q/250, pmax=divq(delta,H),theta=99*H/100;
    I extra=(100+6*250)*u+6*f+root(mul(pmax,u)), kink=Q-ratio;
    I target0=md(2*Q-2*u-kink,kink,2*Q),target1=Q/2-u+edges;
    std::vector<std::array<I,5>> todo{{0,pmax,0,Q,0}};
    I visits=0;
    while (!todo.empty()) {
        auto [p0,p,z0,z,depth]=todo.back();todo.pop_back();++visits;
        I q=delta-md(H,p0,Q),tau=up(p,2)+extra;
        if (tau>theta) return 0;
        I saving=md(theta-tau,p0,Q), mid=std::clamp(Q/2,z0,z);
        I cross=2*root(mul(2*p,mul(mid,Q-mid)));
        I small=tail_error+mul(2*root(3*Q)+2*root(divq(2*p,H)),f);
        I D=cross+mul(small,root(z)),sq=mul(D,D),c=p+xi;
        bool ok=false;
        for (I part : std::array<I,3>{0,Q/2,Q}) {
            I h=mul(Q-part,H)+mul(part,up(z,2))+tail_slope;
            I base=std::max(mul(c,Q-z0)+mul(h,z0),mul(c,Q-z)+mul(h,z));
            I cap=Q-part+md(saving,Q,std::max<I>(1,q));
            if (!cap) continue;
            for (I x : {Q,kink}) {
                I optimum=root(divq(mul(sq,x),4*std::max<I>(1,q)));
                I lam=std::max<I>(1,std::min(cap,std::max(Q-part,optimum)));
                I off=mul(lam-Q+part,q)-saving;
                check(off<=0);
                I B=base+divq(sq,4*lam),slope=std::max(B,theta+xi);
                if (mul(slope,kink)+off<=target0 && slope+off<=target1) {ok=true;break;}
                if (tau+xi<=B && B<theta+xi) {
                    I second=mul(lam-Q+part,q)-md(B-xi-tau,p0,Q);
                    if (second<=0 && mul(B,kink)+second<=target0 && B+second<=target1) {ok=true;break;}
                }
            }
            if (ok) break;
        }
        if (ok) continue;
        if (depth==18) return 0;
        if (depth%2==0) {
            I m=(p0+p)/2;
            todo.push_back({p0,m,z0,z,depth+1});todo.push_back({m,p,z0,z,depth+1});
        } else {
            I m=(z0+z)/2;
            todo.push_back({p0,p,z0,m,depth+1});todo.push_back({p0,p,m,z,depth+1});
        }
    }
    return visits;
}

Band graph_test(I u,I v) {
    I B=(Q-u)/2,cut=Q/100,eta=Q/100;
    I reserve=mul(v,divq(3*Q,B-cut)+divq(2*u,md(cut,eta,Q)));
    I s0=divq(reserve,B-Q/4-eta),i=s0+u,m=(Q/2-u)/2;
    check(m*m>=12*Q*(v+mul(m,u)));
    return {i,2*(root(2*mul(i,v))+reserve)};
}
I pencils(I lo,I A) {
    I u=divq(1,lo),v=divq(1,A*A);
    auto [i,required]=graph_test(u,v);
    I best=std::numeric_limits<I>::max();
    for (I n=40;n<160;++n) {
        I w=n*Q/1000;
        if (w<=i) continue;
        I g=i+divq(required,w-i);
        best=std::min(best,std::max(w,up(g+root(mul(g,g)+16*u),4)));
    }
    return best;
}
I power_band(I lo,I hi,I A) {
    I u=divq(1,lo),B=(Q-u)/2,cap=divq(hi,A*A),delta=cap-B;
    if (delta<=0) return -1;
    I p=145*Q/1000,l1=(Q-p-u)/2,l2=(p-u)/2;
    check(md(l2*l2,lo,Q)>=12*(delta+l2));
    I cut=Q/100,eta=Q/100;
    I graph=mul(divq(delta+l1,l1-eta),divq(3*delta,B-cut)+divq(2*mul(delta,u),mul(cut,eta)-1));
    I dual=divq(3*delta,B-3*u),neg=divq(2*delta,B-2*u);
    I e=Q/40,tau=Q/40,bb=md(Q-e,B-u,Q);
    I outer=divq(cap,md(Q-tau,bb,Q));
    // cut=Q/100 and e=Q/40 make this denominator exact after one division.
    I coeff=mul(outer,divq(4*Q,B-u-cut)+divq(2*u,(B-u)/4000));
    I offset=mul(outer,divq(mul(u,cap),md(4*tau,bb,Q)));
    I deg=up(cap+neg+root(mul(cap+neg,cap+neg)+16*delta),2);
    I t2=divq(graph+dual+4*offset+2*mul(coeff,delta),Q-2*mul(coeff,u));
    I t3=std::max(9*cap+divq(4*delta,B-4*u),36*u);
    I lin=up(mul(delta,t2),lo);
    I constant=up(mul(mul(mul(delta,delta),delta),u+deg+t3),lo);
    I z=std::min(mul(delta,delta),up(lin+root(mul(lin,lin)+4*constant),2));
    I Z=up(z,lo),v=up(delta,lo);
    auto [i,required]=graph_test(u,v);
    I best=std::numeric_limits<I>::max();
    for (I n=12;n<36;++n) {
        I w=n*Q/100;
        if (w<=i) continue;
        I g=i+divq(required,w-i), gn=up(divq(2*dual,w),lo);
        if (w<=up(std::max(g,gn),2)) continue;
        I pos=divq(root(Z),w-up(g,2)),negcost=divq(root(Z),w-up(gn,2));
        I repair=up(root(v)+root(v+4*(mul(pos,pos)+mul(negcost,negcost))),2);
        I rho=w+u,rv=mul(rho,v),dl=rv+root(mul(rv,rv)+4*mul(v,Z));
        I light=root(mul(rho,rho)+root(8*Z+mul(6*rho+2*u,dl))+2*root(Z));
        I extra=up(g+root(mul(g,g)+16*u),4);
        best=std::min(best,u+pos+repair+light+extra-B);
    }
    check(best!=std::numeric_limits<I>::max());return best;
}
void uniform() {
    auto intervals=bands(FLOOR,130000,32);
    for (auto b : std::vector<Band>{{130001,160000},{160001,220000},{220001,350000},
            {350001,700000},{700001,(1<<21)-1},{1<<21,(1<<23)-1},
            {1<<23,(1<<26)-1},{1<<26,(1<<29)-1}}) intervals.push_back(b);
    std::vector<I> costs;
    I maximum=0,ts=0,te=0,u=divq(1,FLOOR),f=root(u);
    for (auto [lo,hi]:intervals) {
        I cost=purchase(lo,hi);costs.push_back(cost);maximum=std::max(maximum,cost);
        auto [val,a]=tail_constants(lo,hi,2*Q);
        ts=std::max(ts,(1+a)*divq(1,lo));
        te=std::max(te,mul(val,root(divq(1,lo))));
    }
    I cases=0,visits=0;
    std::vector<std::array<I,3>> todo{{0,maximum,0}};
    while (!todo.empty()) {
        auto [left,right,depth]=todo.back();todo.pop_back();
        I E=0;
        for (std::size_t i=0;i<costs.size();++i) if (costs[i]>=left) {
            auto [lo,hi]=intervals[i];
            E=std::max(E,purchase(lo,hi,0,std::min(costs[i],right)));
        }
        if (E<left) continue;
        I loss=E-left,d=Q-u-2*loss,v=d>0?std::max<I>(0,d-divq(4*u,d)):0;
        I exc=Q-v;
        if (v>2*u) exc=std::min(exc,divq(loss,v-2*u));
        I edges=std::max<I>(0,(Q-u)/2-up(mul(exc,exc),2)-2*mul(u,exc)-loss);
        I ratio=edges;
        if (v) ratio=std::max(ratio,std::min(Q-up(v,2)-divq(loss+3*u,v),Q/2-loss-3*u));
        bool ok=false;
        for (I hm : {600,650,550,690,500,575,625,675,525,475}) {
            I H=hm*Q/1000;
            I delta=std::min(std::min(right,E)+mul(H,exc),E+mul(exc,std::max<I>(0,H-v+2*u)));
            check(0<=delta && delta<=2*Q);
            I count=graph_cut(u,f,H,delta,ts,te,edges,ratio);
            if (count) {++cases;visits+=count;ok=true;break;}
        }
        if (ok) continue;
        check(depth<10);
        I mid=(left+right)/2;
        todo.push_back({mid,right,depth+1});todo.push_back({left,mid,depth+1});
    }
    std::cout<<"uniform "<<FLOOR<<" "<<intervals.size()<<" "<<maximum<<" "<<ts<<" "<<te<<" "<<cases<<" "<<visits<<"\n";
}
int bits(int x) {
    int n=0;while (x) {x&=x-1;++n;}return n;
}
int incidence(int f,int r) {return 1-2*(bits(f&((f^r)-1))%2);}
int contact(int f,int g) {
    return bits(f^g)==2 ? incidence(f,f&g)*incidence(g,f&g) : 0;
}
void geometry() {
    I books=0,triangles=0;
    for (int n=4;n<=9;++n) for (int d=2;d<n;++d) {
        std::vector<int> layer;
        for (int i=0;i<(1<<n);++i) if (bits(i)==d) layer.push_back(i);
        for (int depth : {1,2}) {
            int core=(1<<(d-depth))-1;
            for (int f:layer) if ((f&core)!=core) {
                std::vector<int> near;
                for (int g:layer) if ((g&core)==core && contact(f,g)) near.push_back(g);
                check(near.size()<=std::size_t(depth+1));
                for (unsigned mask=0;mask<(1U<<near.size());++mask) {
                    std::array<int,512> totals{};
                    for (unsigned j=0;j<near.size();++j) if (mask&(1U<<j)) {
                        int g=near[j],outside=g^core;
                        while (outside) {
                            int b=outside & -outside;
                            outside-=b;int r=g^b;
                            totals[r]+=contact(f,g)*incidence(g,r);
                        }
                    }
                    if (depth==1) {check(totals[core]*totals[core]<=1);++books;}
                    else {
                        int energy=0;for (int t:totals) energy+=t*t;
                        check(energy<=2);++triangles;
                    }
                }
            }
        }
    }
    for (int m : {54,55}) {
        I n=(I(1)<<14)*(424+160*m);
        check((n*n<=(I(1)<<m))==(m==55));
    }
    std::cout<<"signed restrictions "<<books<<" "<<triangles<<" old first dyadic exponent 55\n";
}
int main() {
    geometry();
    I start=1,den=1;
    for (int i=0;i<6;++i) {start*=COEFF;den*=16;}
    start/=den;
    auto low=bands(start+1,SWITCH-1,256);
    I worst=-Q;
    for (auto [lo,hi]:low) worst=std::max(worst,power_band(lo,hi,COEFF));
    std::cout<<"quadratic low "<<start<<" "<<low.size()<<" "<<worst<<"\n";
    check(worst<=0);
    auto mid=bands(SWITCH,FLOOR-1,32);worst=-Q;
    for (auto [lo,hi]:mid) {
        I needed=(Q-divq(1,lo))/2-pencils(lo,COEFF);
        worst=std::max(worst,purchase(lo,hi,needed)-needed);
    }
    std::cout<<"quadratic middle "<<SWITCH<<" "<<mid.size()<<" "<<worst<<"\n";
    check(worst<=0);
    uniform();
    std::cout<<"PASS\n";
}
