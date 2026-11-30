// Dimension-five largest-star certificate.
#include <algorithm>
#include <array>
#include <fstream>
#include <sstream>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using I = std::int64_t;
using Big = __int128;
using V = std::vector<I>;
using Matrix = std::vector<V>;
constexpr I K=RANK;
static_assert(K>=4 && K<=6,"select rank 4, 5 or 6");

using Row = std::array<I,K+1>;
using Points = std::vector<Row>;
using std::min;
using std::max;
using std::vector;
using std::map;
using std::string;
constexpr I U=64, G=4096, cut=72, gap=14, aggregate=-2, diffuse=-1;
std::array<I,7> error{0,0,0,0,16,24,32};
I order_low=K==5?24:(K==6?31:15),order_high=0;
bool facet_first=false;
I target,delta;  // Units of 1/64 throughout both scalars.

void require(bool ok) {
    if (!ok) throw std::runtime_error("failed exact certificate");
}
I narrow(Big x) {
    require(x>=std::numeric_limits<I>::min() && x<=std::numeric_limits<I>::max());
    return I(x);
}
I up(I x,I d) {
    require(d>0);
    return x/d+(x%d>0);
}
I root(I x) {
    require(x>=0);
    if (!x) return 0;
    I r=I(1)<<((64-__builtin_clzll(x)+1)/2);
    for (;;) {
        I next=(r+x/r)/2;
        if(next>=r) return r+(Big(r)*r<x);
        r=next;
    }
}
I border(I x,I y,I squared) {
    return up(x+y+root((x-y)*(x-y)+4*squared),2);
}
I choose2(I x) { return x*(x-1)/2; }
I scaled(I a,I j) { return U*((a-1)*j+choose2(j))+(a==6?error[j]:0); }

I local(I a,I j,I n){
    if(a==6 && ((j==4 && n<=19) || (j==5 && n<=29) || (j==6 && n<=38)))
        return U*(5*j+choose2(j));
    return scaled(a,j);
}

using Two = std::array<I,2>;
using Four = std::array<I,4>;
using Five = std::array<I,5>;

Two moments(I a,I n,I cap,I star) {
    if (n<2 || cap<=1) return {0,0};
    I b=min(n,cap), d=n-b;
    static map<Four,Two> memo;
    Four key{a,n,b,star};
    auto found=memo.find(key);
    if(found!=memo.end()) return found->second;
    auto [e,k]=moments(a,d,min(b,d),star);
    I hits=min({2*d,(a-1)*b*(b-1),2*((a-1)*(star-b)/(a-2))});
    I pairs=min({choose2(b)+e+hits,a*n*(b-1)/2,a*n*(star-1)/(2*(a-1))});
    I mixed=0;
    for(I x=0;x<=hits;++x)
        mixed=max(mixed,3*min(2*e,(b-2)*x)-6*max(I(0),x-d));
    I cube=min(2*(b-2)*pairs,b*(b-1)*(b-2)+k+mixed);
    auto old=moments(a,n,b-1,star);
    return memo[key]={max(old[0],pairs),max(old[1],cube)};
}
I variance(I j,I trace,I dim,I square) {
    I v=max(I(0),dim*square-trace*trace);
    return up(j*trace*U+root(j*(dim-j)*v*U*U),dim);
}
I cubic(I j,I current,I twice_level,I moment) {
    const I shift=j*twice_level*U;
    const Big rhs=Big(j)*j*moment*U*U*U;
    auto passed=[&](I v) {
        return 2*v>=shift && Big(v)*(2*v-shift)*(2*v-shift)>=rhs;
    };
    if (!passed(current)) return current;
    I lo=shift/2,hi=current;
    while(lo<hi) {
        I mid=(lo+hi)/2;
        if(passed(mid)) hi=mid; else lo=mid+1;
    }
    return hi;
}
#include "certificate/head.hpp"
Row raw(I a,I n,I b,I c,I star) {
    static map<Five,Row> memo;
    Five key{a,n,b,c,star};
    auto found=memo.find(key);
    if(found!=memo.end()) return found->second;
    I r=a-1,d=n-b;
    Row out{};
    for(I j=1;j<=K;++j) {
        if(!d) out[j]=(min(j,n)*r+b)*U;
        else if(b==1) out[j]=min(j,n)*a*U;
        else out[j]=(a*n-r*max(I(0),b-j))*U;
    }
    if(d && b>1) {
        c=min({b,c,d});
        auto [e,k]=moments(a,d,c,star);
        I active=min(d,(a-1)*(star-b)/(a-2)),hits=min(2*active,r*b*(b-1));
        I total=min({e+hits,a*n*(b-1)/2-choose2(b),a*n*(star-1)/(2*r)-choose2(b)});
        require(total>=0);
        e=min(e,total);hits=min(hits,total);
        I dim=d+min(b,d+K+1);
        for(I z:std::set<I>{0,b/4,b/2,3*b/4,b}) {
            I T=z+d,M=z*z+d+2*total;
            I cubicMoment=z*z*z+d+6*e+k+3*hits+3*min(2*e,max(I(0),min(c,b-1)-1)*hits)+up(3*z*active,b);
            for(I j=1;j<=min(I(K),n);++j) {
                I v=variance(j,T,dim,M)+j*r*U;
                for(I y=-2*r;y<=r;++y) {
                    I m=4*cubicMoment+(4*r-4*y)*M+(y*y-4*r*y)*T+r*y*y*dim;
                    v=cubic(j,v,2*r+y,m);
                }
                out[j]=min(out[j],v+(b-z)*U);
            }
        }
    }
    if(d && b>1)out[1]=min(out[1],head(a,n,b,c));
    return memo[key]=out;
}
#include "certificate/improved.hpp"
Row caps(I a,I n,I cap) {
    if(!n) return {};
    I b=min(n,cap);
    require(b>0);
    static map<std::array<I,3>,Row> memo;
    std::array<I,3> key{a,n,b};
    auto found=memo.find(key);
    if(found!=memo.end()) return found->second;
    Row v=raw(a,n,b,b,n),old{};
    if(b>1) old=caps(a,n,b-1);
    for(I i=0;i<=K;++i) v[i]=min(n*U+local(a,i,n),max(v[i],old[i]));
    return memo[key]=v;
}

// Fraction-free double description.
using Mask=std::uint64_t;
using Wide=Big;
struct Ray {
  V x;
  Mask mask;
};
using Rays = vector<Ray>;
void intersect(Rays &rays, V row, unsigned idx) {
  require(idx < 64);
  I g = 0;
  for (I x : row)
    g = std::gcd(g, x);
  if (!g)
    return;
  for (I &x : row)
    x /= g;
  vector<std::pair<size_t, I>> pos, neg;
  Rays next;
  Mask bit = Mask(1) << idx;
  for (size_t i = 0; i < rays.size(); ++i) {
    Wide val = 0;
    for (size_t j = 0; j < row.size(); ++j)
      val += Wide(row[j]) * rays[i].x[j];
    I d = narrow(val);
    if (d > 0) {
      pos.emplace_back(i, d);
      next.push_back(rays[i]);
    } else if (d < 0)
      neg.emplace_back(i, -d);
    else
      next.push_back({rays[i].x, rays[i].mask | bit});
  }
  for (auto [a, pa] : pos)
    for (auto [b, nb] : neg) {
      Mask common = rays[a].mask & rays[b].mask;
      if (__builtin_popcountll(common) < int(row.size()) - 2)
        continue;
      bool adjacent = true;
      for (size_t i = 0; i < rays.size(); ++i)
        if (i != a && i != b && (rays[i].mask & common) == common) {
          adjacent = false;
          break;
        }
      if (!adjacent)
        continue;
      I factor = std::gcd(pa, nb);
      vector<Wide> temp(row.size());
      Wide div = 0;
      for (size_t i = 0; i < row.size(); ++i) {
        Wide x =
            Wide(pa / factor) * rays[b].x[i] + Wide(nb / factor) * rays[a].x[i];
        temp[i] = x;
        while (x) {
          Wide rem = div % x;
          div = x;
          x = rem;
        }
      }
      require(div > 0);
      V x;
      for (Wide value : temp)
        x.push_back(narrow(value / div));
      next.push_back({x, common | bit});
    }
  rays.swap(next);
}


#include "certificate/frontier.hpp"
#include "certificate/complement.hpp"
I tail_gap(I a,I n){return n>72?min(I(80),n/4):(K==6 && a==5?20:gap);}

const Points& profile(I a,I n,I b=aggregate,bool tail=false,I second=aggregate) {
    static map<Five,Points> memo;
    Five key{a,n,b,tail,second};
    auto found=memo.find(key);
    if(found!=memo.end()) return found->second;
    I r=a-1,d=n-b;
    if(b>0 && !d) {
        Row v{};
        for(I i=0;i<K;++i) v[i]=G*(i==0?b+r:(i<b?r:0));
        v[K]=n*G;
        return memo[key]={v};
    }
    bool ray=tail && b<0;
    map<V,I> rows;
    auto add=[&](I begin,I end,I coeff,I count,I rhs) {
        V w;
        for(I i=1;i<=K;++i) w.push_back(-coeff*U*max(I(0),min(i,end)-begin));
        if(ray) w.push_back(count); else rhs+=count*n;
        auto [it,inserted]=rows.emplace(w,rhs);
        if(!inserted) it->second=min(it->second,rhs);
    };
    if(ray) add(0,0,0,U,-n*U);
    for(I j=1;j<=K;++j) {
        add(0,j,1,U,tail?scaled(a,j):local(a,j,n));
        if(!tail) {
            add(0,j,1,0,(b>0?improved(a,n,b,b):improved_caps(a,n,n))[j]);
            if(j>n) add(j-1,j,1,0,0);
        }
    }
    add(0,K,1,a*U,0);
    if(b==diffuse) add(0,1,1,U,-tail_gap(a,n)*U);
    if(b>0) {
        I c=second>0?second:(tail?d:min(b,d));
        Row P=improved_caps(a,d,c),Q{};
        if(second>0){
            add(0,1,1,0,bordered_head(r,b,d,raw(a,d,c,c,d)[1]));
            Row exact=improved(a,d,c,c);
            for(I j=1;j<=K;++j)P[j]=min(P[j],exact[j]);
        }
        I edges=moments(a,d,c,d)[0],hits=tail?2*d:min(2*d,r*b*(b-1));
        I dim=tail?2*d:d+min(d,b-1);
        for(I j=1;j<=K;++j) {
            I upper=0;
            for(I i=1;i<=min(j,d);++i)
                upper=max(upper,variance(i,d,dim,d+2*(edges+hits)));
            upper=min(upper,P[j]);
            for(I g:{2,4,6,8,10,12,16,20,24,32}) {
                I v=0;
                for(I i=0;i<=min(j,d);++i)
                    v=max(v,(j-i)*g*(U/4)+P[i]-i*r*U+(i?up(4*hits*U,g):0));
                upper=min(upper,v);
            }
            if(tail && second>0 && d<=12)upper=min(upper,complement_caps(a,d,c)[j]);
            Q[j]=min(j*r*U+upper,contrast_prefix(r,j,P,hits*U*U));
            if(j<K) add(1,j+1,1,0,Q[j]);
            if(j>d+1) add(j-1,j,1,0,r*U);
            if(!tail) {
                add(0,j,1,0,border(Q[j],(b+r)*U+Q[j-1],up(d*U*U,b)));
                add(0,j,1,0,improved(a,n,b,c)[j]);
            }
        }
        add(0,1,-1,0,-(b+r)*U);
        if(tail) {
            require((b+r)*U>=Q[1]);
            add(0,1,1,0,border((b+r)*U,Q[1],up(d*U*U,b)));
        }
        if(second>0){
            require(!tail || b>=K);
            Row rem=improved_caps(a,d-c,c),pair=two_books(a,b,c);
            for(I j=1;j<=K;++j)add(0,j,1,0,join_prefix(j,pair,rem,d-c,4*(d-c)*U*U));
            add(0,2,-1,0,-(b+c+2*r)*U);
            add(1,2,-1,0,-(c+r)*U+root(up(c*U*U,b)));
            for(I j=1;j<K-1;++j)add(2,2+j,1,0,(r+2)*j*U+rem[j]);
            for(I j=3;j<=K;++j)add(0,j,1,0,(b+c+max(r*j+2,2*r+1+a*(j-2)))*U+rem[j]);
            if(b==c)add(0,1,1,0,(b+r+2)*U+rem[1]);
        }
    }
    unsigned dim=K+1+ray,idx=dim;
    Rays rays;
    for(unsigned i=0;i<dim;++i) {
        V x(dim);
        x[i]=1;
        rays.push_back({x,((Mask(1)<<dim)-1)^(Mask(1)<<i)});
    }
    for(auto& entry:rows) {
        V w=entry.first;
        w.push_back(entry.second);
        intersect(rays,w,idx++);
    }
    std::set<Row,std::greater<Row>> points;
    for(auto& v:rays) {
        I den=v.x.back(),sum=0,total=0;
        Row z{};
        for(int i=K-1;i>=0;--i) {
            sum+=v.x[i];total+=sum;
            if(den) z[i]=up(G*sum,den);
        }
        if(!den) {
            require(ray && total<=v.x[K]);
            continue;
        }
        z[K]=ray?G*v.x[K]/den:n*G;
        points.insert(z);
    }
    Points kept;
    for(auto& p:points) {
        bool dominated=false;
        for(auto& q:kept) {
            bool below=q[K]<=p[K];
            for(int i=0;i<K;++i) below&=p[i]<=q[i];
            if(below) { dominated=true;break; }
        }
        if(!dominated) kept.push_back(p);
    }
    require(!kept.empty());
    return memo[key]=std::move(kept);
}

bool angular(const Points& L,const Points& E,I order=0) {
 I den=order?order*G:0;
 if(den){for(auto& z:L)den=max(den,z[0]);for(auto& z:E)den=max(den,z[0]);}
    for(auto& l:L) for(auto& e:E) {
        I sum=0;
        for(int i=0;i<K;++i) {
            I x=l[K-1-i],y=e[i],delta=x+G-y;
            sum+=up(x+y+G+root(delta*delta+(den?up(4*y*G*(den-x),den):4*y*G)),2);
        }
        if(sum>l[K]+e[K]+target*(G/U)) return false;
    }
    return true;
}
#include "certificate/localized.hpp"
bool signed_bound(const Points& L,const Points& E,I hits) {
    if(hits<0) return false;
    I cost=up(4*hits*G*G*U,delta);
    for(auto& l:L) for(auto& e:E) {
        std::array<I,K> gaps;
        I slack=l[K]+e[K]+(target-K*U)*(G/U);
        for(int i=0;i<K;++i) {
            gaps[i]=std::abs(l[K-1-i]-e[i]);
            slack-=max(l[K-1-i],e[i]);
        }
        if(slack<0) return false;
        std::sort(gaps.begin(),gaps.end());
        I num=2*slack,squares=cost;
        for(I i=0;i<K;++i) {
            I v=gaps[i];
            num+=v;squares+=v*v;
            if(i==K-1 || num<=(i+1)*gaps[i+1]) {
                if(Big(num)*num<Big(i+1)*squares) return false;
                break;
            }
        }
    }
    return true;
}
bool one_book(I b,I defect) {
    I q=5*defect/4;
    for(I l=0;l<=q;++l) {
        I h=2*q-l;
        I p=delta-5*U;
        if(p<=0 || min(b*p-h*U,p*p-h*U*U)<0 || Big(b)*(b*p-h*U)*(p*p-h*U*U)<Big(l)*p*p*U) return false;
    }
    return true;
}
bool vertex_variance(I s,I m,bool tail) {
    I d=(m-6*K)*U+target;
    return m>=K && 5*d*d>=6*K*(s-1)*(m-K)*U*U && (!tail || 10*d>=6*K*(s-1)*U);
}
#include "certificate/recursive.hpp"
bool whole(I s,I m) {
    for(I b=1;b<=s;++b)
        if(!one_book(b,s-b) && raw(6,m,b,b,s)[K]>m*U+target &&
           (m>64 || recursive::book(m,s,b)[K]>m*U+target)) return false;
    return true;
}
V sizes(I a,I n,bool tail) {
    V v;
    I start=1;
    if(tail) {
        v.push_back(diffuse);
        I deficit=tail_gap(a,n);
        start=n-(deficit+2*a-6+up(4*(n-1),n-deficit-a));
    }
    for(I b=start;b<=n;++b) v.push_back(b);
    return v;
}

#include "certificate/rebate.hpp"

namespace higher { bool refine(I,I,I,I); }
map<string,I> counters; V firstgap;
bool check(I s,I t,bool st,bool tt,I star_high=0,I ambient=0,I exterior_high=0) {
    bool fin=!st && !tt;
    I m=s+t,component=(U+delta-6*U)/U;
    require(component>0);
    if(K>=5 && ((!tt && t<=(K==5?5:9)) || (!st && s<=(K==5?16:18)) ||
         (fin && m<=(K==5?29:38)) || (order_high && order_high<=(K==5?23:30))))return true;
    if(t==0 || (t==1 && K-1>=6) || 5*m*U<=target) {++counters["base"]; return true;}
    if(!st && vertex_variance(s,m,tt)) {++counters["variance"]; return true;}
    if(fin && whole(s,m)) {++counters["whole moments"]; return true;}
    if(tt && s<cut && s<=25) {
        I stop=t;
        while(!vertex_variance(s,s+stop,true)) ++stop;
        bool ok=true;
        for(I i=t;i<stop && ok;++i) ok=vertex_variance(s,s+i,false) || whole(s,s+i);
        if(ok) {++counters["finite tail subdivision"];return true;}
    }
    I energy=tt?-1:9*t;
    I n0=fin?m+3+I(facet_first):0;
    if(ambient)n0=n0?min(n0,ambient):ambient;
    if(order_high)n0=n0?min(n0,order_high-1):order_high-1;
    if(fin && (n0+1<=14 || K*(n0+1)*U<=m*U+target)){++counters["small order"];return true;}
    auto& L=profile(5,s,aggregate,st);
    auto& E=profile(6,t,aggregate,tt);
    if(angular(L,E,n0) || signed_bound(L,E,energy)) {++counters["aggregate"];return true;}
    ++counters["first book splits"];
    for(I b:sizes(5,s,st)) {
        I d=s-b;
        if(order_high && b+5>order_high)continue;
        if(b>0 && one_book(b,d)) continue;
        if(!facet_first && b>0 && !tt && (b>d+t+(d+t)/component || 5+d+t+(d+t)/component<order_low)){++counters["single spine"];continue;}
        auto& A=profile(5,s,b,st);
        I n1=(!facet_first && b>0 && !tt)?4+d+t+(d+t)/component:n0;if(n0)n1=min(n0,n1);
        if(angular(A,E,n1) || signed_bound(A,E,energy)) continue;
        for(I c:sizes(6,t,tt)) {
            if(order_high && c+5>order_high)continue;
            I limit=st?star_high:s;
            if(limit && c>0 && (c>limit || one_book(c,limit-c))) continue;
            if(fin) {
                bool all=true;
                for(I v=max(b,c);v<=min(s,max(b,c+1));++v)
                    if(raw(6,m,v,v,s)[K]>m*U+target) {all=false; break;}
                if(all) continue;
            }
            auto& B=profile(6,t,c,tt);
            I ord=n1;
            if(limit && c>0 && !facet_first){
                I u=limit+t-c,N=4+u+u/component;
                ord=ord?min(ord,N):N;
            }
            if(!facet_first && b>0 && c>0 && c>d){
               I u=d+t-c; // t-c is the exact defect even on the high-head ray.
               I n=10+u+u/component;
               if(n<max(b,c)+5 || n<order_low || K*n*U<=m*U+target){++counters["support"];continue;}
               ord=ord?min(ord,n-1):n-1;
            }
            if(angular(A,B,ord)) {++counters["first angular"];continue;}
            I shadow_order=!tt?c+5+2*(t-c):(exterior_high && c>0?exterior_high+5+t-c:0);
            if(shadow_order && localized(A,B,shadow_order)){++counters["shadow"];continue;}
            I h=energy;
            if(!tt && b>0) {
                I hits=min(3*t,2*min(d,t)+d*c),y=hits/t,r=hits%t;
                h=t*y*(6-y)+r*(5-2*y);
            }
            if(signed_bound(A,B,h)) {++counters["first signed"];continue;}
            if(!tt && rebated(A,B,h,c+5+2*(t-c))){++counters["rebate"];continue;}
            if(K==6 && tt && c>=K && 0<t-c && t-c<=12){
                bool paid=true;
                for(I q=1;q<=min(c,t-c) && paid;++q){
                    auto &pts=profile(6,t,c,true,q);
                    paid=angular(A,pts,ord) || (shadow_order && localized(A,pts,shadow_order));
                }
                if(paid)continue;
            }
            if(fin && higher::refine(s,t,b,c))continue;
            if (firstgap.empty()) firstgap={s,t,b,c};
            return false;
        }
    }
    return true;
}
#include "certificate/double_peel.hpp"
#include "certificate/geometry.hpp"
#include "certificate/sieve.hpp"
#include "certificate/peel.hpp"

namespace higher {
bool refine(I s,I t,I b,I c) {
    for(I i=0;i<5;++i)for(I j=0;j<2;++j){
        V missed;
        for(I p=I(s>b);p<=min(b,s-b) && missed.empty();++p){
            if(peel::paid(s,t,b,c,i,j,p))continue;
            for(I q=I(t>c);q<=min(c,t-c);++q)
                if(geometry::branch(s,t,b,c,i,p,q,j)=="unpaid"){
                    missed={s,t,b,c,i,j,p,q};break;
                }
        }
        if(!missed.empty() && !(s+t<=52 && sieve::candidates(s,t,b,c,i,j))){
            firstgap=missed;return false;
        }
    }
    return true;
}
}
#include "certificate/rectangles.hpp"
int main(int argc,char** argv){
    require(argc==4 || argc==5 || argc==6);
    bool degree=argc==5 && string(argv[4])=="degree";
    bool mass=argc==5 && string(argv[4])=="mass";
    facet_first=mass || degree || (argc==5 && string(argv[4])=="facets");
    bool bounded_order=argc==5 && string(argv[4])=="order";
    bool near=argc==5 && string(argv[4])=="near";
    bool cell=argc==6 && string(argv[4])=="cell";
    require(argc==4 || facet_first || bounded_order || near || cell);
    if(K==6)error[5]=0;
    error[K]=std::stoi(argv[1]);
    require(error[K]>=0 && error[K]<U);
    target=scaled(6,K);delta=target-scaled(6,K-1);
    int from=std::stoi(argv[2]),to=std::stoi(argv[3]);
    require(1<=from && to<=cut && (cell || from<=to));
    geometry::attainment();
    for(I j=0;j<=K;++j){
        require(scaled(6,j)+scaled(6,K-j)<=target);
        require(scaled(6,j)-5*j*U<=target-5*K*U);
    }
    if(cell){
        require(error[K]==0 && to>=1 && from<cut && to<cut);
        order_low=order_high=std::stoi(argv[5]);
        require(order_low>=15 && (from+to)*U+target<K*order_low*U && 6*(from+to)<=from*order_low);
        I b=K==5?10:6,c=K==5?4:10,p=K==5?9:6,q=K==5?4:3,level=0;
        auto &L=profile(5,from,b,false,p),&E=profile(6,to,c,false,q);
        I den=(order_low-1)*G,budget=(from+to)*G+target*(G/U);
        for(auto& l:L)for(auto& e:E){
            I sum=0;
            for(I h=0;h<K;++h){
                I x=l[K-1-h],y=e[h],g=x+G-y;
                sum+=up(x+y+G+root(g*g+up(4*y*G*(den-x),den)),2);
            }
            level=max(level,sum);
        }
        require(level<=budget);
        std::cout<<"rank "<<K<<" angular product "<<L.size()*E.size()<<" maximum "<<level<<" budget "<<budget<<'\n';
        bool paid=check(from,to,false,false);
        std::cout<<"rank "<<K<<" order "<<order_low<<(paid?" paid":" unresolved");
        if(!paid){require(firstgap.size()==8);for(I label:firstgap)std::cout<<" "<<label;}
        std::cout<<std::endl;
        return 0;
    }
    if(degree){
        require(error[K]==0 && from==1);
        for(I s=1;s<=to;++s){
            for(I m=s;!vertex_variance(s,m,true);++m)
                require(check(s,m-s,false,false));
        }
        std::cout<<"rank "<<K<<" every maximum vertex degree through "<<to<<std::endl;
        return 0;
    }
    if(near){
        require(error[K]==0 && from==1);
        I mass_limit=K==4?19:(K==5?29:38);
        require(to<=mass_limit);
        for(I t=1;t<=to;++t)for(I s=1;s<=cut;++s){
            bool st=s==cut;
            if(!st && s+t<=mass_limit)continue;
            const auto& L=profile(5,s,aggregate,st);
            for(I c=1;c<=t;++c){
                const auto& E=profile(6,t,c);
                I N=c+5+2*(t-c);
                if(localized(L,E,N) || signed_bound(L,E,9*t) || rebated(L,E,9*t,N))continue;
                for(I b:sizes(5,s,st)){
                    const auto& A=profile(5,s,b,st);
                    require(localized(A,E,N) || signed_bound(A,E,9*t) || rebated(A,E,9*t,N));
                }
            }
        }
        std::cout<<"rank "<<K<<" every star with exterior count through "<<to<<std::endl;
        return 0;
    }
    if(bounded_order){
        require(error[K]==0 && from==15);
        I checked=0;
        for(I m=from-4;m<K*to-target/U;++m)for(I s=up(6*m,to);s<=m;++s){
            I low=max({I(from),up(6*m,s),(m+target/U)/K+1});
            I high=min(I(to),m+4);
            if(low>high)continue;
            ++checked;order_low=low;order_high=high;
            if(check(s,m-s,false,false))continue;
            for(I n=low;n<=high;++n){
                order_low=order_high=n;
                if(!check(s,m-s,false,false))throw std::runtime_error("open order "+std::to_string(n)+" m "+std::to_string(m)+" star "+std::to_string(s));
            }
        }
        std::cout<<"rank "<<K<<" every supporting order through "<<to<<" count cells "<<checked<<std::endl;
        return 0;
    }
    if(facet_first){
        require(error[K]==0 && from==1);
        for(I m=1;m<=to;++m){
            for(I s=1;s<=m;++s)if(!check(s,m-s,false,false)){
                if(mass)throw std::runtime_error("open mass "+std::to_string(m)+" star "+std::to_string(s));
                std::cout<<"rank "<<K<<" every facet count through "<<m-1<<" first open m "<<m<<" star "<<s<<std::endl;
                return 0;
            }
        }
        if(mass){std::cout<<"rank "<<K<<" every facet count through "<<to<<std::endl;return 0;}
        throw std::runtime_error("increase facet-count search horizon");
    }
    for(I s=from;s<=to;++s){
        std::cout<<"rank "<<K<<" excess64 "<<error[K]<<" star "<<s<<" open";
        for(I t=0;t<=cut;++t){
            if(check(s,t,s==cut,t==cut))continue;
            if(t==cut && s<cut){
                I u=t;
                while(!vertex_variance(s,s+u,true) && check(s,u,false,false))++u;
                if(vertex_variance(s,s+u,true))continue;
            }
            if(s<cut && t<cut && finite_orders(s,t))continue;
            if((s==cut || t==cut) && split_terminal(s,t))continue;
            if(error[K])throw std::runtime_error("open upper star "+std::to_string(s)+" exterior "+std::to_string(t));
            std::cout<<" "<<t;
        }
        std::cout<<std::endl;
    }
}
