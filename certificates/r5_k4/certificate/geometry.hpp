namespace geometry {
void attainment(){
    map<V,map<I,I>> incidence;
    I m=0;
    for(I a=4;a<5+K;++a)for(I b=a+1;b<5+K;++b){
        V f{0,1,2,3,a,b};
        for(I j=0;j<6;++j){
            V r=f;r.erase(r.begin()+j);
            incidence[r][m]=j%2?-1:1;
        }
        ++m;
    }
    V shift(m);
    vector<map<I,I>> graph;
    for(const auto& [r,row]:incidence){
        if(r[0]==0 && r[1]==1 && r[2]==2 && r[3]==3)graph.push_back(row);
        else{
            require(row.size()==1);
            auto [e,x]=*row.begin();shift[e]+=x*x;
        }
    }
    require(shift==V(m,4) && I(graph.size())==K+1);
    for(I i=0;i<=K;++i)for(I j=0;j<=K;++j){
        I dot=0;
        for(auto [e,v]:graph[i]){
            auto it=graph[j].find(e);
            if(it!=graph[j].end())dot+=v*it->second;
        }
        require(dot==(i==j?K:-1));
    }
    require(K*(K+5)-m==5*K+choose2(K));
    std::cout<<"attained "<<K<<" facets "<<m<<" excess "<<(5*K+choose2(K))<<'\n';
}
I ordinary(I star,I out,I overlap,bool bridge,bool saturated){
    if(star+out==0)return bridge || overlap>=3?0:-1000;
    static map<Five,I> memo;
    Five key{star,out,overlap,bridge,saturated};
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    I best=-1000;
    for(I x=0;x<=star;++x)for(I y=0;y<=out;++y){
        I n=x+y;
        if(!n)continue;
        for(I mark=1;mark<=3;++mark){
            if(n-1+(mark==3?4:2)<(U+delta-6*U)/U+1)continue;
            I need=mark==3?8-(saturated?0:overlap):4;
            if(mark==2 && x)++need;
            if(need<=n+5)best=max(best,n+5-need+ordinary(star-x,out-y,overlap,bridge || mark==3,saturated));
        }
    }
    return memo[key]=best;
}
bool direct(const Points& L,const Points& E,I h,I m){
    for(auto& l:L)for(auto& e:E){
        std::array<I,K> gaps;
        I slack=(m*U+target)*(G/U);
        for(I i=0;i<K;++i){
            I x=l[K-1-i]+G,y=e[i];slack-=max(x,y);gaps[i]=std::abs(x-y);
        }
        if(slack<0)return false;
        std::sort(gaps.begin(),gaps.end());
        I num=2*slack,squares=4*h*G*G;
        for(I j=0;j<K;++j){
            num+=gaps[j];squares+=gaps[j]*gaps[j];
            if(j==K-1 || num<=(j+1)*gaps[j+1]){
                if(Big(num)*num<Big(j+1)*squares)return false;
                break;
            }
        }
    }
    return true;
}
string branch(I s,I t,I b,I c,I i,I p,I q,I extra){
    I a=s-b,e=t-c,C=c+extra,spare=s-b-C,u=a+e-extra;
    if((extra && (!a || i==4)) || (i && spare<0))return "degree";
    if(i>=2 && !spare && u)return "disconnected";
    if(i==4 && spare<=1 && u>=2)return "rank-one cut";
    I n=facet_first?s+t+5:min(s+t+4,10-i+(i==4?min(b,C):0)+ordinary(a-extra,e,i,false,i>0 && spare==0));
    if (i==4 && !facet_first)
        n=min(n,6+min(b,C)+u+min(u,spare));
    if(n<max({order_low,((s+t)*U+target)/(K*U)+1,b+5,C+5}))return "support";
    I central=i<3?0:(i==3?2:min(2*c,b+c));
    I other=a+(extra?c-1:0);
    if(i==4)other=min(other,4*spare/3);
    I hits=min({6*t,2*min(a,t)+a*c,central+other+min(6*e,2*e+a*min(c,e))});
    const auto &L=profile(5,s,b,false,p),&E=profile(6,t,c,false,q);
    
    if(order_high)n=min(n,order_high);
    if(angular(L,E,n-1))return "angular";
    I limited=min(hits,3*t),v=limited/t,r=limited%t;
    if(signed_bound(L,E,t*v*(6-v)+r*(5-2*v)))return "signed";
    if(direct(L,E,hits,s+t))return "direct";
    return double_peel::pays(s,t,b,c,i,p,q,extra)?"exterior peel":"unpaid";
}
} // namespace geometry
