Row improved_caps(I,I,I);
Row pair_caps(I,I,I,I);
Row improved(I a,I n,I b,I c) {
    static map<Four,Row> cache;
    Four key{a,n,b,c};
    auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    Row out=raw(a,n,b,c,n),comp{};
    I d=n-b,r=a-1;
    if(d && b>1) {
        Row rem=improved_caps(a,d,min(c,d));
        I hits=min(2*d,r*b*(b-1));
        for(I j=1;j<=K;++j){
            comp[j]=contrast_prefix(r,j,rem,hits*U*U);
            out[j]=min(out[j],border(comp[j],(b+r)*U+comp[j-1],up(d*U*U,b)));
        }
        out[1]=min(out[1],bordered_head(r,b,d,rem[1]));
        if(n<=76){Row pair=pair_caps(a,n,b,min(d,c));for(I j=1;j<=K;++j)out[j]=min(out[j],pair[j]);}
    }
    return cache[key]=out;
}
Row improved_caps(I a,I n,I c) {
    if(!n)return {};
    c=min(n,c);
    static map<std::array<I,3>,Row> cache;
    std::array<I,3> key{a,n,c};
    auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    Row out=improved(a,n,c,c),old{};
    if(c>1)old=improved_caps(a,n,c-1);
    for(I j=1;j<=K;++j)out[j]=min(n*U+local(a,j,n),max(old[j],out[j]));
    return cache[key]=out;
}
I join_prefix(I j,const Row& left,const Row& right,I count,I cost) {
    I top=min(j,count),base=left[j],square=4*cost,total=0;
    V gaps;
    for(I i=1;i<=top;++i){
        I slope=right[i]-right[i-1]-left[j-i+1]+left[j-i];
        base+=max(slope,I(0));gaps.push_back(std::abs(slope));
    }
    std::sort(gaps.begin(),gaps.end());
    for(I i=1;i<=top;++i){
        I g=gaps[i-1];square+=g*g;total+=g;
        if(i==top || square<=i*gaps[i]*gaps[i])
            return base+up(root(i*square)-total,2);
    }
    return base;
}
Row two_books(I a,I b,I c) {
    I r=a-1;
    V slots(b+c,r);slots[0]+=b;slots[1]+=c;
    Row out{};
    I sum=0;
    for(I j=1;j<=K;++j){
        if(j>=b+c){out[j]=a*(b+c)*U;continue;}
        sum+=slots[j-1];
        I graph=b+c+2*r+1+max(I(0),j-2)*a;
        out[j]=max(sum+2,graph)*U;
        if(j==1)out[j]=min(out[j],bordered_head(r,b,c,(c+r)*U));
    }
    return out;
}

Row pair_caps(I a,I n,I b,I p) {
    static map<Four,Row> memo;
    Four key{a,n,b,p};
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    I u=n-b-p;
    Row rem=improved_caps(a,u,p),pair=two_books(a,b,p),out{};
    if(p>1)out=pair_caps(a,n,b,p-1);
    for(I j=1;j<=K;++j)out[j]=max(out[j],join_prefix(j,pair,rem,u,4*u*U*U));
    return memo[key]=out;
}
