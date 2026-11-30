// Bounds on a book bordered by its outsiders, in units of 1/64.
I bordered_head(I r,I b,I d,I outside) {
    I result=0;
    for(I singles:std::set<I>{0,d,max(I(0),d-r)}) {
        I norm=min(2*d-singles,d+r);
        I lo=max((r+b)*U,outside)-1,hi=lo+1+(2*d+1)*U;
        while(hi-lo>1) {
            I point=(hi+lo)/2,a=point-r*U,g=a-b*U;
            if(g>=0 && Big(point-outside)*a*g>=Big(norm)*U*U*g+Big(singles)*U*U*U)hi=point;
            else lo=point;
        }
        if(hi==(r+b)*U && (hi-outside)*(hi-r*U)<norm*U*U)
            hi=border(outside,r*U,norm*U*U);
        result=max(result,hi);
    }
    return result;
}
I head(I,I,I,I);
I head_cap(I a,I n,I maximum) {
    if(!n)return 0;
    static map<std::array<I,3>,I> cache;
    I c=min(n,maximum);
    std::array<I,3> key{a,n,c};
    auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    return cache[key]=max(head(a,n,c,c),c>1?head_cap(a,n,c-1):0);
}
I head(I a,I n,I b,I c) {
    if(n==b || b==1)return (b+a-1)*U;
    return bordered_head(a-1,b,n-b,head_cap(a,n-b,c));
}
I contrast_prefix(I r,I j,const Row& caps,I cost) {
    V gaps;
    I base=j*r*U;
    for(I i=1;i<=j;++i) {
        I v=caps[i]-caps[i-1]-r*U;
        gaps.push_back(std::abs(v));base+=max(I(0),v);
    }
    std::sort(gaps.begin(),gaps.end());
    I square=4*cost,total=0;
    for(I i=1;i<=j;++i) {
        I g=gaps[i-1];square+=g*g;total+=g;
        if(i==j || square<=i*gaps[i]*gaps[i])
            return base+up(root(i*square)-total,2);
    }
    throw std::runtime_error("empty contrast allocation");
}
