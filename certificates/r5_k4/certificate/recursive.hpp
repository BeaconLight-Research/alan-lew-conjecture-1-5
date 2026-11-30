namespace recursive {
Row book(I,I,I);
Row caps(I m,I deg,I maximum) {
    if(!m)return {};
    I b=min({m,deg,maximum});
    static map<std::array<I,3>,Row> memo;
    std::array<I,3> key{m,deg,b};
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    Row old{};
    if(b>1)old=caps(m,deg,b-1);
    Row row=book(m,deg,b);
    for(I j=1;j<=K;++j)row[j]=min(m*U+local(6,j,m),max(old[j],row[j]));
    return memo[key]=row;
}
Row book(I m,I degree,I b) {
    static map<std::array<I,3>,Row> memo;
    std::array<I,3> key{m,degree,b};
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    Row out=raw(6,m,b,b,degree);
    I d=m-b;
    if(d && b>1) {
        Row R=caps(d,degree,b),comp{};
        I q=min(d,5*(degree-b)/4),hits=min(2*q,5*b*(b-1));
        out[1]=min(out[1],bordered_head(5,b,q,R[1]));
        for(I j=1;j<=K;++j)comp[j]=contrast_prefix(5,j,R,hits*U*U);
        for(I j=2;j<=K;++j){
            out[j]=min(out[j],border(comp[j],(b+5)*U+comp[j-1],up(q*U*U,b)));
            auto paid=[&](I x){
                I gap=x-out[j-1]-5*U;
                if(gap<=0)return false;
                for(I single=0;single<=q;++single){
                    I mass=min(hits,2*q-single)*b-single;
                    I a=(x-R[j])*b*gap-mass*U*U,h=(x-(b+5)*U-R[j-1])*b*gap-mass*U*U;
                    if(min(a,h)<0 || Big(a)*h<Big(single)*b*gap*gap*U*U)return false;
                }
                return true;
            };
            if(paid(out[j])){
                I lo=out[j-1]+5*U-1,hi=out[j];
                while(hi-lo>1){
                    I mid=(lo+hi)/2;
                    if(paid(mid))hi=mid;else lo=mid;
                }
                out[j]=hi;
            }
        }
    }
    return memo[key]=out;
}
}
