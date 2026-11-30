Row complement_caps(I width,I d,I p) {
    using Key=std::array<I,3>;
    static map<Key,Row> cache;
    Key key{width,d,p};
    auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    I r=width-1,dim=2*d,T=r*dim+d;
    Row out{};
    for(auto [e,acube]:frontier::first(width,d,p,d))for(I h=0;h<=2*d;++h){
        I square=d+2*(e+h),cube=d+6*e+acube+3*h+3*min(2*e,(p-1)*h);
        I Q=r*r*dim+2*r*d+square,C=r*r*r*dim+3*r*r*d+3*r*square+cube;
        for(I i=1;i<=min(K,d);++i){
            I hi=variance(i,d,dim,square)+r*i*U;
            I lo=max(out[i]+r*i*U,i*T*U/dim);
            auto paid=[&](I x){
                if(x>=T*U)return true;
                Big shift=Big(i)*Q*U*U-Big(x)*x;
                return i*Q*U<=T*x &&
                    (Big(x)*x*x-Big(i)*i*C*U*U*U)*(T*U-x)+shift*shift>=0;
            };
            if(lo<hi && !paid(lo)){
                while(hi-lo>1){
                    I mid=(lo+hi)/2;
                    if(paid(mid))hi=mid;else lo=mid;
                }
            }else hi=min(lo,hi);
            out[i]=max(out[i],hi-r*i*U);
        }
    }
    for(I j=1;j<=K;++j)out[j]=max(out[j],out[j-1]);
    return cache[key]=out;
}
