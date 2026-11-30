using Band=std::pair<I,I>;
vector<Band> bands(I n) {
    if(n<cut)return {{n,n}};
    V cuts{72,88,104,128,160,192,224,256,320};
    vector<Band> out;
    for(size_t i=0;i<cuts.size();++i)
        out.push_back({cuts[i],i+1<cuts.size()?cuts[i+1]-1:0});
    return out;
}
bool rectangle(I a,I A,I b,I D) {
    I ambient=A?8*A+3:0;
    if(A && D)ambient=min(ambient,A+D+3);
    if(A && b>=8*A)return true;
    if(check(a,b,a>=cut,b>=cut,A,ambient,D))return true;
    if(A>a && (!D || A-a>=D-b)){
        I mid=(a+A)/2;
        return rectangle(a,mid,b,D) && rectangle(mid+1,A,b,D);
    }
    if(D>b){
        I mid=(b+D)/2;
        return rectangle(a,A,b,mid) && rectangle(a,A,mid+1,D);
    }
    if(A>a){
        I mid=(a+A)/2;
        return rectangle(a,mid,b,D) && rectangle(mid+1,A,b,D);
    }
    if((A==a && a>=cut && a<=144) || (D==b && b>=cut && b<=144))
        return check(a,b,a>=cut && (!A || a>144),b>=cut && (!D || b>144),A,ambient,D);
    return false;
}
bool split_terminal(I s,I t) {
    for(auto [a,A]:bands(s))for(auto [b,D]:bands(t))
        if(!rectangle(a,A,b,D))return false;
    return true;
}
bool cover_orders(I s,I t,I low,I high) {
    if(low>high)return true;
    order_low=low;order_high=high;
    if(check(s,t,false,false))return true;
    if(low==high)return false;
    I mid=(low+high)/2;
    return cover_orders(s,t,low,mid) && cover_orders(s,t,mid+1,high);
}
bool finite_orders(I s,I t) {
    I low=order_low,high=order_high,m=s+t;
    bool ok=cover_orders(s,t,max({low,up(6*m,s),(m+target/U)/K+1}),m+4);
    order_low=low;order_high=high;
    return ok;
}
