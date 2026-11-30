// Signed moment envelopes at fixed degree and book length.
namespace frontier {
using Caps=std::map<I,I>;
I cube_cap(I n,I edges,I positives,I cube){
    I q=2*edges/n,extra=2*edges%n;
    I wedges=n*choose2(q)+extra*q;
    return min({cube,positives,2*positives-2*wedges+8*(choose2(n)-edges)});
}
Caps first(I a,I n,I b,I star);
Caps envelope(I a,I n,I cap,I star){
    if(!n)return {{0,0}};
    static std::map<Four,Caps> memo;
    Four key{a,n,cap,star};auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    Caps out;
    for(I b=1;b<=min(n,cap);++b)for(auto [e,v]:first(a,n,b,star)){
        auto [p,new_entry]=out.emplace(e,v);
        if(!new_entry)p->second=max(v,p->second);
    }
    return memo[key]=out;
}
Caps first(I a,I n,I b,I star){
    if(b==1)return {{0,0}};
    I d=n-b,base=choose2(b);
    I max_edges=min(a*n*(b-1)/2,a*n*(star-1)/(2*(a-1)));
    Caps out;
    for(auto [edges,cube]:envelope(a,d,b,star)){
        I high=min({2*d,(a-1)*b*(b-1),2*((a-1)*(star-b)/(a-2)),max_edges-base-edges});
        for(I h=0;h<=high;++h){
            I e=base+edges+h;
            I val=b*(b-1)*(b-2)+cube+3*min(2*edges,(b-2)*h)-6*max(I(0),h-d);
            val=cube_cap(n,e,2*(b-2)*e,val);
            auto [p,new_entry]=out.emplace(e,val);
            if(!new_entry)p->second=max(val,p->second);
        }
    }
    return out;
}
} // namespace frontier
