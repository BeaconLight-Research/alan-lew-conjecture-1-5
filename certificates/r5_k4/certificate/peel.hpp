namespace peel {
I prefix(I n,I j) {
    return j?min(6*n*U,n*U+scaled(6,j)):0;
}
bool cut(I low,I high,I h,I r) {
    if(!h)return true;
    I budget=(low+high)*U+target;
    Row slack{};
    for(I j=0;j<=K;++j)slack[j]=budget-prefix(low,j)-prefix(high,K-j);
    I least=*std::min_element(slack.begin(),slack.end());
    if(least>=0 && least*least>=min(r,K)*h*U*U)return true;
    Big prev=1,cur=slack[0];
    for(I j=0;j<K;++j){
        if(cur<=0)return false;
        Big next=slack[j+1]*cur-prev*min({r,j+1,K-j})*h*U*U;
        prev=cur;cur=next;
    }
    return cur>=0;
}
I active(I s,I t,I b,I c,I i,I j) {
    static map<std::array<I,6>,I> memo;
    std::array<I,6> key{s,t,b,c,i,j};
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    I a=s-b;
    for(I u4=min(a+t,5*a/4);u4>=0;--u4){
        I left=a+t-u4, cap=5*a-4*u4;
        for(I u3=0;u3<=min(left,cap/3);++u3)
        for(I u2=0;u2<=min(left-u3,(cap-3*u3)/2);++u2)
        for(I u1=0;u1<=min(left-u3-u2,cap-3*u3-2*u2);++u1){
            std::array<I,6> levels{left-u1-u2-u3,u1,u2,u3,u4,b};
            if(levels[0]>t || levels[i]+levels[i+1]<c || (j && !levels[i+1]))continue;
            I low=0;bool paid=false;
            for(I z=0;z<5;++z){
                low+=levels[z];
                if(low && !levels[z]){paid=true;break;}
                if(z<4 && levels[z] && cut(low,s+t-low,
                   levels[z]*min(levels[z+1],(6-z)*(5-z)),min(levels[z],levels[z+1]))){
                    paid=true;break;
                }
            }
            if(!paid)return memo[key]=u4;
        }
    }
    return memo[key]=-1;
}
bool paid(I s,I t,I b,I c,I i,I j,I p){
    I q=active(s,t,b,c,i,j),n=s+t-b,degree=min(s,max(p,c+1));
    if(q<0)return true;
    Row r{};
    for(I v=max({I(1),p,c});v<=degree;++v){
        auto caps=raw(6,n,v,v,s);
        for(I h=K-1;h<=K;++h)r[h]=max(r[h],caps[h]);
    }
    for(I h=K-1;h<=K;++h)r[h]=min(r[h],prefix(n,h));
    for(I singles=0;singles<=q;++singles){
        I corr=up((2*q-singles)*U*U,delta-5*U),budget=(s+t)*U+target;
        I x=budget-r[K]-corr,y=budget-(b+5)*U-r[K-1]-corr;
        if(min(x,y)<0 || Big(b)*x*y<singles*U*U)return false;
    }
    return true;
}
}
