namespace double_peel {
bool pays(I s,I t,I b,I c,I i,I p,I q,I j) {
    if(s+t>70)return false;
    I goal=(s+t)*U+target;
    for(I extra=(i==4?0:j);extra<=(i==4?1:j);++extra){
        I length=c+extra;
        if(length>s)continue;
        I outsiders=s+t-length,active=min(outsiders,5*(s-length)/4);
        if(i<=2)active=min(active,outsiders-b);
        Row rem=recursive::caps(outsiders,s,max(b,q+1));
        bool ok=true;
        for(I ell=0;ell<=active;++ell){
            I energy=(2*active-ell)*length-ell;
            I correction=up(energy*U*U,length*(delta-5*U));
            if(border(rem[K],(length+5)*U+rem[K-1],up(ell*U*U,length))+correction>goal){ok=false;break;}
        }
        if(ok)continue;
        if(i>2)return false;
        I u=outsiders-b,h1=min(u,5*(s-b)/4),h2=min(u,active);
        rem=recursive::caps(u,s,max({I(1),p,q+1}));
        I distinct=i<=1?min(u,h1+h2):h1+h2;
        for(I x=0;x<=h1;++x){
            I a=border(rem[K],(b+5)*U+rem[K-1],up(x*U*U,b));
            I d=border(rem[K-1],(b+5)*U+rem[K-2],up(x*U*U,b));
            for(I y=0;y<=min(h2,distinct-x);++y){
                I mass=(2*distinct-x-y)*b*length-x*length-y*b;
                I correction=up(mass*U*U,b*length*(delta-5*U));
                if(border(a,(length+5)*U+d,up(y*U*U,length))+correction>goal)return false;
            }
        }
    }
    return true;
}
}
