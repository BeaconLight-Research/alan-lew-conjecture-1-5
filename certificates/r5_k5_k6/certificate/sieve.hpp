namespace sieve {
I balanced(I hits,I bins) {
    return bins ? bins*choose2(hits/bins)+(hits%bins)*(hits/bins) : 0;
}
bool cubic(I m,I e,I c,I x) {
    I trace=6*m, square=36*m+2*e, third=216*m+36*e+c;
    Big diff=K*square-x*x;
    return K*square<=trace*x &&
        (Big(x)*x*x-K*K*third)*(trace-x)+diff*diff>=0;
}
bool candidates(I s,I t,I b,I c,I i,I j) {
    I m=s+t,goal=target/U,a=s-b,e=t-c,spare=a-c-j;
    require(m>K && 6*m>m+goal);
    I n=max({order_low,(m+goal)/K+1,b+5,c+j+5});
    if((i && spare<0) || (j && (!a || i==4)))return true;
    if(i>=2 && !spare && a+e-j)return true;
    if(i==4 && spare<=1 && a+e-j>=2 && b+c+j>=2)return true;
    I marked=i<3?0:(i==3?2:min(2*c,b+c));
    I left=a+j*(c-1);
    if(i==4)left=min(left,4*spare/3);
    I h0=min(6*c,marked+left),h1=min(6*e,2*min(e,a)+a*min(c,e));
    I degree=min(s,max(b,c+1)), shadow=degree*(6*m-5*n+24)/2;
    I dev=m+goal-6*K,need=m*dev*dev/(2*K*(m-K))+1;
    auto L=frontier::first(5,s,b,s),E=frontier::first(6,t,c,min(s,t));
    for(auto [es,cs]:L)for(auto [et,ct]:E) {
        I base=es+et;
        I cap=min({h0+h1,6*t,a*c+2*min(a,t),shadow-base});
        for(I h=max(I(0),need-base);h<=cap;++h){
            I rows=min(h/c*choose2(c)+choose2(h%c),et-((j||i==4)?0:choose2(c)));
            if(balanced(h,s)>rows)continue;
            I col=std::numeric_limits<I>::max();
            for(I l=max(I(0),h-h1);l<=min(h0,h);++l)
                col=min(col,balanced(l,c)+balanced(h-l,e));
            if(col>es)continue;
            I edges=base+h;
            I upper=frontier::cube_cap(m,edges,2*(degree-2)*edges,cs+ct+6*(rows-col));
            if(!cubic(m,edges,upper,m+goal))return false;
        }
    }
    return true;
}
}
