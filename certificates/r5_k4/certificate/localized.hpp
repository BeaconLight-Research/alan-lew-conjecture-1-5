// Bound the norm of the missing boundary on the support of the exterior family.
bool localized(const Points& link,const Points& exterior,I order) {
    const I n=order*G;
    I top=0;
    for(const Row& e:exterior)top=max(top,e[0]);
    for(I offset:{16,24,12,32,8,48,6,64,4}){
        I ambient=max(n+offset*G,top);
        bool paid=true;
        for(const Row& l:link){
            for(const Row& e:exterior){
                I total=0;
                for(I i=0;i<K;++i){
                    I x=l[K-1-i],y=e[i];
                    I d=min(x,ambient*x/(n+x));
                    I gap=d+G-y;
                    I rad=gap*gap+up(4*y*G*(ambient-d),ambient);
                    total+=x-d+up(d+y+G+root(rad),2);
                }
                if(total>l[K]+e[K]+target*(G/U)){paid=false;break;}
            }
            if(!paid)break;
        }
        if(paid)return true;
    }
    return false;
}
