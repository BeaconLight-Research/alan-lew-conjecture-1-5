// Complete a square against the missing boundary in the signed Schur pencil.
bool rebated(const Points& L,const Points& E,I H,I N){
    if(H<0)return false;
    for(I discount: {2,1,3,4,5,6,8}){
        I den=16,extra=up(N*discount*discount*G,den*den);
        I cost=up(4*H*G*G*U*(den-discount)*(den-discount),delta*den*den);
        bool ok=true;
        for(const Row& l:L){
            for(const Row& e:E){
                std::array<I,K> gaps;I slack=l[K]+e[K]+(target-K*U)*(G/U);
                for(int j=0;j<K;++j){
                    I x=l[K-1-j]+extra,y=e[j];
                    gaps[j]=std::abs(x-y);slack-=max(x,y);
                }
                if(slack<0){ok=false;break;}
                std::sort(gaps.begin(),gaps.end());
                I num=2*slack,sq=cost;
                for(int j=0;j<K;++j){
                    num+=gaps[j];sq+=gaps[j]*gaps[j];
                    if(j==K-1 || num<=(j+1)*gaps[j+1]){
                        if(Big(num)*num<Big(j+1)*sq)ok=false;
                        break;
                    }
                }
                if(!ok)break;
            }
            if(!ok)break;
        }
        if(ok)return true;
    }
    return false;
}
