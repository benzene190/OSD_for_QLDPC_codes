int fixed_test(int seed){
    Basis b;List L;b.make(orders[seed]);L.make(b,true);L.compress();
    for(int k=0;k<N;k++)assert(L.keep[k]==masks[seed][k]-'0');
    int hit[N]={};
    cout<<"order,w,classes,kept,both_correct,full_only,cert_only,both_wrong,top100_bound,plus100_lost,plus100_gain,plus100_vs_full_loss,plus100_vs_full_gain,eval6full,rescued_of_full_only\n";
    M projection[144];int label[144];
    for(int j=0;j<144;j++){projection[j]=b.solve(hz[j]);label[j]=logq[j]^b.logical(projection[j]);}
    int score[N];
    for(int w=0;w<=3;w++){
        ll counts[4]={},lost=0,gain=0,fl=0,fg=0,tot=0,orig=0;
        auto check=[&](int x,int y,int z){
            int target=0;M u=0,s=0;
            for(int j:{x,y,z})if(j>=0){u^=projection[j];s^=hz[j];target^=label[j];}
            Best best,sub;
            int stop=N;
            for(int k=0;k<N;k++){
                const auto& a=L.a[k];
                int c=wt(u^a.g)+a.w;
                if(c<=6&&stop==N)stop=k+1;
                score[k]=c;
                if(c<best.w)best={c,k};
                if(L.keep[k]&&c<sub.w)sub={c,k};
            }
            tot+=stop;
            bool ok=best.ok(L,target),sk=sub.ok(L,target);
            counts[int(!ok)*2+int(!sk)]++;
            if(w<3){assert(ok&&sk);return;}
            if(ok&&!sk)for(int t:L.group[target])if(!L.keep[t]&&(score[t]<sub.w||(score[t]==sub.w&&t<sub.k)))hit[t]++;
            Best aug=sub;
            // Only a diagnostic for a fixed basis. Skip cases certified unchanged.
            if(sub.w>5){
                int activity[78];for(int i=0;i<78;i++)activity[i]=wt(hz[b.freeq[i]]&s);
                int budget=100;
                for(int v=6;v>=0 && budget;v--){
                    for(int k=79;k<N && budget;k++)if(!L.keep[k]){
                        auto& a=L.a[k];if(activity[a.i]+activity[a.j]!=v)continue;
                        aug.add(score[k],k);--budget;
                    }
                }
            }
            bool ak=aug.ok(L,target);
            orig+=ok&&!sk&&ak;lost+=sk&&!ak;gain+=!sk&&ak;fl+=ok&&!ak;fg+=!ok&&ak;
        };
        if(w==0)check(-1,-1,-1);
        else for(int i=0;i<144;i++){
            if(w==1){check(i,-1,-1);continue;}
            for(int j=i+1;j<144;j++){
                if(w==2){check(i,j,-1);continue;}
                for(int k=j+1;k<144;k++)check(i,j,k);
            }
        }
        int sum=0;
        if(w==3){sort(hit,hit+N,greater<int>());sum=accumulate(hit,hit+100,0);}
        cout<<seed<<','<<w<<','<<L.active.size()<<','<<L.n;
        for(auto t:counts)cout<<','<<t;
        cout<<','<<sum<<','<<lost<<','<<gain<<','<<fl<<','<<fg<<','<<tot<<","<<orig<<"\n"<<flush;
    }
    return 0;
}
