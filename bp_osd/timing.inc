volatile long long checksum=0;
int timing(int argc,char** argv){
    assert(argc==7);
    bool avg=getenv("MEAN")!=nullptr;
    int reps=atoi(argv[2]),ns=atoi(argv[3]),seed=atoi(argv[4]);
    double p=stod(argv[5]);
    int ncase=atoi(argv[6]);
    vector<Error> sample; vector<Row> cases;
    BP bp;Basis b;List L;
    mt19937_64 rng(seed+ll(1000000*p+.5));
    for(int i=0;i<ns || int(cases.size())<ncase;i++){
        auto e=draw(rng,p);
        if(i<ns)sample.push_back(e);
        if(int(cases.size())<ncase && !bp.run(e.s,p,20,false,avg,true))cases.push_back({e,bp.order(avg)});
    }
    // Use an additional direct scorer to give the complete list a fast unbranched baseline.
    auto scan=[&](const Basis& v,M u){
        Best best{wt(u),0};
        for(int i=0;i<78;i++)best.add(1+wt(u^v.g[i]),i+1);
        int id=79;
        for(int j=1;j<78;j++){
            auto z=u^v.g[j];for(int i=0;i<j;i++)best.add(2+wt(z^v.g[i]),id++);
        }
        return best;
    };
    auto decoder=[&](int k,M s){
        M u=b.solve(s);
        if(k==-2)return scan(b,u);
        if(k==-1){
            L.make(b,false);L.compress();Best best;
            for(int i=0;i<N;i++)if(L.keep[i]){
                best.add(wt(u^L.a[i].g)+L.a[i].w,i);
                if(best.w<=6)break;
            }
            return best;
        }
        return runlist(b,u,s,policies[k],true).best;
    };
    cout<<"p,seed,stage,list,rep,n,ns_per_shot,checksum\n";
    auto name=[&](int k)->string{return k==-2?"fullStraight":(k==-1?"cert":policies[k].name);};
    vector<int> ks={-2,0,1,3,5,6};
    for(int rep=-1;rep<reps;rep++){
        shuffle(ks.begin(),ks.end(),rng);
        for(int stage=0;stage<2;stage++)for(int k:ks){
            ll zz=0;
            auto start=chrono::steady_clock::now();
            if(!stage){
                for(auto& r:cases){
                    b.make(r.order,false);Best best=decoder(k,r.e.s);zz+=best.k;
                }
            }else{
                for(auto& e:sample){
                    if(bp.run(e.s,p,20,false,avg,true)){zz+=bp.hardlog;continue;}
                    b.make(bp.order(avg),false);Best best=decoder(k,e.s);zz+=best.k;
                }
            }
            auto end=chrono::steady_clock::now();
            int n=stage?int(sample.size()):int(cases.size());
            checksum+=zz;
            if(rep>=0)cout<<p<<","<<seed<<","<<(stage?"bp_osd":"basis_osd")<<","<<name(k)<<","<<rep<<","<<n<<","<<chrono::duration<double,nano>(end-start).count()/n<<","<<zz<<"\n";
        }
        if(rep<3){
            int n=min(300,ncase);ll zz=0;
            auto start=chrono::steady_clock::now();
            for(int i=0;i<n;i++){b.make(cases[i].order);zz+=decoder(-1,cases[i].e.s).k;}
            auto end=chrono::steady_clock::now();checksum+=zz;
            if(rep>=0)cout<<p<<","<<seed<<",basis_osd,cert,"<<rep<<","<<n<<","<<chrono::duration<double,nano>(end-start).count()/n<<","<<zz<<"\n";
        }
        cout.flush();
    }
    return 0;
}
