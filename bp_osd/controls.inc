// Independent comparison of pair budgets, first vs last BP information.
int controls(int argc,char** argv){
    assert(argc>=7);
    string kind=argv[2];int T=atoi(argv[3]),shots=atoi(argv[4]),seed=atoi(argv[5]);
    cout<<"bp,it,p,seed,shots,bp_wrong,fallback,list,errors_fallback,full_only,list_only\n";
    for(int ip=6;ip<argc;ip++){
        string pr=argv[ip];double p=stod(pr);
        mt19937_64 rng(seed+ll(1000000*p+.5));BP bp;Basis b;ll bw=0,f=0;
        vector<string> names={"full","prefix179","CS41","lastSum179","localPrefix179","localSum82","localSum89","localSum104","localSum129","localSum179","localSum279","localSum479","localSum899","firstBasis179","firstBasisLocal179"};
        vector<Diff> ds(names.size());
        for(int t=0;t<shots;t++){
            Error e=draw(rng,p);
            if(bp.run(e.s,p,T,kind=="spa")){bw+=bp.hardlog!=e.l;continue;}
            f++;
            b.make(bp.order());M u=b.solve(e.s);
            int target=e.l^b.logical(u);int step=0;bool full=false;
            auto note=[&](Best best){
                bool correct=label_of(b,best.k)==target;
                if(step==0)full=correct;
                auto& d=ds[step++];
                d.wrong+=!correct;d.loss+=!correct&&full;d.gain+=correct&&!full;
            };
            auto run=[&](int len,int extra){
                return runlist(b,u,e.s,{"",len,extra},false).best;
            };
            note(run(3082,0));note(run(179,0));note(run(899,0));
            auto singles=run(79,0);
            vector<pair<double,int>> rank;rank.reserve(3003);
            for(int j=1;j<78;j++)for(int i=0;i<j;i++)
                rank.emplace_back(bp.post[b.freeq[i]]+bp.post[b.freeq[j]],79+j*(j-1)/2+i);
            nth_element(rank.begin(),rank.begin()+100,rank.end());
            auto best=singles;
            for(int i=0;i<100;i++){
                int k=rank[i].second,j=1,a=k-79;
                while(a>=j){a-=j;j++;}
                best.add(2+wt(u^b.g[a]^b.g[j]),k);
            }
            note(best);
            int activity[144];for(int i=0;i<144;i++)activity[i]=wt(e.s&hz[i]);
            array<int,78> perm;iota(perm.begin(),perm.end(),0);
            sort(perm.begin(),perm.end(),[&](int i,int j){
                int a=activity[b.freeq[i]],c=activity[b.freeq[j]];
                return a>c||(a==c&&i<j);
            });
            best=singles;
            for(int j=1,count=0;count<100;j++)for(int i=0;i<j&&count<100;i++,count++){
                int a=min(perm[i],perm[j]),c=max(perm[i],perm[j]);
                best.add(2+wt(u^b.g[a]^b.g[c]),79+c*(c-1)/2+a);
            }
            note(best);
            for(int m:{3,10,25,50,100,200,400,820})note(run(79,m));
            Order firstOrder; iota(firstOrder.begin(),firstOrder.end(),0);
            sort(firstOrder.begin(),firstOrder.end(),[&](int i,int j){
                return activity[i]>activity[j]||(activity[i]==activity[j]&&i<j);
            });
            b.make(firstOrder);u=b.solve(e.s);target=e.l^b.logical(u);
            note(run(179,0));note(run(79,100));
            assert(step==int(names.size()));
        }
        for(int k=0;k<int(names.size());k++){
            auto d=ds[k];cout<<kind<<','<<T<<','<<pr<<','<<seed<<','<<shots<<','<<bw<<','<<f<<','<<names[k]<<','<<d.wrong<<','<<d.loss<<','<<d.gain<<"\n";
        }
        cout.flush();cerr<<kind<<" "<<pr<<" done\n";
    }
    return 0;
}
