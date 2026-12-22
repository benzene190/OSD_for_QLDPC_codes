struct Trial{
    Best best;
    int count=0;
    void add(int c,int id){best.add(c,id);count++;}
};
struct Policy{const char* name;int prefix,extra;};
const Policy policies[]={
    {"full",3082,0},{"CS41",899,0},{"P999",999,0},{"CS41plus100",899,100},
    {"singles",79,0},{"P179",179,0},{"singlesPlus100",79,100},
    {"P514",514,0},{"P614",614,0},{"P514plus100",514,100},
    {"P1849",1849,0},{"P1949",1949,0},{"P1849plus100",1849,100}
};
constexpr int NP=sizeof(policies)/sizeof(policies[0]);
// Nested list order 0, singles, pairs (j outer, i inner). Always break ties by list index.
Trial runlist(const Basis& b,M u,M s,Policy policy,bool stop){
    Trial t;
    t.add(wt(u),0);
    if(stop && t.best.w<=6)return t;
    for(int i=0;i<78;i++){
        t.add(1+wt(u^b.g[i]),i+1);
        if(stop && t.best.w<=6)return t;
    }
    int id=79;
    for(int j=1;j<78 && id<policy.prefix;j++){
        M uj=u^b.g[j];
        for(int i=0;i<j && id<policy.prefix;i++){
            t.add(2+wt(uj^b.g[i]),id++);
            if(stop && t.best.w<=6)return t;
        }
    }
    if(!policy.extra)return t;
    // Each free qubit touches exactly three Z stabilizers. Use the number reporting -1.
    M bins[4]={};
    int act[78];
    for(int i=0;i<78;i++){
        act[i]=wt(s&hz[b.freeq[i]]);
        bins[act[i]]|=M(1)<<i;
    }
    int left=policy.extra;
    for(int v=6;v>=0;v--)for(int j=1;j<78;j++){
        int a=v-act[j];if(a<0||a>3)continue;
        int base=79+j*(j-1)/2;
        if(base+j<=policy.prefix)continue;
        M pool=bins[a]&((M(1)<<j)-1);
        if(base<policy.prefix)pool&=~((M(1)<<(policy.prefix-base))-1);
        for(;pool;pool&=pool-1){
            int i=first(pool);
            t.add(2+wt(u^b.g[j]^b.g[i]),base+i);
            // Extra pairs are outside the prefix and visited out of order.
            if((stop && t.best.w<=5)||!--left)return t;
        }
    }
    assert(!left);return t;
}
int label_of(const Basis& b,int k){
    if(!k)return 0;
    if(k<=78)return b.dg[k-1];
    int j=1;k-=79;while(k>=j){k-=j;j++;}
    return b.dg[k]^b.dg[j];
}
struct Row{
    Error e;Order order;
};
struct Diff{
    ll wrong=0,loss=0,gain=0,bad=0,good=0,regain=0,eval=0,badlow=0,goodlow=0,adverse=0;
};
int dynamic_test(int argc,char** argv){
    assert(argc>=7);
    string kind=argv[2];int T=atoi(argv[3]),shots=atoi(argv[4]),seed=atoi(argv[5]);
    cout<<"bp,it,p,seed,shots,bp_wrong,fallback,list,list_errors,full_only,list_only,worse_than_base,better_than_base,rescue_of_base_full_only,eval6,worse_wle5,better_wle5,adverse_of_full_base_both_correct\n";
    for(int ip=6;ip<argc;ip++){
        string pr=argv[ip];double p=stod(pr);
        mt19937_64 rng(seed+ll(1000000*p+.5));BP bp;Basis b;Diff ds[NP];ll bw=0,f=0;
        for(int t=0;t<shots;t++){
            Error e=draw(rng,p);
            if(bp.run(e.s,p,T,kind=="spa")){bw+=bp.hardlog!=e.l;continue;}
            f++;
            b.make(bp.order());M u=b.solve(e.s);
            int target=e.l^b.logical(u);
            bool correct[NP]={};
            for(int k=0;k<NP;k++){
                auto& d=ds[k];
                Trial all=runlist(b,u,e.s,policies[k],false),fast=runlist(b,u,e.s,policies[k],true);
                assert(all.count==policies[k].prefix+policies[k].extra);
                int l=label_of(b,all.best.k);
                assert(l==label_of(b,fast.best.k));
                correct[k]=l==target;
                bool small=correct[k],full=correct[0],base=correct[k==0?0:1+3*((k-1)/3)];
                d.wrong+=!small;d.loss+=full&&!small;d.gain+=small&&!full;
                d.bad+=base&&!small;d.good+=!base&&small;d.regain+=!base&&full&&small;
                d.eval+=fast.count;
                d.badlow+=base&&!small&&e.w<=5;d.goodlow+=!base&&small&&e.w<=5;
                d.adverse+=base&&full&&!small;
            }
        }
        for(int k=0;k<NP;k++){
            auto d=ds[k];cout<<kind<<','<<T<<','<<pr<<','<<seed<<','<<shots<<','<<bw<<','<<f<<','<<policies[k].name<<','<<d.wrong<<','<<d.loss<<','<<d.gain<<','<<d.bad<<','<<d.good<<','<<d.regain<<','<<d.eval<<','<<d.badlow<<','<<d.goodlow<<','<<d.adverse<<"\n";
        }
        cout.flush();cerr<<kind<<" "<<pr<<" done\n";
    }
    return 0;
}
