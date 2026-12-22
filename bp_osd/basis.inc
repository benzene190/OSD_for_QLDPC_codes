struct BasisCount {
    ll errors=0,loss=0,gain=0,absent=0,baseBad=0,baseGood=0,improvedOnCovered=0;
};
int basis_test(int argc,char** argv){
    assert(argc>=7);
    string kind=argv[2];int T=atoi(argv[3]),shots=atoi(argv[4]),seed=atoi(argv[5]);
    cout<<"bp,it,p,seed,shots,bp_wrong,fallback,basis,list,errors_fallback,full_only,list_only,true_class_absent,lost_vs_prefix179,gained_vs_prefix179,gained_if_prefix179_covered\n";
    for(int ip=6;ip<argc;ip++){
        string pr=argv[ip];double p=stod(pr);
        mt19937_64 rng(seed+ll(1000000*p+.5));BP bp;Basis b;ll bw=0,f=0;
        string names[]={"last","first","mean","minimum","second","first_lastTie"};
        string lists[]={"full","prefix179","local179","OSD0","singles","CS41","local899"};
        BasisCount count[6][7];
        for(int t=0;t<shots;t++){
            Error e=draw(rng,p);
            if(bp.run(e.s,p,T,kind=="spa")){bw+=bp.hardlog!=e.l;continue;}
            f++;
            BP hist;bool valid=hist.run(e.s,p,T,kind=="spa",true);
            assert(!valid && hist.order()==bp.order());
            int act[144];for(int i=0;i<144;i++)act[i]=wt(e.s&hz[i]);
            for(int method=0;method<6;method++){
                Order order=orders[0];
                auto key=[&](int i)->double{
                    if(method==0)return bp.post[i];
                    if(method==2)return hist.total[i];
                    if(method==3)return hist.minimum[i];
                    if(method==4)return hist.second[i];
                    return -act[i];
                };
                sort(order.begin(),order.end(),[&](int i,int j){
                    if(key(i)!=key(j))return key(i)<key(j);
                    if(method==5&&bp.post[i]!=bp.post[j])return bp.post[i]<bp.post[j];
                    return i<j;
                });
                b.make(order);M u=b.solve(e.s);
                int target=e.l^b.logical(u);
                int pos=0;
                if(target!=0){
                    pos=N;
                    for(int i=0;i<78;i++)if(b.dg[i]==target){pos=i+1;break;}
                    if(pos==N)for(int j=1;j<78&&pos==N;j++)for(int i=0;i<j;i++)
                        if((b.dg[i]^b.dg[j])==target){pos=79+j*(j-1)/2+i;break;}
                }
                int step=0;bool full=false,prefix=false;
                auto note=[&](Best w,int cut){
                    bool ok=label_of(b,w.k)==target;
                    if(step==0)full=ok;
                    if(step==1)prefix=ok;
                    auto& d=count[method][step];
                    d.errors+=!ok;d.loss+=!ok&&full;d.gain+=ok&&!full;
                    if(cut>0){assert(!ok||pos<cut);d.absent+=pos>=cut;}
                    if(step>=2){
                        d.baseBad+=prefix&&!ok;d.baseGood+=!prefix&&ok;
                        d.improvedOnCovered+=!prefix&&ok&&pos<179;
                    }
                    step++;
                };
                auto run=[&](int len,int extra=0){return runlist(b,u,e.s,{"",len,extra},true).best;};
                note(run(N),N);note(run(179),179);note(run(79,100),0);
                note({wt(u),0},1);note(run(79),79);note(run(899),899);note(run(79,820),0);
            }
        }
        for(int m=0;m<6;m++)for(int l=0;l<7;l++){
            auto& d=count[m][l];cout<<kind<<','<<T<<','<<pr<<','<<seed<<','<<shots<<','<<bw<<','<<f<<','<<names[m]<<','<<lists[l]<<','<<d.errors<<','<<d.loss<<','<<d.gain<<','<<(l==2||l==6?-1:d.absent)<<','<<d.baseBad<<','<<d.baseGood<<','<<d.improvedOnCovered<<"\n";
        }
        cout.flush();cerr<<kind<<" "<<pr<<" done\n";
    }
    return 0;
}
