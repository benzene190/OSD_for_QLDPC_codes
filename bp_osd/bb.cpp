// Fixed-size BB144 X-noise quantum memory audit. Run in the directory of bb144.dat.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <utility>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
using M=__uint128_t;
using ll=long long;
using Order=array<int,144>;
constexpr int N=3082;
int wt(M x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int first(M x){assert(x); return uint64_t(x)?__builtin_ctzll(uint64_t(x)):64+__builtin_ctzll(uint64_t(x>>64));}
int logq[144],nbr[72][6];
M hz[144]={};
Order orders[6];
string masks[6];
void init(){
    ifstream in("bb144.dat");
    for(int c=0;c<72;c++)for(int& j:nbr[c]){in>>j;hz[j]|=M(1)<<c;}
    for(auto& a:hz)assert(wt(a)==3);
    for(auto& a:logq)in>>a;
    for(int i=0;i<6;i++){for(auto& j:orders[i])in>>j;in>>masks[i];assert(masks[i].size()==N);}
    assert(in);
}
struct Error{
    M s=0;int l=0,w=0;
    void add(int j){s^=hz[j];l^=logq[j];w++;}
};
struct Basis{
    int piv[66],freeq[78],dg[78];
    M v[72],combo[72],g[78];
    void make(const Order& order,bool labels=true){
        fill_n(v,72,M(0));
        int r=0,f=0;
        for(int j:order){
            M z=hz[j],u=0;
            while(z){
                int k=first(z);
                if(!v[k]){
                    v[k]=z;combo[k]=u^(M(1)<<r);piv[r++]=j;break;
                }
                z^=v[k];u^=combo[k];
            }
            if(!z){freeq[f]=j;g[f]=u;if(labels)dg[f]=logq[j]^logical(u);f++;}
        }
        assert(r==66 && f==78);
    }
    int logical(M u)const{
        int a=0;for(;u;u&=u-1)a^=logq[piv[first(u)]];
        return a;
    }
    M solve(M s)const{
        M u=0;
        while(s){int k=first(s);assert(v[k]);s^=v[k];u^=combo[k];}
        return u;
    }
};
struct Candidate{M g;int d,w,i,j;};
struct List{
    Candidate a[N];
    vector<int> group[4096],active;
    unsigned char keep[N];
    int n=0;
    void make(const Basis& b,bool fixed){
        for(int d:active)group[d].clear();
        active.clear();
        int h=0;
        a[h++]={0,0,0,-1,-1};
        for(int i=0;i<78;i++)a[h++]={b.g[i],b.dg[i],1,i,-1};
        auto append=[&](int i,int j){a[h++]={b.g[i]^b.g[j],b.dg[i]^b.dg[j],2,i,j};};
        if(fixed){for(int i=0;i<78;i++)for(int j=i+1;j<78;j++)append(i,j);}
        else{for(int j=1;j<78;j++)for(int i=0;i<j;i++)append(i,j);}
        assert(h==N);
        for(int k=0;k<N;k++){
            auto& t=group[a[k].d];if(t.empty())active.push_back(a[k].d);
            t.push_back(k);
        }
    }
    bool covers(int k,int t)const{return wt(a[k].g^a[t].g)+a[k].w<10;}
    void compress(){
        fill_n(keep,N,0);fill_n(keep,79,1);n=79;
        vector<int> un;
        for(int d:active){
            auto& h=group[d];
            if(h.size()==1){int k=h.front();if(k>=79){keep[k]=1;n++;}continue;}
            un.clear();
            for(int k:h)if(k>=79){
                bool hit=false;
                for(int t:h){if(t>=79)break;if(covers(t,k)){hit=true;break;}}
                if(!hit)un.push_back(k);
            }
            while(!un.empty()){
                int m=-1,best=-1;
                for(int t:h){
                    int cnt=0;
                    for(int k:un)cnt+=covers(t,k);
                    if(cnt>m){m=cnt;best=t;if(m==int(un.size()))break;}
                }
                assert(m>0 && !keep[best]);
                keep[best]=1;n++;
                un.erase(remove_if(un.begin(),un.end(),[&](int k){return covers(best,k);}),un.end());
            }
        }
    }
};
struct Best{
    int w=200,k=N;
    void add(int c,int id){if(c<w || (c==w && id<k)){k=id;w=c;}}
    bool ok(const List& L,int target)const{return L.a[k].d==target;}
};
struct BP{
    double msg[72][6],post[144];
    double total[144],minimum[144],second[144];
    int hardlog=0,it=0;
    bool run(M s,double p,int tmax,bool sumprod,bool collect=false,bool avgonly=false){
        if(collect){fill_n(total,144,0.);if(!avgonly)fill_n(minimum,144,1e50);}
        const double prior=sumprod?log((1-p)/p):1.0;
        fill_n(post,144,prior);for(auto& row:msg)fill_n(row,6,0.);
        hardlog=0;it=0;
        if(!s)return true;
        for(it=1;it<=tmax;it++){
            for(int c=0;c<72;c++){
                const int sign=((s>>c)&1)?-1:1;
                auto& r=msg[c];auto& q=nbr[c];
                if(!sumprod){
                    double a=1e50,b=1e50;int mi=-1,sig=sign,sg[6];
                    for(int k=0;k<6;k++){
                        double x=post[q[k]]-r[k];sg[k]=x<0?-1:1;sig*=sg[k];
                        double y=abs(x);
                        if(y<a){b=a;a=y;mi=k;}else if(y<b)b=y;
                    }
                    for(int k=0;k<6;k++)r[k]=.75*sig*sg[k]*min(30.,k==mi?b:a);
                }else{
                    double x[6],prod[7];prod[0]=sign;
                    for(int k=0;k<6;k++){x[k]=tanh(.5*(post[q[k]]-r[k]));prod[k+1]=prod[k]*x[k];}
                    double right=1.;
                    for(int k=5;k>=0;k--){r[k]=2*atanh(clamp(prod[k]*right,-1.+1e-13,1.-1e-13));right*=x[k];}
                }
            }
            fill_n(post,144,prior);
            for(int c=0;c<72;c++)for(int k=0;k<6;k++)post[nbr[c][k]]+=msg[c][k];
            if(collect)for(int j=0;j<144;j++){total[j]+=post[j];if(avgonly)continue;minimum[j]=min(minimum[j],post[j]);if(it==2)second[j]=post[j];}
            M h=0;hardlog=0;
            for(int j=0;j<144;j++)if(post[j]<0){h^=hz[j];hardlog^=logq[j];}
            if(h==s)return true;
        }
        it=tmax;return false;
    }
    Order order(bool avg=false)const{
        const double *score=avg?total:post;
        Order a; iota(a.begin(),a.end(),0);
        sort(a.begin(),a.end(),[&](int i,int j){return score[i]<score[j] || (score[i]==score[j]&&i<j);});
        return a;
    }
};
struct Stat{
    ll n=0,fullbad=0,smallbad=0,lost=0,gain=0,coveredloss=0,missfull=0,total=0,first6=0,first5=0,nofirst=0,numclasses=0,misssmall=0,lowlos=0,lowgain=0;
    void note(bool small,bool full,bool has,bool fhas,int len,int i6,int i5,int classes,int ew){
        n++;fullbad+=!full;smallbad+=!small;lost+=full&&!small;gain+=!full&&small;
        coveredloss+=full&&!small&&has;missfull+=!fhas;misssmall+=!has;
        lowlos+=full&&!small&&ew<=5;lowgain+=!full&&small&&ew<=5;
        total+=len;first6+=i6;first5+=i5;nofirst+=i6==0;numclasses+=classes;
        assert((!small||has)&&(!full||fhas));
    }
    void print(string pref,string list){
        cout<<pref<<","<<list<<","<<n<<","<<smallbad<<","<<fullbad<<","<<lost<<","<<gain<<","<<coveredloss<<","<<misssmall<<","<<missfull<<","<<lowlos<<","<<lowgain<<","<<total<<","<<first6<<","<<first5<<","<<numclasses<<"\n";
    }
};
constexpr int cuts[]={1,79,124,269,514,899,1304,1849,3082};
constexpr int K=sizeof(cuts)/sizeof(cuts[0]);
struct Summary{
    Stat stat[K],greedy,same;
    ll bpwrong=0;
    void log(const Basis& b,const Error& e,List& L,bool audit){
        M u=b.solve(e.s);int target=e.l^b.logical(u);
        Best best,early,sub,matched,bs[K];int i6=N,i5=N,cv=N+1,si6=0,si5=0,subn=0;
        
        if(audit){L.make(b,false);L.compress();}
        int h=0,id=0;
        auto test=[&](M v,int d,int w){
            int score=wt(u^v)+w;
            if(score<=6 && i6==N){i6=id+1;early.add(score,id);}
            if(score<=5 && i5==N)i5=id+1;
            if(d==target && cv>N)cv=id+1;
            best.add(score,id);
            if(audit){
                assert(v==L.a[id].g && d==L.a[id].d);
                
                if(id<L.n)matched.add(score,id);
                if(L.keep[id]){
                    subn++;sub.add(score,id);
                    if(score<=6&&!si6)si6=subn;
                    if(score<=5&&!si5)si5=subn;
                }
            }
            id++;
            if(id==cuts[h]){bs[h]=best;h++;}
        };
        test(0,0,0);
        for(int i=0;i<78;i++)test(b.g[i],b.dg[i],1);
        for(int j=1;j<78;j++)for(int i=0;i<j;i++)test(b.g[i]^b.g[j],b.dg[i]^b.dg[j],2);
        assert(id==N);
        auto label=[&](int k){
            if(k==0)return 0;
            if(k<=78)return b.dg[k-1];
            int j=1; k-=79;while(k>=j){k-=j;j++;}
            return b.dg[k]^b.dg[j];
        };
        bool full=label(best.k)==target;
        if(early.k<N)assert(label(early.k)==label(best.k));
        for(int t=0;t<K;t++)stat[t].note(label(bs[t].k)==target,full,cv<=cuts[t],cv<=N,cuts[t],min(i6,cuts[t]),min(i5,cuts[t]),0,e.w);
        if(audit){
            assert(subn==L.n && full==best.ok(L,target));
            bool has=false;for(int k:L.group[target])if(L.keep[k])has=true;
            assert(has==(cv<=N));
            greedy.note(sub.ok(L,target),full,has,cv<=N,subn,si6?si6:subn,si5?si5:subn,L.active.size(),e.w);
            same.note(matched.ok(L,target),full,cv<=subn,cv<=N,subn,min(i6,subn),min(i5,subn),L.active.size(),e.w);
        }
    }
    void print(string pref){
        for(int i=0;i<K;i++)stat[i].print(pref,to_string(cuts[i]));
        greedy.print(pref,"cert");same.print(pref,"equal");
    }
};
Error draw(mt19937_64& rng,double p){
    Error e;const uint64_t cut=uint64_t(ldexp(p,64));for(int j=0;j<144;j++)if(rng()<cut)e.add(j);return e;
}
#include "dynamic.inc"
#include "controls.inc"
#include "basis.inc"
int fixed_test(int seed);
int timing(int argc,char** argv);
int main(int argc,char** argv){
    init();if(argc<3)return 1;
    string kind=argv[1];
    if(kind=="basis")return basis_test(argc,argv);
    if(kind=="controls")return controls(argc,argv);
    if(kind=="dynamic")return dynamic_test(argc,argv);
    if(kind=="fixed")return fixed_test(atoi(argv[2]));
    if(kind=="time")return timing(argc,argv);
    assert(argc>=7);
    int T=atoi(argv[2]),shots=atoi(argv[3]),limit=atoi(argv[4]),seed=atoi(argv[5]);
    cout<<"bp,it,p,seed,branch,bp_errors,list,shots,errors,full_errors,full_only,short_only,covered_full_only,short_absent,full_absent,full_only_w_le5,short_only_w_le5,candidates,eval6,eval5,sum_classes_audit\n";
    for(int ip=6;ip<argc;ip++){
        string pr=argv[ip];double p=stod(pr);
        mt19937_64 rng(seed+ll(1000000*p+.5));BP bp;Basis b;List L; Summary s[2];
        for(int t=0;t<shots;t++){
            Error e=draw(rng,p);
            bool ok=bp.run(e.s,p,T,kind=="spa"||kind=="spaMean",kind=="mean"||kind=="spaMean");auto& a=s[ok];
            if(ok)a.bpwrong+=bp.hardlog!=e.l;
            if(ok && getenv("SKIP_VALID")){ a.stat[0].n++;continue; }
            b.make(bp.order(kind=="mean"||kind=="spaMean"));a.log(b,e,L,a.stat[0].n<limit);
        }
        for(int ok=0;ok<=1;ok++){
            auto& a=s[ok];if(ok && getenv("SKIP_VALID")) continue;string pref=kind+","+to_string(T)+","+pr+","+to_string(seed)+","+(ok?"valid":"fallback")+","+to_string(a.bpwrong);
            a.print(pref);
        }
        cout.flush();cerr<<kind<<" "<<pr<<" done\n";
    }
}

#include "fixed.inc"
#include "timing.inc"
