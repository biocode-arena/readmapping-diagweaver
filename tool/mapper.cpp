#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif
using namespace std;
static const int K=17, W=5;
static const uint64_t KMASK=(1ULL<<(2*K))-1, PMASK=(1ULL<<30)-1;
static inline uint64_t mix64(uint64_t x) { x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27; x*=0x94d049bb133111ebULL; return x^(x>>31); }
static inline int base(char c) { return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1; }
static string revcomp(const string&s) { string r(s.size(),'N'); for(size_t i=0;i<s.size();i++){int b=base(s[i]);r[s.size()-1-i]=b<0?'N':"TGCA"[b];} return r; }
struct Contig { string name; int start,len; };
struct Seed { uint64_t key; int q; bool rev; uint32_t lo=0,hi=0; };
template<class F> void minimizers(const string&s,int off,F emit) {
    struct E {uint64_t h,key; int p; bool rev;};
    deque<E> dq; uint64_t f=0,r=0; int valid=0,last=-1;
    for(int i=0;i<(int)s.size();i++) {
        int b=base(s[i]); if(b<0){valid=0;f=r=0;dq.clear();continue;}
        f=((f<<2)|b)&KMASK; r=(r>>2)|(uint64_t(3-b)<<(2*(K-1))); valid++;
        if(valid<K)continue;
        int p=i-K+1; uint64_t key=min(f,r), h=mix64(key); bool rv=r<f;
        while(!dq.empty()&&dq.back().h>=h)dq.pop_back();
        dq.push_back({h,key,p,rv});
        while(!dq.empty()&&dq.front().p<=p-W)dq.pop_front();
        if(valid>=K+W-1&&!dq.empty()&&dq.front().p!=last){auto e=dq.front();emit(e.key,e.p+off,e.rev);last=e.p;}
    }
}
struct Index {
    string ref; vector<Contig> ctgs; vector<uint64_t> a; vector<uint32_t> dir;
    int contig(int p) const { auto it=upper_bound(ctgs.begin(),ctgs.end(),p,[](int p,const Contig&c){return p<c.start;}); return int(it-ctgs.begin())-1; }
    void load(const string&path) {
        ifstream f(path); if(!f)throw runtime_error("cannot open reference"); string line,seq,name;
        auto add=[&](){if(name.empty())return;ctgs.push_back({name,(int)ref.size(),(int)seq.size()});ref+=seq;ref+=string(64,'N');seq.clear();};
        while(getline(f,line)){if(line.empty())continue;if(line[0]=='>'){add();name=line.substr(1,line.find_first_of(" \t\r")-1);}else{if(line.back()=='\r')line.pop_back();seq+=line;}}add();
        if(ref.size() >= (1ULL<<29))throw runtime_error("reference too long");
        a.reserve(ref.size()/3);
        minimizers(ref,0,[&](uint64_t key,int p,bool rev){a.push_back((key<<30)|(uint64_t(p)<<1)|rev);});
        vector<uint64_t> tmp(a.size());
        for(int pass=0;pass<3;pass++) {
            int shift=30+12*pass,bits=min(12,64-shift), nb=1<<bits;
            vector<size_t> count(nb,0);for(auto x:a)count[(x>>shift)&(nb-1)]++;
            size_t sum=0;for(auto& c:count){size_t n=c;c=sum;sum+=n;}
            for(auto x:a)tmp[count[(x>>shift)&(nb-1)]++]=x;
            a.swap(tmp);
        }
        vector<uint64_t>().swap(tmp);
        dir.resize((1<<18)+1); size_t p=0;
        for(int b=0;b<=(1<<18);b++){while(p<a.size()&&(a[p]>>46)<(uint64_t)b)p++;dir[b]=p;}
        cerr<<"reference "<<ctgs.size()<<" contigs, "<<ref.size()<<" bases, "<<a.size()<<" seeds\n";
    }
    pair<uint32_t,uint32_t> lookup(uint64_t key) const {
        uint32_t l=dir[key>>16],h=dir[(key>>16)+1],end=h;
        while(l<h){uint32_t m=l+(h-l)/2;if((a[m]>>30)<key)l=m+1;else h=m;}
        uint32_t st=l;h=end;
        while(l<h){uint32_t m=l+(h-l)/2;if((a[m]>>30)<=key)l=m+1;else h=m;}
        return {st,l};
    }
    uint32_t lower(uint64_t key) const {
        if(key >= (1ULL<<(2*K)))return a.size();
        uint32_t l=dir[key>>16],h=dir[(key>>16)+1];
        while(l<h){uint32_t m=l+(h-l)/2;if((a[m]>>30)<key)l=m+1;else h=m;}return l;
    }
    vector<Seed> relaxedseeds(const string&s) const {
        const int k=13;const uint64_t mask=(1ULL<<(2*k))-1;uint64_t f=0,r=0;int valid=0;vector<Seed> out;
        for(int i=0;i<(int)s.size();i++){int b=base(s[i]);if(b<0){f=r=0;valid=0;continue;}f=((f<<2)|b)&mask;r=(r>>2)|(uint64_t(3-b)<<(2*(k-1)));if(++valid<k||(i-k+1)%3)continue;
            for(int strand=0;strand<2;strand++){uint64_t key=strand?r:f;uint32_t lo=lower(key<<8),hi=lower((key+1)<<8);if(hi>lo)out.push_back({key,i-k+1,bool(strand),lo,hi});}
        }return out;
    }
    vector<Seed> seeds(const string&s) const {
        vector<Seed> v;v.reserve(s.size()/3);minimizers(s,0,[&](uint64_t key,int q,bool rev){auto p=lookup(key);if(p.first<p.second)v.push_back({key,q,rev,p.first,p.second});});return v;
    }
};
struct Read { string name,seq,qual; };
struct Hit {int d,q,p; bool rev; float weight;};
struct Aln {int pos=-1,cid=-1,score=-100000,span=0,matched=0,nm=0,votes=0,mapq=0;bool rev=false,approx=false;int diag=-1,band=12;string cigar;};
static void opadd(vector<pair<char,int>>&ops,char op,int n) {if(n<=0)return;if(!ops.empty()&&ops.back().first==op)ops.back().second+=n;else ops.push_back({op,n});}
static string opstring(const vector<pair<char,int>>&ops) {string s;for(auto p:ops){s+=to_string(p.second);s+=p.first;}return s;}
// Affine local extension in a narrow diagonal corridor. Leading/trailing clips cost one.
static Aln extend(const Index&idx,const string&q,int diag,bool rv,int band=12,bool traceback=true,const string* qualities=nullptr) {
    Aln a;a.rev=rv;int L=q.size(),cid=idx.contig(max(0,diag+int(q.size())/2));if(cid<0)return a;
    const auto& c=idx.ctgs[cid];if(diag+L<c.start||diag>=c.start+c.len)return a;
    int lo=max(c.start,diag-band), hi=min(c.start+c.len,diag+L+band), n=hi-lo;
    if(n<=0)return a;
    int bw=2*band+5; const int NEG=-30000;
    vector<int> prev(bw,NEG),cur(bw,NEG),eprev(bw,NEG),ecur(bw,NEG);
    vector<uint8_t> trace(traceback?(L+1)*bw:0,0);
    int best=-L,bi=0,bj=0;
    int center=diag-lo;
    // Slot t denotes j = i + center + t - band - 1.
    for(int t=0;t<bw;t++){int j=center+t-band-1;if(j>=0&&j<=n)prev[t]=0;}
    for(int i=1;i<=L;i++) {
        fill(cur.begin(),cur.end(),NEG);fill(ecur.begin(),ecur.end(),NEG);int fg=NEG;int mismatch=qualities?max(1,min(4,((*qualities)[i-1]-33)/8)):4;
        for(int t=1;t<bw-1;t++) {
            int j=i+center+t-band-1;if(j<0||j>n)continue;
            if(j==0){cur[t]=-i;continue;}
            int eopen=prev[t+1]-6, econt=eprev[t+1]-1;
            int e=max(eopen,econt);ecur[t]=e;
            int fopen=cur[t-1]-6,fcont=fg-1;fg=max(fopen,fcont);
            int diagscore=prev[t]+(q[i-1]==idx.ref[lo+j-1]?2:-mismatch);
            int val=-i;uint8_t tr=0;
            if(diagscore>val){val=diagscore;tr=1;}
            if(e>val){val=e;tr=2;}
            if(fg>val){val=fg;tr=3;}
            if(econt>eopen)tr|=4;if(fcont>fopen)tr|=8;
            cur[t]=val;if(traceback)trace[i*bw+t]=tr;
            int total=val-(L-i);
            if(total>best){best=total;bi=i;bj=j;}
        }
        prev.swap(cur);eprev.swap(ecur);
    }
    a.pos=diag;a.cid=cid;a.score=best;a.span=L;
    if(!traceback)return a;
    int i=bi,j=bj,state=0,nm=0,mat=0;vector<pair<char,int>> reverseops;
    opadd(reverseops,'S',L-bi);
    while(i>0&&j>=0){int t=j-i-center+band+1;if(t<1||t>=bw-1)break;uint8_t tr=trace[i*bw+t];int choice=state?state:(tr&3);if(choice==0)break;
        if(choice==1){opadd(reverseops,'M',1);nm+=(q[i-1]!=idx.ref[lo+j-1]);mat+=(q[i-1]==idx.ref[lo+j-1]);i--;j--;state=0;}
        else if(choice==2){opadd(reverseops,'I',1);nm++;i--;state=(tr&4)?2:0;}
        else {opadd(reverseops,'D',1);nm++;j--;state=(tr&8)?3:0;}
    }
    opadd(reverseops,'S',i);reverse(reverseops.begin(),reverseops.end());a.cigar=opstring(reverseops);a.pos=lo+j;a.span=bj-j;a.nm=nm;a.matched=mat;
    if(a.span<=0||a.pos<c.start){a.pos=-1;a.score=-100000;}return a;
}
#if defined(__SSE2__)
// Eight independent affine alignment corridors in the lanes of an SSE2 vector.
static array<int,8> scorebatch(const Index&idx,const string&q,const string&qual,const array<int,8>&d) {
    constexpr int band=12,bw=29;const int L=q.size();
    const __m128i neg=_mm_set1_epi16(-12000),one=_mm_set1_epi16(1),six=_mm_set1_epi16(6),two=_mm_set1_epi16(2);
    __m128i prev[bw],cur[bw],eprev[bw],ecur[bw],best=_mm_set1_epi16(-L);
    for(int t=0;t<bw;t++){prev[t]=t? _mm_setzero_si128():neg;eprev[t]=neg;}
    for(int i=1;i<=L;i++){
        for(int t=0;t<bw;t++){cur[t]=neg;ecur[t]=neg;}
        __m128i f=neg,clip=_mm_set1_epi16(-i),tail=_mm_set1_epi16(L-i),qb=_mm_set1_epi16(q[i-1]);
        __m128i mismatch=_mm_set1_epi16(-max(1,min(4,(qual[i-1]-33)/8)));
        int last=min(bw-2,L+2*band-i+1);
        for(int t=1;t<=last;t++){
            int off=i+t-band-2;
            __m128i rb=_mm_set_epi16(idx.ref[d[7]+off],idx.ref[d[6]+off],idx.ref[d[5]+off],idx.ref[d[4]+off],idx.ref[d[3]+off],idx.ref[d[2]+off],idx.ref[d[1]+off],idx.ref[d[0]+off]);
            __m128i equal=_mm_cmpeq_epi16(qb,rb);
            __m128i subst=_mm_or_si128(_mm_and_si128(equal,two),_mm_andnot_si128(equal,mismatch));
            __m128i e=_mm_max_epi16(_mm_sub_epi16(prev[t+1],six),_mm_sub_epi16(eprev[t+1],one));
            f=_mm_max_epi16(_mm_sub_epi16(cur[t-1],six),_mm_sub_epi16(f,one));
            __m128i v=_mm_max_epi16(_mm_max_epi16(_mm_add_epi16(prev[t],subst),clip),_mm_max_epi16(e,f));
            cur[t]=v;ecur[t]=e;best=_mm_max_epi16(best,_mm_sub_epi16(v,tail));
        }
        for(int t=0;t<bw;t++){prev[t]=cur[t];eprev[t]=ecur[t];}
    }
    alignas(16) int16_t scores[8];_mm_store_si128(reinterpret_cast<__m128i*>(scores),best);array<int,8> out;for(int i=0;i<8;i++)out[i]=scores[i];return out;
}
#endif

struct Candidate {int d,v;bool rev;float weight;};
static vector<Candidate> candidates(const Index&idx,const Read&r,int cap=700,int maxcand=160,bool relaxed=false) {
    auto seeds=relaxed?idx.relaxedseeds(r.seq):idx.seeds(r.seq); sort(seeds.begin(),seeds.end(),[](auto&a,auto&b){return a.hi-a.lo<b.hi-b.lo;});
    vector<Hit> hits;hits.reserve(1000);int used=0;vector<int> commonq;
    for(auto&s:seeds){int count=s.hi-s.lo;if(count>cap)continue;if(count>12){bool overlap=false;for(int qp:commonq)if(abs(qp-s.q)<8){overlap=true;break;}if(overlap||commonq.size()>=10)continue;commonq.push_back(s.q);}if(hits.size()>12000)break;
        float weight=1.0f/(1+0.15f*log2(count));
        for(uint32_t z=s.lo;z<s.hi;z++){uint64_t x=idx.a[z];bool rv=(x&1)^s.rev;int seedlen=relaxed?13:K;int p=((x&PMASK)>>1)+(relaxed&&(x&1)?K-13:0),q=rv?(int)r.seq.size()-seedlen-s.q:s.q;hits.push_back({p-q,q,p,rv,weight});}used++;
    }
    sort(hits.begin(),hits.end(),[](auto&a,auto&b){return a.rev!=b.rev?a.rev<b.rev:a.d<b.d;});
    vector<Candidate> cs;
    for(int st=0;st<(int)hits.size();){int en=st+1;while(en<(int)hits.size()&&hits[en].rev==hits[st].rev&&hits[en].d-hits[st].d<=7)en++;
        int d=hits[(st+en)/2].d;float wt=0;for(int i=st;i<en;i++)wt+=hits[i].weight;
        cs.push_back({d,en-st,hits[st].rev,wt});st=en;
    }
    sort(cs.begin(),cs.end(),[](auto&a,auto&b){return a.weight>b.weight;});
    vector<Candidate> out;
    for(auto c:cs){if(out.size()>=(size_t)maxcand)break;if(!out.empty()&&c.weight<out[0].weight*.14f)break;bool duplicate=false;for(auto b:out)if(c.rev==b.rev&&abs(c.d-b.d)<20){duplicate=true;break;}if(!duplicate)out.push_back(c);}
    return out;
}
static vector<Aln> shortmap(const Index&idx,const Read&r,bool relaxed=false) {
    int L=r.seq.size();auto cs=candidates(idx,r,700,160,relaxed);string rc=revcomp(r.seq),rcqual(r.qual.rbegin(),r.qual.rend());vector<Aln> out;
    struct Pending{Candidate c;int cid;};vector<Pending> pending[2];
    auto accept=[&](Aln a,Candidate c,const string&q,const string&qual){
        if(a.score<L&&a.matched<L*.75&&cs.size()&&c.v>=cs[0].v*.8&&c.v>=3){auto wide=extend(idx,q,c.d,c.rev,40,true,&qual);if(wide.score>a.score)a=move(wide);}
        a.votes=c.v;
        if(a.pos>=0&&a.score>=L*.25&&a.matched>=min(40,L/2))out.push_back(move(a));
    };
    for(auto c:cs){auto& q=c.rev?rc:r.seq;auto& qual=c.rev?rcqual:r.qual;int cid=idx.contig(max(0,c.d+L/2));if(cid<0)continue;auto&ct=idx.ctgs[cid];
        int mism=0;if(c.d>=ct.start&&c.d+L<=ct.start+ct.len){for(int i=0;i<L;i++)mism+=q[i]!=idx.ref[c.d+i];}else mism=L;
        Aln a;
        if(mism<=2){int run=0,bst=0,be=0,bs=0,st=0;for(int i=0;i<L;i++){run+=q[i]==idx.ref[c.d+i]?3:1-max(1,min(4,(qual[i]-33)/8));if(run>bst){bst=run;be=i+1;bs=st;}if(run<0){run=0;st=i+1;}}
            a.pos=c.d+bs;a.cid=cid;a.score=bst-L;a.span=be-bs;a.nm=0;for(int i=bs;i<be;i++)a.nm+=q[i]!=idx.ref[c.d+i];a.matched=a.span-a.nm;a.rev=c.rev;vector<pair<char,int>> ops;opadd(ops,'S',bs);opadd(ops,'M',be-bs);opadd(ops,'S',L-be);a.cigar=opstring(ops);accept(move(a),c,q,qual);
        }else{
#if defined(__SSE2__)
            if(c.d-12>=ct.start&&c.d+L+12<=ct.start+ct.len){pending[c.rev].push_back({c,cid});continue;}
#endif
            a=extend(idx,q,c.d,c.rev,12,true,&qual);accept(move(a),c,q,qual);
        }
    }
#if defined(__SSE2__)
    for(int strand=0;strand<2;strand++){
        auto&v=pending[strand];const string&q=strand?rc:r.seq;const string&qual=strand?rcqual:r.qual;
        for(size_t st=0;st<v.size();){size_t n=min(size_t(8),v.size()-st);
            if(n<4){for(size_t j=0;j<n;j++){auto p=v[st+j];accept(extend(idx,q,p.c.d,strand,12,true,&qual),p.c,q,qual);}st+=n;continue;}
            array<int,8> diags;for(int j=0;j<8;j++)diags[j]=v[st+min(size_t(j),n-1)].c.d;
            auto scores=scorebatch(idx,q,qual,diags);
            static bool verify=getenv("MAPPER_VERIFY_SIMD")!=nullptr;
            for(size_t j=0;j<n;j++){auto p=v[st+j];Aln a;a.pos=p.c.d;a.cid=p.cid;a.diag=p.c.d;a.approx=true;a.score=scores[j];a.span=L;a.matched=max(0,min(L,(a.score+L+2)/3));a.rev=strand;a.cigar=to_string(L)+"M";
                if(verify){auto scalar=extend(idx,q,p.c.d,strand,12,false,&qual);if(scalar.score!=a.score){cerr<<"SIMD mismatch "<<scalar.score<<" "<<a.score<<"\n";abort();}}
                accept(move(a),p.c,q,qual);
            }st+=n;
        }
    }
#endif
    sort(out.begin(),out.end(),[](auto&a,auto&b){return a.score>b.score;});
    if(!relaxed&&(out.empty()||out[0].score<L||cs.empty()||cs[0].v<3)){auto more=shortmap(idx,r,true);for(auto&x:more)out.push_back(move(x));sort(out.begin(),out.end(),[](auto&a,auto&b){return a.score>b.score;});}
    vector<Aln> unique;
    for(auto&a:out){bool dup=false;for(auto&b:unique)if(a.cid==b.cid&&a.rev==b.rev&&abs(a.pos-b.pos)<20){dup=true;break;}if(!dup)unique.push_back(move(a));}
    return unique;
}
static void finalize(const Index&idx,const Read&r,Aln&a){
    if(!a.approx||a.pos<0)return;string q=a.rev?revcomp(r.seq):r.seq,qual=a.rev?string(r.qual.rbegin(),r.qual.rend()):r.qual;
    Aln exact=extend(idx,q,a.diag,a.rev,a.band,true,&qual);exact.votes=a.votes;exact.mapq=a.mapq;a=move(exact);
}
static int singleq(const vector<Aln>&a,int i=0) {if(a.empty())return 0;int second=-100000;for(int j=0;j<(int)a.size();j++)if(j!=i)second=max(second,a[j].score);int diff=a[i].score-second;return max(0,min(60,diff*3));}
struct FragmentModel { double mean=350,sd=100; int minfrag=80,maxfrag=1200; };
static FragmentModel fragment;
struct PairResult {Aln a,b;bool proper=false;};
static PairResult pairmap(const Index&idx,const Read&r1,const Read&r2) {
    auto a=shortmap(idx,r1),b=shortmap(idx,r2); int L1=r1.seq.size(),L2=r2.seq.size();
    // Rescue a missing or poorly supported mate in the fragment neighborhood.
    auto rescue=[&](const vector<Aln>&anchor,vector<Aln>&target,const Read&r){
        if(anchor.empty())return;
        bool concordant=false;
        for(int i=0;i<min(3,(int)anchor.size());i++)for(int j=0;j<min(4,(int)target.size());j++){auto&x=anchor[i];auto&y=target[j];if(x.cid==y.cid&&x.rev!=y.rev){int left=x.rev?y.pos:x.pos,right=x.rev?x.pos+x.span:y.pos+y.span;int frag=right-left;if(frag>=max(40,int(r.seq.size()/2))&&frag<=fragment.maxfrag&&left<=min(x.pos+x.span,y.pos+y.span))concordant=true;}}
        if(concordant&&!target.empty()&&singleq(target)>=25)return;
        string rc=revcomp(r.seq),rcqual(r.qual.rbegin(),r.qual.rend());int n=min(3,(int)anchor.size());
        for(int z=0;z<n;z++){auto h=anchor[z];if(h.score<anchor[0].score-12)continue;int low=h.rev?h.pos-fragment.maxfrag+h.span:h.pos+fragment.minfrag-(int)r.seq.size(),high=h.rev?h.pos-fragment.minfrag+h.span:h.pos+fragment.maxfrag-(int)r.seq.size();auto&ct=idx.ctgs[h.cid];low=max(low,ct.start);high=min(high,ct.start+ct.len-(int)r.seq.size());if(low>high)continue;
            bool rv=!h.rev;const string&q=rv?rc:r.seq;const string&qual=rv?rcqual:r.qual;
            // Coarse local seed voting uses every 11-mer of the query against the small window.
            unordered_map<uint32_t,vector<int>> tab;uint32_t x=0,mask=(1u<<22)-1;int valid=0;
            for(int j=0;j<(int)q.size();j++){int c=base(q[j]);if(c<0){valid=0;x=0;continue;}x=((x<<2)|c)&mask;if(++valid>=11)tab[x].push_back(j-10);}
            unordered_map<int,int> votes;valid=0;x=0;
            int end=min(ct.start+ct.len,high+(int)q.size()+10);
            for(int p=low;p<end;p++){int c=base(idx.ref[p]);if(c<0){valid=0;x=0;continue;}x=((x<<2)|c)&mask;if(++valid>=11){auto it=tab.find(x);if(it!=tab.end())for(int qp:it->second){int d=p-10-qp;if(d>=low&&d<=high)votes[d]++;}}}
            vector<pair<int,int>> vv;for(auto v:votes)vv.push_back({v.second,v.first});sort(vv.rbegin(),vv.rend());int done=0;vector<int> ds;
            for(auto v:vv){bool dup=false;for(int d:ds)if(abs(d-v.second)<15)dup=true;if(dup)continue;ds.push_back(v.second);Aln t=extend(idx,q,v.second,rv,14,true,&qual);t.votes=v.first;if(t.pos>=0&&t.score>=(int)r.seq.size()*.3&&t.matched>=35){bool seen=false;for(auto&u:target)if(t.cid==u.cid&&t.rev==u.rev&&abs(t.pos-u.pos)<20){seen=true;if(t.score>u.score)u=t;break;}if(!seen)target.push_back(move(t));}if(++done==3)break;}
        }
        sort(target.begin(),target.end(),[](auto&a,auto&b){return a.score>b.score;});
    };
    rescue(a,b,r2);rescue(b,a,r1);
    PairResult result;if(a.empty()&&b.empty())return result;
    if(!a.empty()){result.a=a[0];result.a.mapq=singleq(a);}if(!b.empty()){result.b=b[0];result.b.mapq=singleq(b);}
    float best=-1e9,second=-1e9;int ai=-1,bi=-1;
    for(int i=0;i<(int)a.size();i++)for(int j=0;j<(int)b.size();j++) {
        auto&x=a[i];auto&y=b[j];if(x.cid!=y.cid||x.rev==y.rev)continue;
        int left=x.rev?y.pos:x.pos,right=x.rev?x.pos+x.span:y.pos+y.span,frag=right-left;
        if((x.rev?y.pos>x.pos:x.pos>y.pos)||frag<max(40,min(L1,L2)/2)||frag>fragment.maxfrag)continue;
        double z=(frag-fragment.mean)/fragment.sd;float penalty=min(50.0,z*z*1.5);
        float sc=x.score+y.score-penalty;
        if(sc>best){second=best;best=sc;ai=i;bi=j;}else second=max(second,sc);
    }
    if(ai>=0) {
        int singlebest=(a.empty()?0:a[0].score)+(b.empty()?0:b[0].score);
        if(best+24>=singlebest){result.a=a[ai];result.b=b[bi];result.proper=true;int pq=max(0,min(60,(int)((best-second)*2)));
            result.a.mapq=max(pq,max(0,singleq(a,ai)));result.b.mapq=max(pq,max(0,singleq(b,bi)));
        }
    }
    finalize(idx,r1,result.a);finalize(idx,r2,result.b);
    return result;
}
// Global affine alignment between exact chain anchors. The band spans both endpoints.
static void aligngap(const string&q,int qs,int n,const string&r,int rs,int m,vector<pair<char,int>>&ops) {
    if(!n){opadd(ops,'D',m);return;}if(!m){opadd(ops,'I',n);return;}
    if(n==m){int diff=0;for(int i=0;i<n;i++)diff+=q[qs+i]!=r[rs+i];if(diff<=2||diff*20<=n){opadd(ops,'M',n);return;}}
    if(max(n,m)>3000||abs(n-m)>512){opadd(ops,'M',min(n,m));opadd(ops,'I',max(0,n-m));opadd(ops,'D',max(0,m-n));return;}
    int band=max(12,abs(n-m)+10),bw=2*band+3;const int INF=10000000;
    vector<int> prev(bw,INF),cur(bw,INF),eprev(bw,INF),ecur(bw,INF);vector<uint8_t> trace((n+1)*bw,0);
    for(int j=0;j<=min(m,band);j++){int t=j+band+1;prev[t]=j?5+j:0;trace[t]=3|8;}
    for(int i=1;i<=n;i++){
        fill(cur.begin(),cur.end(),INF);fill(ecur.begin(),ecur.end(),INF);int f=INF;
        for(int t=1;t<bw-1;t++){
            int j=i+t-band-1;if(j<0||j>m)continue;if(j==0){cur[t]=5+i;ecur[t]=5+i;trace[i*bw+t]=2|4;continue;}
            int eo=prev[t+1]+6,ee=eprev[t+1]+1;int e=min(eo,ee);ecur[t]=e;
            int fo=cur[t-1]+6,fe=f+1;f=min(fo,fe);
            int v=prev[t]+(q[qs+i-1]==r[rs+j-1]?0:4);uint8_t tr=1;
            if(e<v){v=e;tr=2;}if(f<v){v=f;tr=3;}if(ee<eo)tr|=4;if(fe<fo)tr|=8;cur[t]=v;trace[i*bw+t]=tr;
        }
        prev.swap(cur);eprev.swap(ecur);
    }
    int i=n,j=m,state=0;vector<pair<char,int>> rev;
    while(i>0||j>0){if(i==0){opadd(rev,'D',j);break;}if(j==0){opadd(rev,'I',i);break;}int t=j-i+band+1;if(t<1||t>=bw-1){opadd(rev,'M',min(i,j));opadd(rev,'I',max(0,i-j));opadd(rev,'D',max(0,j-i));break;}
        uint8_t tr=trace[i*bw+t];int c=state?state:tr&3;if(c==1){opadd(rev,'M',1);i--;j--;state=0;}else if(c==2){opadd(rev,'I',1);i--;state=tr&4?2:0;}else{opadd(rev,'D',1);j--;state=tr&8?3:0;}
    }
    reverse(rev.begin(),rev.end());for(auto p:rev)opadd(ops,p.first,p.second);
}

struct Chain { vector<Hit> h;float score=0;int cid=-1;bool rev=false; };
static Aln longmap(const Index&idx,const Read&r,const string&tech,bool broad=false) {
    int L=r.seq.size();auto ss=idx.seeds(r.seq); vector<Hit> hits;hits.reserve(L*2);int rare=0,rlo=L,rhi=0;for(auto&s:ss)if(s.hi-s.lo<=12){rare++;rlo=min(rlo,s.q);rhi=max(rhi,s.q);}int maxocc=!broad&&rare>=max(6,L/700)&&rhi-rlo>L*.7?12:160;
    for(auto&s:ss){int n=s.hi-s.lo;if(n>maxocc)continue;float weight=1.0f/(1+log2(n)*.15f);
        for(uint32_t z=s.lo;z<s.hi;z++){uint64_t v=idx.a[z];bool rv=(v&1)^s.rev;int p=(v&PMASK)>>1,q=rv?L-K-s.q:s.q;hits.push_back({p-q,q,p,rv,weight});}}
    Aln out;if(hits.empty())return out;
    const int B=256;unordered_map<uint64_t,float> hist;
    for(auto&h:hits){int bin=(h.d+(1<<27))/B;uint64_t key=(uint64_t(h.rev)<<32)|uint32_t(bin);hist[key]+=K*h.weight;}
    vector<pair<float,uint64_t>> peaks;peaks.reserve(hist.size());for(auto kv:hist){float smooth=kv.second;for(int off:{-1,1}){auto it=hist.find(kv.first+off);if(it!=hist.end())smooth+=it->second;}peaks.push_back({smooth,kv.first});}sort(peaks.rbegin(),peaks.rend());
    vector<pair<int,bool>> taken;vector<Chain> chains;int radius=max(384,min(3500,int(L*.035)));
    for(auto pk:peaks){bool rv=pk.second>>32;int d=int(uint32_t(pk.second))*B-(1<<27)+B/2;bool near=false;for(auto t:taken)if(rv==t.second&&abs(d-t.first)<radius)near=true;if(near)continue;taken.push_back({d,rv});if(taken.size()>12)break;
        vector<Hit> v;for(auto&h:hits)if(h.rev==rv&&abs(h.d-d)<=radius)v.push_back(h);
        sort(v.begin(),v.end(),[](auto&a,auto&b){return a.p!=b.p?a.p<b.p:a.q<b.q;});
        if(v.size()<2)continue;vector<int> cids(v.size());for(int z=0;z<(int)v.size();z++)cids[z]=idx.contig(v[z].p);vector<float> dp(v.size());vector<int> prev(v.size(),-1);int best=0;
        for(int i=0;i<(int)v.size();i++) {dp[i]=K*v[i].weight;int skipped=0;
            for(int j=i-1;j>=0&&i-j<=160;j--){int dr=v[i].p-v[j].p,dq=v[i].q-v[j].q;if(dr>25000)break;if(dr<=0||dq<=0||cids[i]!=cids[j])continue;int delta=abs(dr-dq);if(delta>max(80,max(dr,dq)/6))continue;
                float gain=min(K,min(dr,dq))*v[i].weight;float gap=delta*.45f+log2(1+max(dr,dq))*.12f;
                float sc=dp[j]+gain-gap;if(sc>dp[i]){dp[i]=sc;prev[i]=j;skipped=0;}else if(++skipped>70)break;
            }
            if(dp[i]>dp[best])best=i;
        }
        Chain ch;ch.score=dp[best];ch.rev=rv;for(int i=best;i>=0;i=prev[i]){ch.h.push_back(v[i]);if(prev[i]<0)break;}reverse(ch.h.begin(),ch.h.end());ch.cid=idx.contig(ch.h[0].p);
        if(ch.h.size()>1)chains.push_back(move(ch));
    }
    if(chains.empty()){if(maxocc==12)return longmap(idx,r,tech,true);return out;}
    sort(chains.begin(),chains.end(),[](auto&a,auto&b){return a.score>b.score;});auto&ch=chains[0];auto first=ch.h.front(),last=ch.h.back();if(maxocc==12&&(last.q-first.q<L*.65||ch.score<L*.015))return longmap(idx,r,tech,true);auto&ct=idx.ctgs[ch.cid];
    int start=max(ct.start,first.p-first.q),end=min(ct.start+ct.len,last.p+(L-last.q));
    if(end<=start)return out;int qlo=max(0,first.q-(first.p-start)),qhi=min(L,last.q+(end-last.p));int span=end-start,qlen=qhi-qlo;if(span<=0||qlen<=0)return out;
    string oriented=ch.rev?revcomp(r.seq):r.seq;
    vector<pair<char,int>> ops;opadd(ops,'S',qlo);int qp=qlo,rp=start;
    for(auto h:ch.h){if(h.p<ct.start||h.p+K>ct.start+ct.len)continue;
        if(h.q<qp||h.p<rp){if(h.p-h.q==rp-qp&&h.q+K>qp){int n=h.q+K-qp;opadd(ops,'M',n);qp+=n;rp+=n;}continue;}
        aligngap(oriented,qp,h.q-qp,idx.ref,rp,h.p-rp,ops);opadd(ops,'M',K);qp=h.q+K;rp=h.p+K;
    }
    end=min(ct.start+ct.len,rp+L-qp);qhi=qp+end-rp;
    aligngap(oriented,qp,qhi-qp,idx.ref,rp,end-rp,ops);opadd(ops,'S',L-qhi);span=end-start;
    out.pos=start;out.cid=ch.cid;out.rev=ch.rev;out.span=span;out.cigar=opstring(ops);out.score=ch.score;out.matched=last.q-first.q+K;
    float second=0;for(int i=1;i<(int)chains.size();i++){auto&cc=chains[i];if(cc.rev==ch.rev&&cc.cid==ch.cid&&abs(cc.h.front().d-first.d)<max(100,L/2))continue;second=max(second,cc.score);}
    float coverage=float(last.q-first.q+K)/L;out.mapq=max(0,min(60,int(60*(1-second/ch.score)*min(1.0f,coverage*1.4f))));if(coverage<.3)out.mapq=min(out.mapq,5);return out;
}
static void samline(string&out,const Index&idx,const Read&r,const Aln&a,int mate,const Aln*other,bool proper) {
    int flag=mate?(1|(mate==1?64:128)):0;if(a.pos<0)flag|=4;else if(a.rev)flag|=16;
    if(other){if(other->pos<0)flag|=8;else if(other->rev)flag|=32;}if(proper)flag|=2;
    out+=r.name;out+='\t';out+=to_string(flag);out+='\t';out+=a.pos<0?"*":idx.ctgs[a.cid].name;out+='\t';out+=to_string(a.pos<0?0:a.pos-idx.ctgs[a.cid].start+1);out+='\t';out+=to_string(a.mapq);out+='\t';out+=a.pos<0?"*":a.cigar;
    out+='\t';if(other&&other->pos>=0){out+=(a.cid==other->cid?"=":idx.ctgs[other->cid].name);out+='\t';out+=to_string(other->pos-idx.ctgs[other->cid].start+1);out+='\t';int tlen=0;if(a.pos>=0&&a.cid==other->cid){tlen=max(a.pos+a.span,other->pos+other->span)-min(a.pos,other->pos);if(a.pos>other->pos)tlen=-tlen;}out+=to_string(tlen);}else out+="*\t0\t0";
    out+="\t*\t*\n";
}
int main(int argc,char**argv) {
    if(argc<5){cerr<<"usage: mapper ref out threads tech\n";return 1;}
    try{
        ios::sync_with_stdio(false);cin.tie(nullptr);auto t0=chrono::steady_clock::now();Index idx;idx.load(argv[1]);string tech=argv[4];bool paired=tech=="illumina";int threads=max(1,atoi(argv[3])-1);
        ofstream output(argv[2]);if(!output)throw runtime_error("cannot open output");output<<"@HD\tVN:1.6\tSO:unsorted\n";for(auto&c:idx.ctgs)output<<"@SQ\tSN:"<<c.name<<"\tLN:"<<c.len<<"\n";
        vector<pair<Read,Read>> initial;
        if(paired){
            for(int j=0;j<2048;j++){Read a,b;if(!getline(cin,a.name))break;if(!getline(cin,a.seq)||!getline(cin,a.qual))throw runtime_error("truncated reads");getline(cin,b.name);getline(cin,b.seq);getline(cin,b.qual);
                for(Read* r:{&a,&b}){if(!r->name.empty()&&r->name[0]=='@')r->name.erase(0,1);r->name=r->name.substr(0,r->name.find_first_of(" \t\r"));}initial.push_back({move(a),move(b)});
            }
            vector<int> sizes;
            for(auto&r:initial){auto a=shortmap(idx,r.first),b=shortmap(idx,r.second);if(a.empty()||b.empty()||singleq(a)<30||singleq(b)<30)continue;auto x=a[0],y=b[0];if(x.cid!=y.cid||x.rev==y.rev)continue;
                int left=x.rev?y.pos:x.pos,right=x.rev?x.pos+x.span:y.pos+y.span;int len=right-left;if(len>=80&&len<2500)sizes.push_back(len);
            }
            if(sizes.size()>=30){sort(sizes.begin(),sizes.end());fragment.mean=sizes[sizes.size()/2];fragment.sd=max(20.0,(sizes[sizes.size()*3/4]-sizes[sizes.size()/4])/1.349);fragment.minfrag=max(30,int(fragment.mean-6*fragment.sd));fragment.maxfrag=max(500,int(fragment.mean+6*fragment.sd));}
            cerr<<"fragment mean "<<fragment.mean<<", sd "<<fragment.sd<<", range "<<fragment.minfrag<<".."<<fragment.maxfrag<<"\n";
        }
        size_t initialpos=0;
        mutex inmut,outmut;atomic<uint64_t> done{0};
        auto worker=[&](){while(true){vector<pair<Read,Read>> batch;batch.reserve(paired?256:4);{
            lock_guard<mutex> lock(inmut);for(int j=0;j<(paired?256:4);j++){if(initialpos<initial.size()){batch.push_back(move(initial[initialpos++]));continue;}Read a,b;if(!getline(cin,a.name))break;if(!getline(cin,a.seq)||!getline(cin,a.qual))throw runtime_error("truncated reads");if(a.name.size()&&a.name[0]=='@')a.name.erase(0,1);a.name=a.name.substr(0,a.name.find_first_of(" \t\r"));
                if(paired){getline(cin,b.name);getline(cin,b.seq);getline(cin,b.qual);if(b.name.size()&&b.name[0]=='@')b.name.erase(0,1);b.name=b.name.substr(0,b.name.find_first_of(" \t\r"));}batch.push_back({move(a),move(b)});}}
            if(batch.empty())break;string buffer;buffer.reserve(batch.size()*150);
            for(auto&r:batch){if(paired){auto p=pairmap(idx,r.first,r.second);samline(buffer,idx,r.first,p.a,1,&p.b,p.proper);samline(buffer,idx,r.second,p.b,2,&p.a,p.proper);}else{auto a=longmap(idx,r.first,tech);samline(buffer,idx,r.first,a,0,nullptr,false);}}
            {lock_guard<mutex> lock(outmut);output<<buffer;}uint64_t d=done.fetch_add(batch.size())+batch.size();if(paired&&d%32768==0)cerr<<"mapped "<<d<<" pairs\n";
        }};
        vector<thread> pool;for(int i=0;i<threads;i++)pool.emplace_back(worker);for(auto&t:pool)t.join();
        cerr<<"finished "<<done<<" "<<(paired?"pairs":"reads")<<" in "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<" sec\n";
    }catch(exception&e){cerr<<"mapper: "<<e.what()<<"\n";return 1;}return 0;
}
