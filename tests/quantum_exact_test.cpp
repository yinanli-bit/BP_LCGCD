extern "C" {
#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/tep.h"
#include "../src/decoders/quantum_bounds.h"
}
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static unsigned long checks, suffixes, cases, strict, dai, misses, unsafe;
#define CHECK(x) do { if (!(x)) { std::fprintf(stderr,"%d: %s\n",__LINE__,#x); std::exit(1); } ++checks; } while (0)

#ifdef EXACT_WRAP
static unsigned ge_calls, bp_calls, searches;
static int fail_at;
extern "C" {
void *__real_malloc(size_t);
void *__wrap_malloc(size_t n)
{
    if (fail_at && !--fail_at) return nullptr;
    return __real_malloc(n);
}
Gf2Status __real_binary_matrix_systematize(const BinaryMatrix *,BinarySystematic *);
Gf2Status __wrap_binary_matrix_systematize(const BinaryMatrix *h,BinarySystematic *f)
{
    ++ge_calls;
    return __real_binary_matrix_systematize(h,f);
}
QuantumStatus __real_qbp_decode(QbpWorkspace *,const QbpConfig *,const QbpPrior *,const BitVector *,QbpResult *);
QuantumStatus __wrap_qbp_decode(QbpWorkspace *w,const QbpConfig *c,const QbpPrior *p,const BitVector *s,QbpResult *r)
{
    ++bp_calls;
    CHECK(!c->fixed_iterations);
    return __real_qbp_decode(w,c,p,s,r);
}
TepStatus __real_tep_generator_init_exact(TepGenerator *,const double *,size_t);
TepStatus __wrap_tep_generator_init_exact(TepGenerator *g,const double *w,size_t k)
{
    ++searches;
    return __real_tep_generator_init_exact(g,w,k);
}
}
#endif

static void exact_order()
{
    // Mask 7 costs strictly more than 8 despite a rounded tie at 1.
    // Check all 32 masks, spanning subnormal through large normal.
    double weights[] = {0x1p-1074,.5,.5,1,0x1p1000};
    TepGenerator g{};
    CHECK(tep_generator_init_exact(&g,weights,5)==TEP_OK);
    uint8_t bits[5];
    BitVector v{5,bits};
    std::vector<int> masks;
    for (int m=0;m<32;++m) masks.push_back(m);
    auto key=[](int m) { return 32*(m>>4)+4*((m>>3)&1)+2*(((m>>1)&1)+((m>>2)&1))+(m&1); };
    std::stable_sort(masks.begin(),masks.end(),[&](int a,int b){return key(a)<key(b);});
    for (int mask:masks) {
        double peek, cost;
        CHECK(tep_generator_peek(&g,&peek)==TEP_OK);
        CHECK(tep_generator_next(&g,&v,&cost)==TEP_OK && cost==peek);
        for (int j=0;j<5;++j) CHECK(bits[j]==((mask>>j)&1));
        CHECK(cost==((mask&16)?0x1p1000:((key(mask)/2)*.5+(mask&1)*0x1p-1074)));
    }
    tep_generator_free(&g);
}

static BinaryMatrix load(const char *path)
{
    FILE *f=std::fopen(path,"r");
    BinaryMatrix h{};
    CHECK(f && binary_matrix_load(f,&h)==GF2_OK);
    std::fclose(f);
    return h;
}

using Word=std::array<Pauli,5>;
struct Item {
    Word word{};
    long double partial{};
    double swt{}, weight{};
    unsigned mask{};
};

static int bit(Pauli p,int col)
{
    return p==PAULI_Y || p==(col<5?PAULI_X:PAULI_Z);
}

// Enumerate the entire physical space, filter by symplectic product
// against original rows. No T, P, inverse mapping or production syndrome.
static std::vector<Item> oracle(const QuantumExactWorkspace &w, const BitVector &s, const QbpResult &p)
{
    std::vector<Item> list;
    double costs[5][4];
    for (int i=0;i<5;++i) {
        double a[]={0,p.post_x[i],p.post_y[i],p.post_z[i]};
        double low=*std::min_element(a,a+4);
        for (int l=0;l<4;++l) costs[i][l]=a[l]-low;
        for (int col:{i,i+5}) {
            long double mass[2]={};
            for (int l=0;l<4;++l) mass[bit(Pauli(l),col)]+=std::exp(-(long double)a[l]);
            long double llr=std::log(mass[0]/mass[1]);
            CHECK(std::abs(std::abs(llr)-w.rel[col])<1e-13L);
            CHECK(w.reference.data[col]==(llr<0));
        }
    }
    for (int m=0;m<1024;++m) {
        Item a;
        for (int i=0;i<5;++i) {
            Pauli l=Pauli((m>>(2*i))&3);
            a.word[i]=l;
            a.swt+=costs[i][l];
            a.weight+=l!=PAULI_I;
        }
        bool ok=true;
        for (size_t r=0;r<s.length;++r) {
            int check=s.data[r];
            for (int i=0;i<5;++i)
                check^=(w.code->hx.data[5*r+i]&bit(a.word[i],5))^(w.code->hz.data[5*r+i]&bit(a.word[i],0));
            if (check) { ok=false; break; }
        }
        if (!ok) continue;
        // Independently rank the actual binary64 marginals after checking
        // their conversion above. Moderate exponents fit extended precision.
        for (int j=4;j<10;++j) {
            int col=w.form.sys_to_orig[j];
            if (bit(a.word[col%5],col)==w.reference.data[col]) continue;
            unsigned rank=0;
            for (int h=4;h<10;++h) {
                int other=w.form.sys_to_orig[h];
                rank+=w.rel[other]<w.rel[col] || (w.rel[other]==w.rel[col] && h<j);
            }
            a.mask|=1u<<rank;
            a.partial+=w.rel[col];
        }
        list.push_back(a);
    }
    CHECK(list.size()==64);
    std::sort(list.begin(),list.end(),[](const Item &a,const Item &b){
        return a.partial!=b.partial?a.partial<b.partial:a.mask<b.mask;
    });
    CHECK(list[0].mask==0);
    return list;
}

static void verify(QuantumExactWorkspace &w, QbpResult &p, BitVector &s, int sample, int syn)
{
    QuantumExactResult out{};
    Pauli trace[64*5];
    double partial[64];
    QuantumExactTrace sink{64,trace,partial};
    QuantumExactConfig cfg{64,POSTERIOR_SWT,QUANTUM_STOP_DISABLED};
    CHECK(quantum_exact_search(&w,&cfg,&p,&s,&sink,&out)==DECODE_SUCCESS);
    CHECK(out.evaluated==64 && out.proven && out.reason==DECODE_STOP_EXHAUSTED);
    auto list=oracle(w,s,p);
    uint8_t mask[10];
    double dai_threshold;
    size_t projected;
    long double correction=quantum_stop_correction(5,w.swt,w.reference.data,w.rel,w.form.sys_to_orig+4,
        6,mask,QUANTUM_STOP_DAI,&dai_threshold,&projected);
    double expected=0;
    size_t count=0;
    for (int i=0;i<5;++i) {
        if (w.form.orig_to_sys[i]>=4 && w.form.orig_to_sys[i+5]>=4) continue;
        ++count;
        double weights[]={0,p.post_x[i],p.post_y[i],p.post_z[i]};
        std::sort(weights,weights+4);
        double r=std::sqrt(weights[1]-weights[0]);
        expected+=r/(1+std::exp(r));
    }
    CHECK(count==projected && std::abs(expected-dai_threshold)<1e-14);
    double remaining=INFINITY;
    for (int i=63;i>=0;--i) {
        CHECK(std::equal(list[i].word.begin(),list[i].word.end(),trace+5*i));
        CHECK(partial[i]<=list[i].partial && std::nextafter(partial[i],INFINITY)>list[i].partial);
        remaining=std::min(remaining,list[i].swt);
        CHECK(quantum_remaining_bound(correction,partial[i])<=remaining);
        ++suffixes;
        if (partial[i]>remaining && !unsafe++)
            std::printf("Raw lower bound invalid: sample=%d syndrome=%d next_index=%d partial=%.17g remaining_min=%.17g\n",
                        sample,syn,i+1,partial[i],remaining);
    }
    for (size_t limit:{1,2,7,16,31,63,64,65}) {
        double off=0;
        size_t off_index=0;
        for (int mode:{0,1,2,3}) {
            cfg={limit,mode==0?PRIOR_WEIGHT:POSTERIOR_SWT,mode<2?QUANTUM_STOP_DISABLED:
                      mode==2?QUANTUM_STOP_TRIVIAL:QUANTUM_STOP_DAI};
            auto status=quantum_exact_search(&w,&cfg,&p,&s,nullptr,&out);
            CHECK(status==DECODE_SUCCESS || status==DECODE_TRUNCATED);
            CHECK(out.evaluated && out.evaluated<=std::min(limit,size_t(64)) && out.recovery);
            CHECK(out.pops==out.evaluated && out.pushes>=out.pops && out.heap_peak>=1);
            if (mode<2) CHECK(out.evaluated==std::min(limit,size_t(64)) && !out.peeks);
            double best=INFINITY;
            size_t index=0,updates=0;
            for (size_t j=0;j<out.evaluated;++j) {
                double score=mode==0?list[j].weight:list[j].swt;
                if (score<best) { best=score; index=j+1; updates+=j!=0; }
            }
            CHECK(best==out.cost && index==out.best_index && updates==out.updates);
            CHECK(std::equal(list[index-1].word.begin(),list[index-1].word.end(),out.recovery));
            if (out.early==QUANTUM_EARLY_TRIVIAL) {
                CHECK(out.proven && out.lower_bound>=best && out.reason==DECODE_STOP_BOUND);
                ++strict;
            } else if (out.early==QUANTUM_EARLY_DAI) {
                CHECK(mode==3 && !out.proven && out.lower_bound<best && out.reason==DECODE_STOP_NONE);
                CHECK(out.dai_threshold==dai_threshold && out.dai_qubits==count);
                ++dai;
                if (best>off && !misses++)
                    std::printf("DAI misses better SWT: sample=%d syndrome=%d L=%zu stop=%zu cost=%.17g off_index=%zu off=%.17g\n",
                                sample,syn,limit,out.evaluated,best,off_index,off);
            } else if (out.evaluated==64) CHECK(out.proven && out.reason==DECODE_STOP_EXHAUSTED);
            else CHECK(!out.proven && out.reason==DECODE_STOP_BUDGET && status==DECODE_TRUNCATED);
            if (mode==1) { off=best; off_index=index; }
            if (mode==2) CHECK(off==best && off_index==index);
            ++cases;
        }
    }
}

static void failures_and_bp(QuantumExactWorkspace &w, BitVector s)
{
    QuantumExactConfig cfg{16,PRIOR_WEIGHT,QUANTUM_STOP_DISABLED};
    QuantumExactResult out;
    double a[]={3,3,3,3,3};
    QbpResult p{};
    p.length=5;
    p.post_x=p.post_y=p.post_z=a;
    auto run=[&]{return quantum_exact_search(&w,&cfg,&p,&s,nullptr,&out);};
    s.data[4]^=1;
    CHECK(run()==DECODE_INCONSISTENT_SYNDROME);
    s.data[4]^=1;
    cfg.limit=0;
    CHECK(run()==DECODE_INVALID_ARGUMENT);
    cfg.limit=16;
    for (auto stop:{QUANTUM_STOP_TRIVIAL,QUANTUM_STOP_DAI}) {
        cfg.stop=stop;
        CHECK(run()==DECODE_INVALID_ARGUMENT);
    }
    cfg.score=POSTERIOR_SWT;
    a[1]=NAN;
    CHECK(run()==DECODE_INVALID_ARGUMENT);
    a[1]=3;
    CHECK(std::fesetround(FE_DOWNWARD)==0);
    CHECK(run()==DECODE_TRUNCATED && out.bound_unavailable && !out.peeks && out.evaluated==16);
    CHECK(std::fesetround(FE_TONEAREST)==0);
#ifdef EXACT_WRAP
    cfg.stop=QUANTUM_STOP_DISABLED;
    // order allocation, root expansion, and both branches of next expansion
    for (int i:{1,2,3,4}) {
        fail_at=i;
        CHECK(run()==DECODE_ALLOCATION_FAILED && out.reason==DECODE_STOP_RESOURCE && !out.recovery);
        CHECK(run()==DECODE_TRUNCATED && out.recovery && out.evaluated==16);
    }
#endif
    QbpPrior prior{5,a,a,a};
    QbpConfig bp{};
    bp.max_iterations=8;
    bp.nms_scale=.625;
    bp.fixed_iterations=true;
    CHECK(quantum_bp_exact_decode(&w,&cfg,&bp,&prior,&s,&out)==DECODE_INVALID_ARGUMENT);
    bp.fixed_iterations=false;
    unsigned invoked=0, direct=0;
#ifdef EXACT_WRAP
    bp_calls=searches=0;
#endif
    for (unsigned frame=0;frame<128;++frame) {
        Pauli e[5];
        CHECK(quantum_depolarizing_sample(.12,2026,frame,5,e)==QUANTUM_OK);
        CHECK(quantum_code_syndrome(w.code,e,5,&s)==QUANTUM_OK);
        auto status=quantum_bp_exact_decode(&w,&cfg,&bp,&prior,&s,&out);
        CHECK((status==DECODE_SUCCESS || status==DECODE_TRUNCATED) && out.recovery);
        if (out.post_invoked) {
            if (!invoked) std::printf("First BP failure (5-qubit plus redundant row, prior LLR=3): frame=%u\n",frame);
            ++invoked;
            CHECK(out.bp_iterations==8 && out.evaluated>0);
        } else {
            ++direct;
            CHECK(out.bp_iterations<=8 && !out.evaluated && out.recovery==w.bp.hard_estimate);
        }
#ifdef EXACT_WRAP
        CHECK(bp_calls==frame+1 && searches==invoked);
#endif
    }
    CHECK(invoked && direct);
    std::printf("BP frames=128 direct=%u failed=%u search invocations=%u\n",direct,invoked,invoked);
}

int main(int argc,char **argv)
{
    CHECK(argc==3);
    exact_order();
    BinaryMatrix x=load(argv[1]),z=load(argv[2]);
    uint8_t xx[25],zz[25],bits[5];
    for (auto pair:{std::make_pair(x.data,xx),std::make_pair(z.data,zz)}) {
        std::memcpy(pair.second,pair.first,20);
        std::memcpy(pair.second+20,pair.first,5);
    }
    uint32_t random=2026;
    for (int rows:{4,5}) {
        BinaryMatrix hx{size_t(rows),5,xx},hz{size_t(rows),5,zz};
        QuantumCode code{};
        CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
        QuantumExactWorkspace w{};
        CHECK(quantum_exact_init(&w,&code)==DECODE_SUCCESS && w.form.rank==4);
#ifdef EXACT_WRAP
        ge_calls=0;
#endif
        BitVector s{size_t(rows),bits};
        for (int sample=0;sample<24;++sample) {
            double a[15];
            for (int i=0;i<15;++i) {
                random=random*1664525u+1013904223u;
                a[i]=sample==0?0:sample==1?2:sample==2?(i/5==1?1:10):int(random>>24)/32.-4.;
            }
            QbpResult p{};
            p.length=5;
            p.post_x=a;
            p.post_y=a+5;
            p.post_z=a+10;
            for (int syn=0;syn<16;++syn) {
                for (int i=0;i<5;++i) bits[i]=(syn>>(i%4))&1;
                verify(w,p,s,sample,syn);
            }
        }
        if (rows==5) failures_and_bp(w,s);
#ifdef EXACT_WRAP
        CHECK(!ge_calls);
        std::printf("rows=%d online GE calls=%u (link wrap)\n",rows,ge_calls);
#endif
        quantum_exact_free(&w);
        quantum_code_free(&code);
    }
    binary_matrix_free(&x);
    binary_matrix_free(&z);
    CHECK(strict && dai && misses && unsafe);
    std::printf("PASS checks=%lu prefix cases=%lu suffix bounds=%lu strict=%lu dai=%lu dai misses=%lu unsafe raw=%lu\n",
                checks,cases,suffixes,strict,dai,misses,unsafe);
}
