/* White-box access to the actual shared basis/trellis, with independent
 * original-error enumeration and dense-rank oracles. No test-only decoder API. */
#include "../src/decoders/quantum_lcosd.cpp"

#include <array>
#include <bitset>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <set>
#include <vector>

static size_t checks,decodes,full_candidates,later_winners,ge_calls;
#define CHECK(c) do { if (!(c)) { \
    std::fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); std::exit(EXIT_FAILURE); \
} ++checks; } while (0)

#ifdef QOSD_TRACK_GE
extern "C" Gf2Status __real_binary_matrix_systematize(const BinaryMatrix *,BinarySystematic *);
extern "C" Gf2Status __wrap_binary_matrix_systematize(const BinaryMatrix *h,BinarySystematic *form)
{
    ++ge_calls;
    return __real_binary_matrix_systematize(h,form);
}
#endif

static unsigned bit(unsigned value,size_t i) { return (value>>i)&1u; }
static const unsigned xbit[]={0,1,1,0},zbit[]={0,0,1,1};
static const char labels[]="IXYZ";
struct Fixture { size_t n,m; const char *rows; };
static const Fixture fixtures[]={
    {5,6,"XZZXI" "ZZXIX" "ZXIXZ" "XIXZZ" "YIYXX" "IIIII"},
    {3,2,"XYZ" "ZXI"},
    {2,4,"XZ" "ZX" "YY" "II"},
    {6,8,"XXXXII" "ZZIIII" "IIXXXX" "IIZZII" "IIIIZZ" "XXIIXX" "ZZZZII" "IIIIII"},
    {2,1,"II"}
};

static void make_code(QuantumCode &code,const Fixture &f,bool permuted)
{
    std::vector<uint8_t> hx(f.m*f.n),hz(hx.size());
    for (size_t r=0; r<f.m; ++r)
        for (size_t j=0; j<f.n; ++j) {
            size_t rr=permuted ? f.m-1-r : r, jj=permuted ? f.n-1-j : j;
            unsigned p=std::strchr(labels,f.rows[r*f.n+jj])-labels;
            hx[rr*f.n+j]=xbit[p]; hz[rr*f.n+j]=zbit[p];
        }
    BinaryMatrix mx={f.m,f.n,hx.data()},mz={f.m,f.n,hz.data()};
    CHECK(quantum_code_init(&code,&mx,&mz)==QUANTUM_OK);
}

struct Posterior {
    std::vector<double> x,y,z;
    std::vector<Pauli> hard;
    QbpResult view{};
    explicit Posterior(size_t n,bool tied=false) : x(n),y(n),z(n),hard(n)
    {
        for (size_t i=0; i<n; ++i) {
            x[i]=tied ? 0 : .61-.74*i+.117*i*i;
            y[i]=tied ? 0 : -.39+.83*i-.073*i*i;
            z[i]=tied ? 0 : 1.2*std::sin(i+.31)+.19*i;
            double values[]={0,x[i],y[i],z[i]};
            hard[i]=static_cast<Pauli>(std::min_element(values,values+4)-values);
        }
        view={n,32,0,hard.data(),x.data(),y.data(),z.data(),nullptr,nullptr};
    }
};

static size_t syndrome(const QuantumCode &code,unsigned error)
{
    static const unsigned anti[4][4]={{0,0,0,0},{0,0,1,1},{0,1,0,1},{0,1,1,0}};
    static const unsigned pauli[]={0,3,1,2};
    size_t result=0,n=code.graph.cols;
    for (size_t r=0; r<code.graph.rows; ++r) {
        unsigned parity=0;
        for (size_t j=0; j<n; ++j) {
            unsigned s=pauli[2*code.hx.data[r*n+j]+code.hz.data[r*n+j]];
            unsigned e=pauli[2*bit(error,j)+bit(error,n+j)];
            parity^=anti[s][e];
        }
        result|=size_t{parity}<<r;
    }
    return result;
}

/* Independent rank for every candidate complement, never a production GE. */
static size_t rank_of(const BinaryMatrix &h,unsigned subset)
{
    std::vector<unsigned> a(h.rows);
    for (size_t r=0; r<h.rows; ++r)
        for (size_t j=0; j<h.cols; ++j)
            if (bit(subset,j) && h.data[r*h.cols+j]) a[r]|=1u<<j;
    size_t rank=0;
    for (size_t j=0; j<h.cols; ++j) {
        size_t pivot=rank;
        while (pivot<h.rows && !bit(a[pivot],j)) ++pivot;
        if (pivot==h.rows) continue;
        std::swap(a[pivot],a[rank]);
        for (size_t r=rank+1; r<h.rows; ++r)
            if (bit(a[r],j)) a[r]^=a[rank];
        ++rank;
    }
    return rank;
}

static unsigned pack(const Pauli *error,size_t n)
{
    unsigned result=0;
    for (size_t i=0; i<n; ++i) result|=(xbit[error[i]]<<i)|(zbit[error[i]]<<(n+i));
    return result;
}

static long double score(unsigned error,const Posterior &post,QuantumScoreMode mode)
{
    static const size_t pauli[]={0,3,1,2};
    long double total=0;
    for (size_t i=0; i<post.view.length; ++i) {
        unsigned x=bit(error,i),z=bit(error,post.view.length+i);
        if (mode==PRIOR_WEIGHT) total+=x|z;
        else {
            long double weights[]={0,post.x[i],post.y[i],post.z[i]};
            total+=weights[pauli[2*x+z]]-*std::min_element(weights,weights+4);
        }
    }
    return total;
}

struct Oracle {
    struct Pattern { unsigned bits; long double cost; };
    std::vector<Pattern> patterns;
    std::vector<long double> weights;
    unsigned reference=0,information=0;

    Oracle(const QuantumDecoderWorkspace &w,const Posterior &post,size_t target,bool verify_basis)
        : weights(2*post.view.length)
    {
        size_t n=post.view.length,N=2*n,r=w.syndrome_form.rank,m=w.code->graph.rows;
        for (size_t i=0; i<n; ++i) {
            long double x=std::exp(-static_cast<long double>(post.x[i]));
            long double y=std::exp(-static_cast<long double>(post.y[i]));
            long double z=std::exp(-static_cast<long double>(post.z[i]));
            long double llr[]={std::log((1+z)/(x+y)),std::log((1+x)/(y+z))};
            for (size_t p=0; p<2; ++p) {
                weights[p*n+i]=std::fabs(llr[p]);
                if (llr[p]<0) reference|=1u<<(p*n+i);
            }
        }
        for (size_t j=0; j<w.trellis.length; ++j)
            information|=1u<<w.trellis.original_columns[j];
        CHECK(std::bitset<32>(information).count()==N-r+w.config.delta);
        CHECK(w.trellis.length==N-r+w.config.delta);
        CHECK(w.trellis.delta==w.config.delta && w.trellis.state_count==(size_t{1}<<w.config.delta));
        const BinarySystematic &form=w.syndrome_form;
        for (size_t i=0; i<m; ++i)
            for (size_t j=0; j<N; ++j) {
                unsigned value=0;
                for (size_t k=0; k<m; ++k)
                    value^=form.row_transform.data[i*m+k]*w.code->hsyn.data[k*N+form.sys_to_orig[j]];
                CHECK(value==form.reduced.data[i*N+j]);
                CHECK(form.orig_to_sys[form.sys_to_orig[j]]==j);
                if (j<r) CHECK(value==(i==j));
            }
        if (verify_basis) {
            unsigned complement=((1u<<N)-1)^information;
            CHECK(rank_of(w.code->hsyn,complement)==r-w.config.delta);
            long double actual=0,minimum=std::numeric_limits<long double>::infinity();
            for (size_t j=0; j<N; ++j) if (bit(complement,j)) actual+=weights[j];
            for (unsigned subset=0; subset<(1u<<N); ++subset) {
                if (std::bitset<32>(subset).count()!=r-w.config.delta ||
                    rank_of(w.code->hsyn,subset)!=r-w.config.delta) continue;
                long double cost=0;
                for (size_t j=0; j<N; ++j) if (bit(subset,j)) cost+=weights[j];
                minimum=std::min(minimum,cost);
            }
            CHECK(std::fabs(actual-minimum)<1e-10L);
        }
        for (unsigned error=0; error<(1u<<N); ++error) {
            if (syndrome(*w.code,error)!=target) continue;
            long double cost=0;
            for (size_t j=0; j<N; ++j)
                if (bit(information,j) && bit(reference^error,j)) cost+=weights[j];
            patterns.push_back({error,cost});
        }
        std::sort(patterns.begin(),patterns.end(),[](auto a,auto b) { return a.cost<b.cost; });
    }

    void verify_list(QuantumDecoderWorkspace &w) const
    {
        CHECK(slva_workspace_reset(&w.list,&w.trellis)==SLVA_OK);
        std::set<unsigned> seen;
        for (size_t k=0; k<patterns.size(); ++k) {
            double cost;
            CHECK(slva_next(&w.list,&w.partial,&cost)==SLVA_OK);
            unsigned value=0;
            for (size_t j=0; j<w.trellis.length; ++j) {
                size_t original=w.trellis.original_columns[j];
                value|=unsigned{w.partial.data[j]^bit(reference,original)}<<original;
            }
            auto found=std::find_if(patterns.begin(),patterns.end(),[&](auto p) {
                return (p.bits&information)==value;
            });
            CHECK(found!=patterns.end() && seen.insert(found->bits).second);
            CHECK(std::fabs(found->cost-cost)<1e-10L);
            CHECK(std::fabs(patterns[k].cost-cost)<1e-10L);
            size_t mask=0;
            for (size_t j=0; j<w.trellis.length; ++j)
                if (w.partial.data[j]) mask^=w.trellis.column_masks[j];
            CHECK(mask==w.trellis.target);
        }
        double cost;
        CHECK(slva_next(&w.list,&w.partial,&cost)==SLVA_DONE);
    }
};

static void copy_form(BinarySystematic &to,const BinarySystematic &from)
{
    binary_systematic_free(&to);
    CHECK(binary_matrix_init(&to.reduced,from.reduced.rows,from.reduced.cols)==GF2_OK);
    CHECK(binary_matrix_init(&to.row_transform,from.row_transform.rows,from.row_transform.cols)==GF2_OK);
    std::memcpy(to.reduced.data,from.reduced.data,from.reduced.rows*from.reduced.cols);
    std::memcpy(to.row_transform.data,from.row_transform.data,from.row_transform.rows*from.row_transform.cols);
    to.rank=from.rank;
    to.sys_to_orig=static_cast<size_t *>(std::malloc(from.reduced.cols*sizeof(size_t)));
    to.orig_to_sys=static_cast<size_t *>(std::malloc(from.reduced.cols*sizeof(size_t)));
    CHECK(to.sys_to_orig && to.orig_to_sys);
    std::copy_n(from.sys_to_orig,from.reduced.cols,to.sys_to_orig);
    std::copy_n(from.orig_to_sys,from.reduced.cols,to.orig_to_sys);
}

static void exhaustive(const Fixture &fixture,bool permuted)
{
    QuantumCode code{};
    make_code(code,fixture,permuted);
    Posterior post(fixture.n);
    size_t r=rank_of(code.hsyn,(1u<<code.hsyn.cols)-1),space=size_t{1}<<(code.hsyn.cols-r);
    std::set<size_t> targets;
    for (unsigned e=0; e<(1u<<code.hsyn.cols); ++e) targets.insert(syndrome(code,e));
    CHECK(targets.size()==size_t{1}<<r);
    std::set<size_t> degrees={0,r/2,r};
    for (size_t delta : degrees)
        for (uint64_t limit : {uint64_t{1},uint64_t{3},uint64_t{17},uint64_t{space},uint64_t{1024}})
            for (QuantumScoreMode mode : {PRIOR_WEIGHT,POSTERIOR_SWT}) {
                QuantumLcosdConfig config=quantum_lcosd_defaults;
                config.delta=delta; config.candidate_limit=limit; config.score_mode=mode;
                config.slva_max_candidates=4096; config.slva_max_bytes=2*1024*1024;
                QuantumLcosdWorkspace *w=nullptr;
                CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_SUCCESS);
                QuantumLcgcdConfig fixed_config=w->search.config;
                fixed_config.dynamic_basis=false;
                QuantumDecoderWorkspace fixed{};
                CHECK(quantum_decoder_init(&fixed,&code,&fixed_config)==DECODE_SUCCESS);
                bool first=true;
                for (size_t key : targets) {
                    std::vector<uint8_t> bits(code.graph.rows);
                    for (size_t i=0; i<bits.size(); ++i) bits[i]=bit(key,i);
                    BitVector measured={bits.size(),bits.data()};
                    QuantumDecodeResult out{};
                    size_t calls=ge_calls;
                    DecodeStatus status=quantum_bp_lcosd_decode(w,&post.view,&measured,&out);
#ifdef QOSD_TRACK_GE
                    CHECK(ge_calls==calls+1);
#else
                    (void)calls;
#endif
                    CHECK(status==(limit<space ? DECODE_TRUNCATED : DECODE_SUCCESS));
                    CHECK(out.stats.candidates_evaluated==std::min(limit,uint64_t{space}));
                    CHECK(out.stats.candidates_popped==out.stats.candidates_evaluated);
                    CHECK(out.postprocess_invoked && out.candidate_valid && out.syndrome_matched);
                    CHECK(out.stop_reason==(limit<space ? DECODE_STOP_BUDGET : DECODE_STOP_EXHAUSTED));
                    CHECK(out.optimality_proven==(limit>=space) && out.early_stop==QUANTUM_EARLY_NONE);
                    CHECK(out.work.budget_stops+out.work.exhausted_stops==1);
                    CHECK(out.work.lc_calls==0 && out.work.resource_stops==0);
                    CHECK(out.work.trivial_stops==0 && out.work.dai_stops==0);
                    unsigned recovery=pack(out.recovery,fixture.n);
                    Oracle oracle(w->search,post,key,first);
                    first=false;
                    CHECK(oracle.patterns.size()==space);
                    long double best=std::numeric_limits<long double>::infinity();
                    for (size_t i=0; i<out.stats.candidates_evaluated; ++i) {
                        if (i) CHECK(oracle.patterns[i].cost-oracle.patterns[i-1].cost>1e-12L);
                        best=std::min(best,score(oracle.patterns[i].bits,post,mode));
                    }
                    CHECK(std::fabs(out.cost-best)<1e-10L && syndrome(code,recovery)==key);
                    CHECK(std::fabs(score(recovery,post,mode)-best)<1e-10L);
                    later_winners+=best<score(oracle.patterns[0].bits,post,mode)-1e-10L;
                    /* Replaying the same form through fixed LC-GCD changes no
                     * candidates, ordering, reconstruction, scores or stops. */
                    copy_form(fixed.syndrome_form,w->search.syndrome_form);
                    QuantumDecodeResult replay{};
                    calls=ge_calls;
                    CHECK(quantum_lcgcd_decode(&fixed,&post.view,&measured,&replay)==status);
                    CHECK(ge_calls==calls);
                    CHECK(pack(replay.recovery,fixture.n)==recovery && replay.cost==out.cost);
                    CHECK(replay.stop_reason==out.stop_reason && replay.stats.candidates_evaluated==out.stats.candidates_evaluated);
                    CHECK(replay.work.lc_calls==1);
                    oracle.verify_list(w->search);
                    ++decodes;
                    full_candidates+=out.stats.candidates_evaluated;
                }
                quantum_decoder_free(&fixed);
                quantum_lcosd_free(w);
            }
    quantum_code_free(&code);
}

static void boundaries()
{
    QuantumCode code{};
    make_code(code,fixtures[0],false);
    Posterior post(5,true);
    std::array<uint8_t,6> bits{};
    BitVector measured={bits.size(),bits.data()};
    QuantumLcosdConfig config=quantum_lcosd_defaults;
    config.delta=2; config.candidate_limit=7;
    config.slva_max_candidates=1024; config.slva_max_bytes=1024*1024;
    QuantumLcosdWorkspace *w=nullptr;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_SUCCESS);
    QuantumDecodeResult out{};
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(out.cost==0 && out.stats.candidates_evaluated==7 && !out.optimality_proven);
    std::vector<Pauli> saved(out.recovery,out.recovery+5);
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(std::equal(saved.begin(),saved.end(),out.recovery));
    std::vector<size_t> old_order(w->search.syndrome_form.sys_to_orig,w->search.syndrome_form.sys_to_orig+10);
    Posterior changed(5);
    CHECK(quantum_bp_lcosd_decode(w,&changed.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(!std::equal(old_order.begin(),old_order.end(),w->search.syndrome_form.sys_to_orig));
    Oracle changed_basis(w->search,changed,0,true);
    post.view.syndrome_matched=1;
    size_t calls=ge_calls;
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_SUCCESS);
    CHECK(ge_calls==calls && out.stats.candidates_evaluated==0 && !out.postprocess_invoked);
    bits[0]=1;
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_INCONSISTENT_SYNDROME);
    bits[0]=0; post.view.syndrome_matched=0;
    bits[4]=1;
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_INCONSISTENT_SYNDROME);
    CHECK(!out.candidate_valid && !out.stats.candidates_evaluated);
    bits[4]=0; bits[5]=1;
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_INCONSISTENT_SYNDROME);
    bits[5]=0;
    quantum_lcosd_free(w); w=nullptr;
    config.candidate_limit=64;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_SUCCESS);
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_SUCCESS);
    CHECK(out.stats.candidates_evaluated==64 && out.stop_reason==DECODE_STOP_EXHAUSTED);
    Oracle tied(w->search,post,0,true);
    tied.verify_list(w->search);
    quantum_lcosd_free(w); w=nullptr;
    config.candidate_limit=7; config.slva_max_candidates=1;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_SUCCESS);
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(out.stop_reason==DECODE_STOP_RESOURCE && out.work.resource_stops==1);
    CHECK(out.candidate_valid && out.stats.candidates_evaluated>0 && out.stats.candidates_evaluated<7);
    quantum_lcosd_free(w); w=nullptr;
    config.candidate_limit=1;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_SUCCESS);
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(out.stop_reason==DECODE_STOP_BUDGET && out.stats.candidates_evaluated==1);
    quantum_lcosd_free(w); w=nullptr;
    config.slva_max_bytes=1;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_TRUNCATED && !w);
    config=quantum_lcosd_defaults;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_DIMENSION_MISMATCH && !w);
    config.delta=2; config.state_limit=1;
    CHECK(quantum_lcosd_init(&w,&code,&config)==DECODE_TRUNCATED && !w);
    quantum_code_free(&code);
    Pauli y=PAULI_Y;
    CHECK(quantum_candidate_cost(&y,nullptr,1,PRIOR_WEIGHT)==1);
}

static void paper_parameters_non_css()
{
    std::array<uint8_t,80> hx{},hz{};
    for (size_t block=0; block<2; ++block)
        for (size_t r=0; r<4; ++r)
            for (size_t j=0; j<5; ++j) {
                unsigned p=std::strchr(labels,fixtures[0].rows[r*5+j])-labels;
                hx[(4*block+r)*10+5*block+j]=xbit[p];
                hz[(4*block+r)*10+5*block+j]=zbit[p];
            }
    BinaryMatrix mx={8,10,hx.data()},mz={8,10,hz.data()};
    QuantumCode code{};
    CHECK(quantum_code_init(&code,&mx,&mz)==QUANTUM_OK);
    QuantumLcosdWorkspace *w=nullptr;
    CHECK(quantum_lcosd_init(&w,&code,&quantum_lcosd_defaults)==DECODE_SUCCESS);
    Posterior post(10,true);
    std::array<uint8_t,8> zero{};
    BitVector measured={zero.size(),zero.data()};
    QuantumDecodeResult out{};
    CHECK(quantum_bp_lcosd_decode(w,&post.view,&measured,&out)==DECODE_TRUNCATED);
    CHECK(w->search.syndrome_form.rank==8 && w->search.trellis.length==20);
    CHECK(w->search.trellis.delta==8 && w->search.trellis.state_count==256);
    CHECK(out.stats.candidates_evaluated==1024 && out.stop_reason==DECODE_STOP_BUDGET);
    CHECK(out.cost==0 && out.candidate_valid && out.syndrome_matched && !out.optimality_proven);
    CHECK(out.work.budget_stops==1 && !out.work.resource_stops);
    quantum_lcosd_free(w);
    quantum_code_free(&code);
}

int main()
{
    for (const Fixture &f : fixtures) {
        exhaustive(f,false);
        exhaustive(f,true);
    }
    boundaries();
    paper_parameters_non_css();
    CHECK(later_winners>0);
    std::printf("Joint BP-LCOSD oracle: %zu decodes, %zu full candidates, %zu checks; %zu winners differ from first partial candidate\n",
        decodes,full_candidates,checks,later_winners);
}
