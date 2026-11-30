/* Include the adapter only in this test TU: inspect its actual private candidate
 * loop without adding production debug APIs. The oracle below uses independent
 * dense Gauss-Jordan elimination, never RowReduce to compute expected answers. */
#include "../src/decoders/quantum_osd.cpp"
extern "C" {
#include "bplcgcd/quantum_channel.h"
}

#include <array>
#include <cstdio>
#include <cstdlib>

static size_t checks, candidate_checks, y_candidates;
static bool count_allocations;
static size_t allocations;
// Keep allocator overrides out of GCC's inlined new/delete mismatch analysis.
#if defined(__GNUC__)
#define TEST_NOINLINE __attribute__((noinline))
#else
#define TEST_NOINLINE
#endif
TEST_NOINLINE void *operator new(std::size_t size)
{
    if (count_allocations) ++allocations;
    if (void *p=std::malloc(size ? size : 1)) return p;
    throw std::bad_alloc();
}
TEST_NOINLINE void *operator new[](std::size_t size) { return ::operator new(size); }
TEST_NOINLINE void operator delete(void *p) noexcept { std::free(p); }
TEST_NOINLINE void operator delete[](void *p) noexcept { std::free(p); }
TEST_NOINLINE void operator delete(void *p,std::size_t) noexcept { std::free(p); }
TEST_NOINLINE void operator delete[](void *p,std::size_t) noexcept { std::free(p); }

#define CHECK(c) do { if (!(c)) { \
    std::fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); std::exit(EXIT_FAILURE); \
} ++checks; } while (0)

enum { MAX_N=8, MAX_M=6, MAX_BINARY=2*MAX_N };
static const char labels[]="IXYZ";
static const uint8_t xbit[]={0,1,1,0}, zbit[]={0,0,1,1};

/* Non-CSS five-qubit stabilizers, padded to >=10 free binary coordinates.
 * Optional redundant Y-containing/zero rows preserve the full row set. */
static void make_code(QuantumCode *code,size_t n,bool redundant,bool permuted)
{
    const char *base="XZZXI" "ZZXIX" "ZXIXZ" "XIXZZ";
    uint8_t x[MAX_M*MAX_N]={},z[MAX_M*MAX_N]={};
    size_t m=redundant ? 6 : 4;
    for (size_t r=0;r<m;++r)
        for (size_t i=0;i<n;++i) {
            size_t original=permuted ? (3*i+1)%n : i;
            unsigned p=0;
            if (original<5 && r<4) p=static_cast<unsigned>(std::strchr(labels,base[r*5+original])-labels);
            if (original<5 && r==4)
                p=static_cast<unsigned>(std::strchr(labels,base[original])-labels) ^
                  static_cast<unsigned>(std::strchr(labels,base[5+original])-labels);
            x[r*n+i]=xbit[p]; z[r*n+i]=zbit[p];
        }
    BinaryMatrix hx={m,n,x},hz={m,n,z};
    CHECK(quantum_code_init(code,&hx,&hz)==QUANTUM_OK);
}

static Pauli map_hard(double x,double y,double z)
{
    double scores[]={0,x,y,z};
    size_t best=0;
    for (size_t p=1;p<4;++p) if (scores[p]<scores[best]) best=p;
    return static_cast<Pauli>(best);
}

struct DenseOracle {
    size_t n,m,N,rank=0,free_count=0;
    int qubits[MAX_N]={},order[MAX_BINARY]={},J[MAX_M]={},I[MAX_BINARY]={};
    long double log_pI[MAX_N]={};
    uint8_t a[MAX_M][MAX_BINARY]={},t[MAX_M][MAX_M]={},hard[MAX_BINARY]={};

    DenseOracle(const QuantumCode &code,const QbpResult &post)
        : n(post.length),m(code.hsyn.rows),N(2*n)
    {
        CHECK(n<=MAX_N && m<=MAX_M);
        for (size_t i=0;i<n;++i) {
            long double mu[]={0,post.post_x[i],post.post_y[i],post.post_z[i]};
            long double low=0,sum=0;
            for (auto v:mu) if (v<low) low=v;
            for (auto v:mu) sum+=std::exp(low-v);
            log_pI[i]=low-std::log(sum);
            hard[i]=xbit[post.hard_estimate[i]];
            hard[n+i]=zbit[post.hard_estimate[i]];
            // Independent insertion sort; exact ties retain original index.
            size_t j=i;
            while (j && log_pI[qubits[j-1]]>log_pI[i]) {
                qubits[j]=qubits[j-1]; --j;
            }
            qubits[j]=static_cast<int>(i);
        }
        for (size_t i=0;i<n;++i) { order[2*i]=qubits[i]; order[2*i+1]=static_cast<int>(n)+qubits[i]; }
        for (size_t r=0;r<MAX_M;++r) t[r][r]=1;
        for (size_t r=0;r<m;++r) std::copy_n(code.hsyn.data+r*N,N,a[r]);
        for (size_t j=0;j<N;++j) {
            int col=order[j];
            size_t pivot=rank;
            while (pivot<m && !a[pivot][col]) ++pivot;
            if (pivot==m) { I[free_count++]=col; continue; }
            for (size_t c=0;c<N;++c) std::swap(a[rank][c],a[pivot][c]);
            for (size_t c=0;c<m;++c) std::swap(t[rank][c],t[pivot][c]);
            for (size_t row=0;row<m;++row)
                if (row!=rank && a[row][col]) {
                    for (size_t c=0;c<N;++c) a[row][c]^=a[rank][c];
                    for (size_t c=0;c<m;++c) t[row][c]^=t[rank][c];
                }
            J[rank++]=col;
        }
    }

    size_t candidate(unsigned assignment,const uint8_t *s,uint8_t *binary) const
    {
        std::fill_n(binary,N,0);
        for (size_t k=0;k<free_count;++k)
            binary[I[k]]=k<10 ? (assignment>>k)&1u : hard[I[k]];
        for (size_t row=0;row<rank;++row) {
            uint8_t v=0;
            for (size_t c=0;c<m;++c) v^=t[row][c]&s[c];
            for (size_t k=0;k<free_count;++k) v^=a[row][I[k]]&binary[I[k]];
            binary[J[row]]=v;
        }
        size_t weight=0;
        for (size_t i=0;i<n;++i) weight+=binary[i] || binary[n+i];
        return weight;
    }
};

static void test_oracle(size_t n,bool redundant,bool permuted)
{
    QuantumCode code={};
    make_code(&code,n,redundant,permuted);
    QuantumOsdWorkspace *osd=nullptr;
    CHECK(quantum_osd_init(&osd,&code)==DECODE_SUCCESS);
    CHECK(osd->rank==4 && osd->information.size()==2*n-4);
    auto original=std::vector<uint8_t>(code.hsyn.data,code.hsyn.data+code.hsyn.rows*2*n);
    double px[MAX_N],py[MAX_N],pz[MAX_N];
    Pauli hard[MAX_N];
    uint8_t syndrome[MAX_M],expected[MAX_BINARY],best_binary[MAX_BINARY],hard_syndrome[MAX_M];
    BitVector measured={code.hsyn.rows,syndrome},hard_s={code.hsyn.rows,hard_syndrome};
    QbpResult post={};
    post.length=n; post.iterations_used=32; post.hard_estimate=hard;
    post.post_x=px; post.post_y=py; post.post_z=pz;
    for (unsigned profile=0;profile<6;++profile) {
        for (size_t i=0;i<n;++i) {
            px[i]=profile ? ((static_cast<int>(profile*7+i*3)%23)-11)/3.0 : 0;
            py[i]=profile ? ((static_cast<int>(profile*11+i*5)%29)-14)/4.0 : 0;
            pz[i]=profile ? ((static_cast<int>(profile*13+i*7)%31)-15)/5.0 : 0;
            if (profile==5) { px[i]=-1000.0+11*i; py[i]=20+i; pz[i]=40+2*i; }
            hard[i]=map_hard(px[i],py[i],pz[i]);
        }
        DenseOracle oracle(code,post);
        CHECK(oracle.rank==4 && oracle.free_count>=10);
        quantum_code_syndrome(&code,hard,n,&hard_s);
        for (unsigned s=0;s<16;++s) {
            // Generate only syndromes in the image, including redundant rows.
            Pauli physical[MAX_N]={};
            physical[permuted ? 5 : 0]=static_cast<Pauli>(s&3u);
            physical[permuted ? 0 : 1]=static_cast<Pauli>((s>>2)&3u);
            quantum_code_syndrome(&code,physical,n,&measured);
            if (!std::memcmp(syndrome,hard_syndrome,code.hsyn.rows)) continue;
            QuantumDecodeResult result;
            CHECK(quantum_bp_osd_decode(osd,&post,&measured,&result)==DECODE_SUCCESS);
            CHECK(result.candidate_valid && result.syndrome_matched && result.postprocess_invoked);
            CHECK(!result.optimality_proven && result.stats.candidates_evaluated==1024);
            CHECK(result.posterior.post_x==px && result.posterior.iterations_used==32);
            for (size_t i=0;i<n;++i) {
                CHECK(osd->qubit_order[i]==oracle.qubits[i]);
                CHECK(std::abs(osd->log_pI[i]-oracle.log_pI[i])<1e-11L);
                CHECK(osd->column_ordering[2*i]==oracle.order[2*i]);
                CHECK(osd->column_ordering[2*i+1]==oracle.order[2*i+1]);
            }
            for (size_t j=0;j<oracle.rank;++j) CHECK(osd->solver->cols[j]==oracle.J[j]);
            for (size_t k=0;k<oracle.free_count;++k) CHECK(osd->information[k]==oracle.I[k]);
            size_t best=n+1;
            std::array<unsigned,1024> signatures;
            allocations=0; count_allocations=true;
            for (unsigned mask=0;mask<1024;++mask) {
                size_t actual_weight=make_candidate(osd,mask);
                size_t expected_weight=oracle.candidate(mask,syndrome,expected);
                CHECK(actual_weight==expected_weight);
                CHECK(std::equal(osd->candidate.begin(),osd->candidate.end(),expected));
                unsigned signature=0;
                for (size_t col=0;col<2*n;++col) signature|=osd->candidate[col]<<col;
                signatures[mask]=signature;
                for (size_t r=0;r<code.hsyn.rows;++r) {
                    uint8_t v=0;
                    for (size_t col=0;col<2*n;++col) v^=code.hsyn.data[r*2*n+col]&osd->candidate[col];
                    CHECK(v==syndrome[r]);
                }
                for (size_t j=oracle.rank;j<2*n;++j) CHECK(osd->solver->x[osd->solver->cols[j]]==0);
                for (size_t i=0;i<n;++i) y_candidates+=osd->candidate[i] && osd->candidate[n+i];
                if (expected_weight<best) { best=expected_weight; std::copy_n(expected,2*n,best_binary); }
                ++candidate_checks;
            }
            count_allocations=false;
            CHECK(allocations==0);
            std::sort(signatures.begin(),signatures.end());
            CHECK(std::adjacent_find(signatures.begin(),signatures.end())==signatures.end());
            CHECK(result.cost==best);
            for (size_t i=0;i<n;++i) {
                CHECK(xbit[result.recovery[i]]==best_binary[i]);
                CHECK(zbit[result.recovery[i]]==best_binary[n+i]);
            }
        }
    }
    CHECK(std::equal(original.begin(),original.end(),code.hsyn.data));
    quantum_osd_free(osd);
    quantum_code_free(&code);
}

static void test_zero_weight_no_stop(void)
{
    QuantumCode code={};
    make_code(&code,7,false,false);
    QuantumOsdWorkspace *osd=nullptr;
    CHECK(quantum_osd_init(&osd,&code)==DECODE_SUCCESS);
    double px[]={-1,1,1,1,1,1,1},py[]={1,1,1,1,1,1,1},pz[]={1,1,1,1,1,1,1};
    Pauli hard[]={PAULI_X,PAULI_I,PAULI_I,PAULI_I,PAULI_I,PAULI_I,PAULI_I};
    uint8_t zero[4]={};
    BitVector measured={4,zero};
    QbpResult post={}; post.length=7; post.hard_estimate=hard;
    post.post_x=px; post.post_y=py; post.post_z=pz;
    QuantumDecodeResult result;
    CHECK(quantum_bp_osd_decode(osd,&post,&measured,&result)==DECODE_SUCCESS);
    CHECK(result.cost==0 && result.stats.candidates_evaluated==1024);
    // First candidate is already identity; actual scratch must reach mask 1023.
    for (size_t k=0;k<10;++k) CHECK(osd->candidate[osd->information[k]]==1);
    quantum_osd_free(osd); quantum_code_free(&code);
    osd=nullptr;
    make_code(&code,5,false,false);
    CHECK(quantum_osd_init(&osd,&code)==DECODE_DIMENSION_MISMATCH && !osd);
    quantum_code_free(&code);
}

static bool logical_oracle(const QuantumCode &code,const Pauli *physical,const Pauli *recovery)
{
    for (unsigned subset=0;subset<(1u<<code.hx.rows);++subset) {
        bool match=true;
        for (size_t i=0;i<code.graph.cols;++i) {
            unsigned x=0,z=0;
            for (size_t r=0;r<code.hx.rows;++r) if ((subset>>r)&1u) {
                x^=code.hx.data[r*code.graph.cols+i]; z^=code.hz.data[r*code.graph.cols+i];
            }
            if (x!=(xbit[physical[i]]^xbit[recovery[i]]) || z!=(zbit[physical[i]]^zbit[recovery[i]])) match=false;
        }
        if (match) return true;
    }
    return false;
}

static void test_real_qnms(void)
{
    QuantumCode code={}; make_code(&code,8,true,true);
    QuantumOsdWorkspace *osd=nullptr;
    QuantumDecoderWorkspace lc={}; QbpWorkspace bp={};
    CHECK(quantum_osd_init(&osd,&code)==DECODE_SUCCESS);
    QuantumLcgcdConfig lc_config={}; lc_config.delta=2; lc_config.candidate_limit=128;
    lc_config.slva_max_candidates=4096;
    CHECK(quantum_decoder_init(&lc,&code,&lc_config)==DECODE_SUCCESS);
    CHECK(qbp_workspace_init(&bp,&code)==QUANTUM_OK);
    double prior_data[24],xyz[3]; PauliProbabilities probabilities;
    quantum_depolarizing_probabilities(.12,&probabilities); quantum_prior_llr(&probabilities,xyz);
    for (size_t p=0;p<3;++p) std::fill_n(prior_data+p*8,8,xyz[p]);
    QbpPrior prior={8,prior_data,prior_data+8,prior_data+16};
    QbpConfig config={}; config.max_iterations=32; config.nms_scale=.625;
    uint8_t synd[6]; BitVector syndrome={6,synd};
    unsigned converged=0,failed=0;
    for (uint64_t frame=0;frame<128;++frame) {
        Pauli physical[8]; quantum_depolarizing_sample(.12,2026,frame,8,physical);
        quantum_code_syndrome(&code,physical,8,&syndrome);
        QbpResult post; CHECK(qbp_decode(&bp,&config,&prior,&syndrome,&post)==QUANTUM_OK);
        for (size_t i=0;i<8;++i)
            CHECK(post.hard_estimate[i]==map_hard(post.post_x[i],post.post_y[i],post.post_z[i]));
        auto saved_x=std::vector<double>(post.post_x,post.post_x+8);
        auto saved_y=std::vector<double>(post.post_y,post.post_y+8);
        auto saved_z=std::vector<double>(post.post_z,post.post_z+8);
        QuantumDecodeResult result;
        CHECK(quantum_bp_osd_decode(osd,&post,&syndrome,&result)==DECODE_SUCCESS);
        CHECK(result.postprocess_invoked==!post.syndrome_matched);
        CHECK(result.stats.candidates_evaluated==(post.syndrome_matched ? 0u : 1024u));
        if (post.syndrome_matched) {
            ++converged;
            CHECK(std::equal(osd->recovery.begin(),osd->recovery.end(),post.hard_estimate));
        } else {
            ++failed;
            QuantumDecodeResult lc_result;
            DecodeStatus status=quantum_lcgcd_decode(&lc,&post,&syndrome,&lc_result);
            CHECK(status==DECODE_SUCCESS || status==DECODE_TRUNCATED);
            CHECK(lc_result.posterior.post_x==post.post_x && lc_result.candidate_valid);
        }
        QuantumRecoveryCheck check;
        CHECK(quantum_recovery_check(&lc,physical,result.recovery,8,&check)==QUANTUM_OK);
        CHECK(check.syndrome_matched && check.logical_success==logical_oracle(code,physical,result.recovery));
        CHECK(std::equal(saved_x.begin(),saved_x.end(),post.post_x));
        CHECK(std::equal(saved_y.begin(),saved_y.end(),post.post_y));
        CHECK(std::equal(saved_z.begin(),saved_z.end(),post.post_z));
    }
    CHECK(converged>0 && failed>0);
    std::printf("Shared QNMS: %u BP successes, %u complete qOSD-10 calls\n",converged,failed);
    quantum_decoder_free(&lc); qbp_workspace_free(&bp);
    quantum_osd_free(osd); quantum_code_free(&code);
}

int main()
{
    test_oracle(7,false,false);   // K_binary=10, enumerates the whole syndrome coset.
    test_oracle(8,true,true);     // K_binary=12, retains two BP hard information bits.
    test_zero_weight_no_stop(); test_real_qnms();
    CHECK(y_candidates>0);
    std::printf("qOSD-10 passed: %zu checks, %zu dense-oracle candidates, %zu Y components\n",
        checks,candidate_checks,y_candidates);
    return EXIT_SUCCESS;
}
