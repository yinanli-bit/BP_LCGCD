#include "bplcgcd/quantum_osd0.h"
#include "bplcgcd/quantum_channel.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks, signed_cases;
#define CHECK(c) do { if (!(c)) { \
    fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); exit(EXIT_FAILURE); \
} ++checks; } while (0)

enum { MAX_N=5, MAX_M=5, MAX_BINARY=10 };
typedef struct { size_t m,n; const char *rows; } Fixture;
static const Fixture five={4,5,"XZZXI" "ZZXIX" "ZXIXZ" "XIXZZ"};
static const Fixture mixed={5,2,"XZ" "ZX" "YY" "II" "XZ"};
static const char labels[]="IXYZ";
static const uint8_t xbit[]={0,1,1,0}, zbit[]={0,0,1,1};

static void make_code(const Fixture *f,QuantumCode *code)
{
    uint8_t x[MAX_M*MAX_N],z[MAX_M*MAX_N];
    for (size_t i=0;i<f->m*f->n;++i) {
        size_t p=(size_t)(strchr(labels,f->rows[i])-labels);
        x[i]=xbit[p]; z[i]=zbit[p];
    }
    BinaryMatrix hx={f->m,f->n,x},hz={f->m,f->n,z};
    CHECK(quantum_code_init(code,&hx,&hz)==QUANTUM_OK);
}

typedef struct { double value; int index; } OrderedColumn;
static int compare_column(const void *a,const void *b)
{
    double x=((const OrderedColumn *)a)->value,y=((const OrderedColumn *)b)->value;
    return x>y ? 1 : x<y ? -1 : 0;
}

/* Independent dense oracle: direct probability marginals, then a complete
 * Gauss-Jordan solve in signed column order. No production soft/GE/OSD helper.
 * Later pivots receive zero if the syndrome was already in the earlier span. */
static int oracle_osd0(const QuantumCode *code,const QbpResult *post,const BitVector *s,
                       uint8_t *binary,int absolute_sort)
{
    size_t n=post->length,N=2*n,m=s->length;
    OrderedColumn order[MAX_BINARY];
    for (size_t i=0;i<n;++i) {
        double px=exp(-post->post_x[i]),py=exp(-post->post_y[i]),pz=exp(-post->post_z[i]);
        order[i]=(OrderedColumn){log((1+pz)/(px+py)),(int)i};
        order[n+i]=(OrderedColumn){log((1+px)/(pz+py)),(int)(n+i)};
    }
    if (absolute_sort)
        for (size_t j=0;j<N;++j) order[j].value=fabs(order[j].value);
    qsort(order,N,sizeof(*order),compare_column);
    uint8_t a[MAX_M][MAX_BINARY+1]={{0}};
    size_t pivots[MAX_M],rank=0;
    for (size_t r=0;r<m;++r) {
        memcpy(a[r],code->hsyn.data+r*N,N);
        a[r][N]=s->data[r];
    }
    for (size_t j=0;j<N && rank<m;++j) {
        size_t col=(size_t)order[j].index,r=rank;
        while (r<m && !a[r][col]) ++r;
        if (r==m) continue;
        for (size_t c=0;c<=N;++c) {
            uint8_t t=a[rank][c]; a[rank][c]=a[r][c]; a[r][c]=t;
        }
        for (size_t row=0;row<m;++row)
            if (row!=rank && a[row][col])
                for (size_t c=0;c<=N;++c) a[row][c]^=a[rank][c];
        pivots[rank++]=col;
    }
    for (size_t r=rank;r<m;++r) if (a[r][N]) return 0;
    memset(binary,0,N);
    for (size_t r=0;r<rank;++r) binary[pivots[r]]=a[r][N];
    return 1;
}

static void test_posteriors(const Fixture *f)
{
    QuantumCode code={0};
    make_code(f,&code);
    QuantumOsd0Workspace *osd=NULL;
    CHECK(quantum_osd0_init(&osd,&code)==DECODE_SUCCESS);
    double px[MAX_N],py[MAX_N],pz[MAX_N];
    Pauli hard[MAX_N]={0},saved[MAX_N];
    uint8_t syndrome[MAX_M],expected[MAX_BINARY],absolute[MAX_BINARY];
    uint8_t original[MAX_M*MAX_BINARY];
    memcpy(original,code.hsyn.data,f->m*2*f->n);
    BitVector measured={f->m,syndrome};
    QbpResult post={.length=f->n,.iterations_used=1,.hard_estimate=hard,
        .post_x=px,.post_y=py,.post_z=pz};
    for (unsigned profile=0;profile<17;++profile) {
        for (size_t i=0;i<f->n;++i) {
            px[i]=profile ? ((int)((profile*7+i*3)%23)-11)/3.0 : 0;
            py[i]=profile ? ((int)((profile*11+i*5)%29)-14)/4.0 : 0;
            pz[i]=profile ? ((int)((profile*13+i*7)%31)-15)/5.0 : 0;
        }
        for (unsigned s=0;s<(1u<<f->m);++s) {
            for (size_t r=0;r<f->m;++r) syndrome[r]=(s>>r)&1u;
            int valid=oracle_osd0(&code,&post,&measured,expected,0);
            QuantumDecodeResult result;
            DecodeStatus status=quantum_bp_osd0_decode(osd,&post,&measured,&result);
            CHECK(result.postprocess_invoked);
            CHECK(result.posterior.post_x==px && result.posterior.iterations_used==1);
            CHECK(!result.optimality_proven);
            if (!valid) {
                CHECK(status==DECODE_INCONSISTENT_SYNDROME && !result.candidate_valid);
                continue;
            }
            CHECK(status==DECODE_SUCCESS && result.candidate_valid && result.syndrome_matched);
            CHECK(result.stats.candidates_evaluated==1);
            double cost=0;
            for (size_t i=0;i<f->n;++i) {
                Pauli p=result.recovery[i];
                CHECK(xbit[p]==expected[i] && zbit[p]==expected[f->n+i]);
                double w[]={0,px[i],py[i],pz[i]};
                double minimum=fmin(fmin(w[0],w[1]),fmin(w[2],w[3]));
                cost+=w[p]-minimum;
                saved[i]=p;
            }
            CHECK(fabs(result.cost-cost)<1e-10);
            CHECK(oracle_osd0(&code,&post,&measured,absolute,1));
            signed_cases+=memcmp(expected,absolute,2*f->n)!=0;
            CHECK(quantum_bp_osd0_decode(osd,&post,&measured,&result)==DECODE_SUCCESS);
            CHECK(memcmp(saved,result.recovery,f->n*sizeof(Pauli))==0);
        }
    }
    CHECK(memcmp(original,code.hsyn.data,f->m*2*f->n)==0);
    quantum_osd0_free(osd);
    quantum_code_free(&code);
}

static int logical_oracle(const Pauli *physical,const Pauli *recovery)
{
    for (unsigned subset=0;subset<16;++subset) {
        int match=1;
        for (size_t i=0;i<5;++i) {
            unsigned p=0;
            for (size_t r=0;r<4;++r)
                if ((subset>>r)&1u) p^=(unsigned)(strchr(labels,five.rows[r*5+i])-labels);
            if (p!=((unsigned)physical[i]^(unsigned)recovery[i])) match=0;
        }
        if (match) return 1;
    }
    return 0;
}

static void test_shared_five_qubit(void)
{
    QuantumCode code={0};
    make_code(&five,&code);
    QbpWorkspace bp={0};
    QuantumOsd0Workspace *osd=NULL;
    QuantumDecoderWorkspace lc={0};
    QuantumLcgcdConfig config={.delta=2,.candidate_limit=128,.slva_max_candidates=4096};
    CHECK(qbp_workspace_init(&bp,&code)==QUANTUM_OK);
    CHECK(quantum_osd0_init(&osd,&code)==DECODE_SUCCESS);
    CHECK(quantum_decoder_init(&lc,&code,&config)==DECODE_SUCCESS);
    double prior_data[15],xyz[3];
    PauliProbabilities probabilities;
    CHECK(quantum_depolarizing_probabilities(.12,&probabilities)==QUANTUM_OK);
    CHECK(quantum_prior_llr(&probabilities,xyz)==QUANTUM_OK);
    for (size_t p=0;p<3;++p)
        for (size_t i=0;i<5;++i) prior_data[p*5+i]=xyz[p];
    QbpPrior prior={5,prior_data,prior_data+5,prior_data+10};
    QbpConfig bp_config={.max_iterations=8,.nms_scale=.625};
    uint8_t syndrome_data[4];
    BitVector syndrome={4,syndrome_data};
    unsigned converged=0,failed=0;
    for (uint64_t frame=0;frame<256;++frame) {
        Pauli physical[5];
        quantum_depolarizing_sample(.12,2026,frame,5,physical);
        CHECK(quantum_code_syndrome(&code,physical,5,&syndrome)==QUANTUM_OK);
        QbpResult post;
        CHECK(qbp_decode(&bp,&bp_config,&prior,&syndrome,&post)==QUANTUM_OK);
        double saved[15];
        memcpy(saved,post.post_x,5*sizeof(double));
        memcpy(saved+5,post.post_y,5*sizeof(double));
        memcpy(saved+10,post.post_z,5*sizeof(double));
        QuantumDecodeResult result;
        CHECK(quantum_bp_osd0_decode(osd,&post,&syndrome,&result)==DECODE_SUCCESS);
        CHECK(result.postprocess_invoked==!post.syndrome_matched);
        CHECK(result.stats.candidates_evaluated==(post.syndrome_matched ? 0u : 1u));
        if (post.syndrome_matched) {
            ++converged;
            CHECK(memcmp(post.hard_estimate,result.recovery,5*sizeof(Pauli))==0);
        } else {
            ++failed;
            QuantumDecodeResult lc_result;
            CHECK(quantum_lcgcd_decode(&lc,&post,&syndrome,&lc_result)==DECODE_SUCCESS);
            CHECK(lc_result.posterior.post_x==post.post_x && lc_result.candidate_valid);
        }
        QuantumRecoveryCheck check;
        CHECK(quantum_recovery_check(&lc,physical,result.recovery,5,&check)==QUANTUM_OK);
        CHECK(check.syndrome_matched);
        CHECK(check.logical_success==logical_oracle(physical,result.recovery));
        CHECK(memcmp(saved,post.post_x,5*sizeof(double))==0);
        CHECK(memcmp(saved+5,post.post_y,5*sizeof(double))==0);
        CHECK(memcmp(saved+10,post.post_z,5*sizeof(double))==0);
    }
    CHECK(converged>0 && failed>0);
    printf("Five-qubit shared QNMS: %u converged, %u OSD-0 calls\n",converged,failed);
    quantum_decoder_free(&lc);
    quantum_osd0_free(osd);
    qbp_workspace_free(&bp);
    quantum_code_free(&code);
}

int main(void)
{
    test_posteriors(&five);
    test_posteriors(&mixed);
    CHECK(signed_cases>0);
    test_shared_five_qubit();
    printf("Quantum OSD-0 passed: %u checks; %u cases distinguish signed from absolute sorting\n",
           checks,signed_cases);
    return EXIT_SUCCESS;
}
