#include "bplcgcd/quantum_decoder.h"
#include "bplcgcd/quantum_channel.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static unsigned checks, calls, eliminations, allocations;
static bool scripted, flat, online;
static unsigned success_word[16];
static const double alphas[]={.125,.25,.375,.5,.625,.75,.875,1,1.125,1.25,1.375,1.5,1.625,1.75,1.875,2};
#define CHECK(c) do { if (!(c)) { \
    fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); exit(1); \
} ++checks; } while (0)

void *__real_malloc(size_t);
void *__real_calloc(size_t,size_t);
void *__real_realloc(void *,size_t);
void __real_free(void *);
void *__wrap_malloc(size_t n) { if (online) ++allocations; return __real_malloc(n); }
void *__wrap_calloc(size_t n,size_t s) { if (online) ++allocations; return __real_calloc(n,s); }
void *__wrap_realloc(void *p,size_t n) { if (online) ++allocations; return __real_realloc(p,n); }
void __wrap_free(void *p) { if (online) ++allocations; __real_free(p); }
Gf2Status __real_binary_matrix_systematize(const BinaryMatrix *,BinarySystematic *);
Gf2Status __wrap_binary_matrix_systematize(const BinaryMatrix *m,BinarySystematic *s)
{
    if (online) ++eliminations;
    return __real_binary_matrix_systematize(m,s);
}
QuantumStatus __real_qbp_decode(QbpWorkspace *,const QbpConfig *,const QbpPrior *,const BitVector *,QbpResult *);
QuantumStatus __wrap_qbp_decode(QbpWorkspace *w,const QbpConfig *cfg,const QbpPrior *prior,
                                const BitVector *syn,QbpResult *out)
{
    ++calls;
    if (!scripted) return __real_qbp_decode(w,cfg,prior,syn,out);
    size_t t=(size_t)lround(cfg->nms_scale*8)-1;
    CHECK(t<16 && cfg->max_iterations==32 && !cfg->fixed_iterations);
    for (size_t i=0;i<5;++i) {
        w->post_x[i]=flat ? 3.25 : 1+.2*t+.1*i;
        w->post_y[i]=flat ? 3.25 : 2+.1*t-.2*i;
        w->post_z[i]=flat ? 3.25 : 3-.1*t+.3*i;
        w->hard_estimate[i]=(Pauli)((success_word[t]>>(2*i))&3u);
    }
    *out=(QbpResult){.length=5,.iterations_used=success_word[t] ? t+1 : 32,
        .syndrome_matched=success_word[t]!=0,.hard_estimate=w->hard_estimate,
        .post_x=w->post_x,.post_y=w->post_y,.post_z=w->post_z};
    return QUANTUM_OK;
}

static unsigned pack(const Pauli *p)
{
    unsigned word=0;
    for (size_t i=0;i<5;++i) word |= (unsigned)p[i]<<(2*i);
    return word;
}
static unsigned weight(unsigned word)
{
    unsigned total=0;
    for (size_t i=0;i<5;++i) total += ((word>>(2*i))&3u)!=0;
    return total;
}
static unsigned syndrome(unsigned word)
{
    static const char *rows[]={"XZZXI","ZZXIX","ZXIXZ","XIXZZ"};
    static const char labels[]="IXYZ";
    static const unsigned anti[4][4]={{0,0,0,0},{0,0,1,1},{0,1,0,1},{0,1,1,0}};
    unsigned result=0;
    for (size_t r=0;r<4;++r)
        for (size_t i=0;i<5;++i)
            result ^= anti[(word>>(2*i))&3u][strchr(labels,rows[r][i])-labels]<<r;
    return result;
}
static unsigned legal_word(unsigned wt, unsigned skip)
{
    for (unsigned w=1;w<1024;++w)
        if (syndrome(w)==1 && weight(w)==wt && !skip--) return w;
    CHECK(false);
    return 0;
}
static QuantumLcgcdConfig config(void)
{
    return (QuantumLcgcdConfig){.delta=2,.candidate_limit=16,.stop_policy=QUANTUM_STOP_DISABLED,
        .score_mode=PRIOR_WEIGHT,.alphas=alphas,.alpha_count=16,.alpha_keep=8};
}
static QbpResult failed_phase1(QuantumDecoderWorkspace *w)
{
    for (size_t i=0;i<5;++i) {
        w->bp.post_x[i]=w->bp.post_y[i]=w->bp.post_z[i]=3.25;
        w->bp.hard_estimate[i]=PAULI_I;
    }
    return (QbpResult){.length=5,.iterations_used=32,.hard_estimate=w->bp.hard_estimate,
        .post_x=w->bp.post_x,.post_y=w->bp.post_y,.post_z=w->bp.post_z};
}
static double independent_lambda(const QuantumDecoderWorkspace *w, const QbpResult *post)
{
    double r[10],score=0;
    for (size_t i=0;i<5;++i) {
        double x=exp(-post->post_x[i]),y=exp(-post->post_y[i]),z=exp(-post->post_z[i]);
        r[i]=fabs(log((1+z)/(x+y)));
        r[5+i]=fabs(log((1+x)/(z+y)));
    }
    for (size_t j=w->syndrome_form.rank;j<10;++j) score+=r[w->syndrome_form.sys_to_orig[j]];
    double basis[4];
    for (size_t j=0;j<4;++j) {
        double value=r[w->syndrome_form.sys_to_orig[j]];
        size_t p=j;
        while (p && basis[p-1]<value) { basis[p]=basis[p-1]; --p; }
        basis[p]=value;
    }
    for (size_t j=0;j<w->config.delta;++j) score+=basis[j];
    return score;
}

static void test_scripted(const QuantumCode *code)
{
    double llr[5]={3,3,3,3,3}; QbpPrior prior={5,llr,llr,llr};
    QbpConfig bp={.max_iterations=32,.nms_scale=.625};
    uint8_t data[4]={0}; BitVector syn={4,data};
    QuantumDecoderWorkspace w={0}; QuantumLcgcdConfig cfg=config();
    CHECK(quantum_decoder_init(&w,code,&cfg)==DECODE_SUCCESS);
    QbpResult first=failed_phase1(&w);
    /* A syndrome-correct logical X must stop Phase I, without using truth. */
    for (size_t i=0;i<5;++i) w.bp.hard_estimate[i]=PAULI_X;
    first.syndrome_matched=1; first.iterations_used=1;
    QuantumDecodeResult out;
    scripted=online=true; calls=0;
    CHECK(quantum_multi_alpha_decode(&w,&bp,&prior,&first,&syn,&out)==DECODE_SUCCESS);
    CHECK(calls==0 && out.work.bp_calls==1 && out.work.phase2_branches==0 && out.work.lc_calls==0);
    Pauli physical[5]={0}; QuantumRecoveryCheck check;
    CHECK(quantum_recovery_check(&w,physical,out.recovery,5,&check)==QUANTUM_OK);
    CHECK(check.syndrome_matched && !check.logical_success);
    /* Multiple successful Phase-II branches, including a first-arrival tie. */
    data[0]=1; first=failed_phase1(&w); calls=0;
    success_word[0]=legal_word(3,0);
    success_word[2]=legal_word(1,0);
    success_word[6]=legal_word(1,0);
    success_word[15]=legal_word(2,0);
    CHECK(quantum_multi_alpha_decode(&w,&bp,&prior,&first,&syn,&out)==DECODE_SUCCESS);
    CHECK(calls==15 && out.work.bp_calls==16 && out.work.phase2_branches==16);
    CHECK(out.work.phase1_failed && !out.work.phase2_all_failed && out.work.lc_calls==0);
    CHECK(pack(out.recovery)==success_word[2] && out.cost==1 && out.posterior.iterations_used==3);
    CHECK(w.alpha_results[4].post_x[0]==3.25 && !w.alpha_results[4].syndrome_matched);
    online=false;
    quantum_decoder_free(&w);
    memset(success_word,0,sizeof(success_word));

    for (unsigned scenario=0;scenario<3;++scenario) {
        cfg=config();
        if (scenario==1) cfg.slva_max_candidates=1; /* Every branch keeps its first legal candidate. */
        if (scenario==2) cfg.candidate_limit=64;
        CHECK(quantum_decoder_init(&w,code,&cfg)==DECODE_SUCCESS);
        flat=scenario==2;
        first=failed_phase1(&w); calls=0; online=true;
        DecodeStatus status=quantum_multi_alpha_decode(&w,&bp,&prior,&first,&syn,&out);
        CHECK(status==(scenario==2 ? DECODE_SUCCESS : DECODE_TRUNCATED));
        CHECK(calls==15 && out.work.phase2_all_failed && out.work.lc_calls==8);
        CHECK(out.work.bp_iterations==512 && out.work.phase2_iterations==512);
        CHECK(out.work.budget_stops==(scenario==0 ? 8u : 0u));
        CHECK(out.work.resource_stops==(scenario==1 ? 8u : 0u));
        CHECK(out.work.exhausted_stops==(scenario==2 ? 8u : 0u));
        CHECK(out.stats.candidates_evaluated==(scenario==0 ? 128u : scenario==1 ? 8u : 512u));
        CHECK(out.candidate_valid && syndrome(pack(out.recovery))==1);
        CHECK(out.optimality_proven==(scenario==2));
        unsigned saved=pack(out.recovery);
        double saved_llr=out.posterior.post_x[0];
        for (size_t t=0;t<16;++t) {
            double expected=independent_lambda(&w,&w.alpha_results[t]);
            CHECK(fabs(expected-w.alpha_reliability[t])<1e-12);
            if (t) {
                size_t a=w.alpha_order[t-1],b=w.alpha_order[t];
                CHECK(w.alpha_reliability[a]>=w.alpha_reliability[b]);
                if (w.alpha_reliability[a]==w.alpha_reliability[b]) CHECK(a<b);
            }
            if (flat) CHECK(w.alpha_order[t]==t);
        }
        QbpResult overwritten;
        CHECK(qbp_decode(&w.bp,&bp,&prior,&syn,&overwritten)==QUANTUM_OK);
        CHECK(pack(out.recovery)==saved && out.posterior.post_x[0]==saved_llr);
        online=false;
        /* Replay the selected branches separately to verify winner preservation. */
        QuantumDecoderWorkspace single={0}; QuantumLcgcdConfig one=cfg;
        one.alpha_count=one.alpha_keep=0; one.alphas=NULL;
        CHECK(quantum_decoder_init(&single,code,&one)==DECODE_SUCCESS);
        double best=INFINITY; unsigned expected_word=0;
        for (size_t i=0;i<8;++i) {
            QuantumDecodeResult branch;
            size_t t=w.alpha_order[i];
            quantum_lcgcd_decode(&single,&w.alpha_results[t],&syn,&branch);
            if (branch.candidate_valid && branch.cost<best) {
                best=branch.cost; expected_word=pack(branch.recovery);
            }
        }
        CHECK(best==out.cost && expected_word==saved);
        quantum_decoder_free(&single); quantum_decoder_free(&w);
    }
    flat=false; scripted=false;
}

static void test_real_and_single(const QuantumCode *code)
{
    double llr[5];
    QuantumDecoderWorkspace w={0},single={0};
    QuantumLcgcdConfig cfg=config(); cfg.alpha_count=cfg.alpha_keep=1; cfg.alphas=alphas+4;
    CHECK(quantum_decoder_init(&w,code,&cfg)==DECODE_SUCCESS);
    cfg.alpha_count=cfg.alpha_keep=0; cfg.alphas=NULL;
    CHECK(quantum_decoder_init(&single,code,&cfg)==DECODE_SUCCESS);
    QbpConfig bp={.max_iterations=32,.nms_scale=.625};
    QbpPrior prior={5,llr,llr,llr};
    for (size_t i=0;i<5;++i) llr[i]=log(27.0);
    for (uint64_t frame=0;frame<64;++frame) {
        Pauli error[5]; uint8_t data[4]; BitVector syn={4,data}; QbpResult first;
        quantum_depolarizing_sample(.1,2026,frame,5,error);
        quantum_code_syndrome(code,error,5,&syn);
        CHECK(qbp_decode(&w.bp,&bp,&prior,&syn,&first)==QUANTUM_OK);
        QuantumDecodeResult out,reference;
        calls=0; online=true;
        DecodeStatus status=quantum_multi_alpha_decode(&w,&bp,&prior,&first,&syn,&out);
        CHECK(calls==0);
        DecodeStatus expected=quantum_bp_lcgcd_decode(&single,&bp,&prior,&syn,&reference);
        CHECK(status==expected && pack(out.recovery)==pack(reference.recovery) && out.cost==reference.cost);
        CHECK(out.work.bp_iterations==reference.work.bp_iterations);
        CHECK(out.stats.candidates_evaluated==reference.stats.candidates_evaluated);
        online=false;
    }
    quantum_decoder_free(&single); quantum_decoder_free(&w);
}

int main(int argc,char **argv)
{
    CHECK(argc==3);
    FILE *fx=fopen(argv[1],"r"),*fz=fopen(argv[2],"r");
    BinaryMatrix hx={0},hz={0}; QuantumCode code={0};
    CHECK(fx && fz && binary_matrix_load(fx,&hx)==GF2_OK && binary_matrix_load(fz,&hz)==GF2_OK);
    fclose(fx); fclose(fz);
    CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    QuantumDecoderWorkspace invalid={0}; QuantumLcgcdConfig cfg=config();
    cfg.score_mode=POSTERIOR_SWT;
    CHECK(quantum_decoder_init(&invalid,&code,&cfg)==DECODE_INVALID_ARGUMENT);
    cfg=config(); cfg.alpha_keep=17;
    CHECK(quantum_decoder_init(&invalid,&code,&cfg)==DECODE_INVALID_ARGUMENT);
    const double bad[]={0,-1,INFINITY,NAN};
    for (size_t i=0;i<4;++i) {
        cfg=config(); cfg.alphas=bad+i; cfg.alpha_count=cfg.alpha_keep=1;
        CHECK(quantum_decoder_init(&invalid,&code,&cfg)==DECODE_INVALID_ARGUMENT);
    }
    test_scripted(&code);
    test_real_and_single(&code);
    CHECK(eliminations==0 && allocations==0);
    quantum_code_free(&code); binary_matrix_free(&hx); binary_matrix_free(&hz);
    printf("Multi-alpha passed: %u checks; online GE=%u allocation/free=%u\n",checks,eliminations,allocations);
    return 0;
}
