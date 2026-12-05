#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_decoder.h"

#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#c); exit(1); } } while (0)

int main(int argc,char **argv)
{
    CHECK(argc==4);
    FILE *fx=fopen(argv[1],"r"),*fz=fopen(argv[2],"r");
    BinaryMatrix hx={0},hz={0}; QuantumCode code={0};
    CHECK(fx && fz && binary_matrix_load(fx,&hx)==GF2_OK && binary_matrix_load(fz,&hz)==GF2_OK);
    fclose(fx); fclose(fz);
    CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    size_t n=code.graph.cols,pool=(size_t)strtoull(argv[3],NULL,10);
    QuantumLcgcdConfig cfg={.delta=8,.candidate_limit=1024,.score_mode=PRIOR_WEIGHT,
        .stop_policy=QUANTUM_STOP_DISABLED,.slva_max_candidates=pool,.slva_max_bytes=128*1024*1024};
    QuantumDecoderWorkspace w={0};
    CHECK(quantum_decoder_init(&w,&code,&cfg)==DECODE_SUCCESS);
    CHECK(w.syndrome_form.rank==n-1 && code.hsyn.cols-w.syndrome_form.rank==n+1);
    double *llr=malloc(n*sizeof(double)); Pauli *physical=calloc(n,sizeof(Pauli));
    BitVector syn={0}; CHECK(llr && physical && bit_vector_init(&syn,code.graph.rows)==GF2_OK);
    for (size_t i=0;i<n;++i) llr[i]=log(22.0); /* p=.12: 3(1-p)/p. */
    QbpPrior prior={n,llr,llr,llr}; QbpConfig bp={.max_iterations=32,.nms_scale=.625};
    unsigned failed=0,resources=0;
    uint64_t first_failed=0;
    for (uint64_t frame=0;frame<1000 && failed<2;++frame) {
        QbpResult post;
        CHECK(quantum_depolarizing_sample(.12,2026,frame,n,physical)==QUANTUM_OK);
        CHECK(quantum_code_syndrome(&code,physical,n,&syn)==QUANTUM_OK);
        CHECK(qbp_decode(&w.bp,&bp,&prior,&syn,&post)==QUANTUM_OK);
        if (post.syndrome_matched) continue;
        if (!failed) first_failed=frame;
        ++failed;
        for (uint64_t limit=128;limit<=1024;limit*=8) {
            w.config.candidate_limit=limit;
            QuantumDecodeResult out;
            CHECK(quantum_lcgcd_decode(&w,&post,&syn,&out)==DECODE_TRUNCATED);
            CHECK(out.candidate_valid && out.syndrome_matched && !out.optimality_proven);
            CHECK(out.stop_reason==DECODE_STOP_BUDGET || out.stop_reason==DECODE_STOP_RESOURCE);
            printf("n=%zu p=.12 seed=2026 frame=%" PRIu64 " limit=%" PRIu64
                   " candidates=%" PRIu64 " stop=%s pool_peak=%zu/%zu nodes=%" PRIu64
                   " generated=%" PRIu64 " cost=%.0f valid=1\n",n,frame,limit,
                   out.stats.candidates_evaluated,out.stop_reason==DECODE_STOP_RESOURCE ? "resource" : "budget",
                   out.work.path_pool_peak,w.list.capacity,out.stats.nodes_expanded,
                   out.stats.partial_patterns_generated,out.cost);
            resources += out.stop_reason==DECODE_STOP_RESOURCE;
            if (out.stop_reason==DECODE_STOP_BUDGET) CHECK(out.stats.candidates_evaluated==limit);
            /* The budget stop must leave the last returned group unexpanded. */
            CHECK(w.list.paths_returned==out.stats.candidates_evaluated);
        }
    }
    CHECK(failed==2);
    if (!resources) {
        /* Zero error and representative X/Y/Z errors at both boundaries and center. */
        const size_t positions[]={0,n/2,n-1};
        for (size_t trial=0;trial<10;++trial) {
            memset(physical,0,n*sizeof(Pauli));
            if (trial) physical[positions[(trial-1)/3]]=(Pauli)(1+(trial-1)%3);
            quantum_code_syndrome(&code,physical,n,&syn);
            QuantumDecodeResult out; QuantumRecoveryCheck check;
            DecodeStatus status=quantum_bp_lcgcd_decode(&w,&bp,&prior,&syn,&out);
            CHECK(status==DECODE_SUCCESS || status==DECODE_TRUNCATED);
            CHECK(out.candidate_valid && out.syndrome_matched && !out.work.resource_stops);
            CHECK(quantum_recovery_check(&w,physical,out.recovery,n,&check)==QUANTUM_OK);
            CHECK(check.logical_success);
        }
    }
    quantum_decoder_free(&w);
    double alphas[16];
    for (size_t t=0;t<16;++t) alphas[t]=(t+1)/8.0;
    cfg.alphas=alphas; cfg.alpha_count=16; cfg.alpha_keep=8;
    CHECK(quantum_decoder_init(&w,&code,&cfg)==DECODE_SUCCESS);
    for (uint64_t frame=first_failed;frame<first_failed+(n==145 ? 8u : 1u);++frame) {
        quantum_depolarizing_sample(.12,2026,frame,n,physical);
        quantum_code_syndrome(&code,physical,n,&syn);
        QbpResult phase1; QuantumDecodeResult out;
        CHECK(qbp_decode(&w.bp,&bp,&prior,&syn,&phase1)==QUANTUM_OK);
        DecodeStatus status=quantum_multi_alpha_decode(&w,&bp,&prior,&phase1,&syn,&out);
        CHECK(status==DECODE_SUCCESS || status==DECODE_TRUNCATED);
        CHECK(out.candidate_valid && out.syndrome_matched);
        printf("multi n=%zu frame=%" PRIu64 " bp_calls=%" PRIu64 " phase2_all_failed=%d"
               " lc_calls=%" PRIu64 " candidates=%" PRIu64 " resources=%" PRIu64 " pool_peak=%zu/%zu\n",
               n,frame,out.work.bp_calls,out.work.phase2_all_failed,out.work.lc_calls,
               out.stats.candidates_evaluated,out.work.resource_stops,out.work.path_pool_peak,w.list.capacity);
        resources += (unsigned)out.work.resource_stops;
        if (out.work.resource_stops)
            for (size_t i=0;i<8;++i) {
                size_t t=w.alpha_order[i]; QuantumDecodeResult branch;
                quantum_lcgcd_decode(&w,&w.alpha_results[t],&syn,&branch);
                printf("  branch frame=%" PRIu64 " index=%zu alpha=%.3f candidates=%" PRIu64
                       " resource=%" PRIu64 " pool_peak=%zu nodes=%" PRIu64 "\n",
                       frame,t,alphas[t],branch.stats.candidates_evaluated,branch.work.resource_stops,
                       branch.work.path_pool_peak,branch.stats.nodes_expanded);
            }
    }
    quantum_decoder_free(&w); quantum_code_free(&code);
    binary_matrix_free(&hx); binary_matrix_free(&hz); bit_vector_free(&syn);
    free(llr); free(physical);
    return resources ? 3 : 0;
}
