/* Exact float trace, also compiled against the unmodified Stage-3 baseline. */
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_decoder.h"

#include <stdlib.h>
#include <string.h>

#define CHECK(c) do { if (!(c)) { fprintf(stderr,"probe:%d: %s\n",__LINE__,#c); exit(1); } } while (0)

static void numbers(const double *p,size_t n)
{
    for (size_t i=0;i<n;++i) printf(" %a",p[i]);
    putchar('\n');
}

static void probe(const char *hx_path,const char *hz_path,size_t delta)
{
    BinaryMatrix hx={0},hz={0};
    FILE *fp=fopen(hx_path,"r"); CHECK(fp);
    CHECK(binary_matrix_load(fp,&hx)==GF2_OK); fclose(fp);
    fp=fopen(hz_path,"r"); CHECK(fp);
    CHECK(binary_matrix_load(fp,&hz)==GF2_OK); fclose(fp);
    QuantumCode code={0};
    CHECK(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK);
    QuantumLcgcdConfig cfg={.delta=delta,.candidate_limit=1024,.score_mode=PRIOR_WEIGHT,
        .stop_policy=QUANTUM_STOP_DISABLED,.slva_max_candidates=262144,.slva_max_bytes=128*1024*1024};
    QuantumDecoderWorkspace w={0};
    CHECK(quantum_decoder_init(&w,&code,&cfg)==DECODE_SUCCESS);
    size_t n=code.graph.cols,E=code.graph.edge_count;
    double *prior=malloc(3*n*sizeof(double));
    Pauli *physical=malloc(n*sizeof(Pauli));
    BitVector measured={0}; CHECK(bit_vector_init(&measured,code.graph.rows)==GF2_OK);
    QbpPrior input={n,prior,prior+n,prior+2*n};
    const double points[]={.03,.1,.16};
    for (size_t point=0;point<3;++point) {
        PauliProbabilities probabilities; double xyz[3];
        CHECK(quantum_depolarizing_probabilities(points[point],&probabilities)==QUANTUM_OK);
        CHECK(quantum_prior_llr(&probabilities,xyz)==QUANTUM_OK);
        for (size_t i=0;i<n;++i)
            for (size_t p=0;p<3;++p) prior[p*n+i]=xyz[p];
        for (uint64_t frame=0;frame<4;++frame) {
            CHECK(quantum_depolarizing_sample(points[point],2026,frame,n,physical)==QUANTUM_OK);
            CHECK(quantum_code_syndrome(&code,physical,n,&measured)==QUANTUM_OK);
            QbpConfig bp={.max_iterations=32,.nms_scale=.625};
            QuantumDecodeResult out;
            DecodeStatus status=quantum_bp_lcgcd_decode(&w,&bp,&input,&measured,&out);
            CHECK(status==DECODE_SUCCESS || status==DECODE_TRUNCATED);
            QuantumRecoveryCheck checked;
            CHECK(quantum_recovery_check(&w,physical,out.recovery,n,&checked)==QUANTUM_OK);
            printf("frame %zu %a %llu %d %d %zu %llu %d %a\n",n,points[point],
                (unsigned long long)frame,status,checked.logical_success,out.posterior.iterations_used,
                (unsigned long long)out.stats.candidates_evaluated,out.stop_reason,out.cost);
            printf("flags %d %d %d %d %d %d %d %a %a\n",out.candidate_valid,out.syndrome_matched,
                out.optimality_proven,out.postprocess_invoked,out.early_stop,
                out.work.phase1_failed,out.work.phase2_all_failed,out.remaining_lower_bound,out.dai_threshold);
            const uint64_t counts[]={out.stats.candidates_popped,out.stats.candidates_evaluated,
                out.stats.nodes_expanded,out.stats.batches,out.stats.partial_patterns_generated,
                out.stats.trellis_states_visited,out.work.bp_calls,out.work.bp_iterations,
                out.work.phase2_branches,out.work.phase2_iterations,out.work.lc_calls,
                out.work.budget_stops,out.work.exhausted_stops,out.work.resource_stops,
                out.work.trivial_stops,out.work.dai_stops,out.work.path_pool_peak};
            printf("counts");
            for (size_t i=0;i<sizeof(counts)/sizeof(*counts);++i) printf(" %llu",(unsigned long long)counts[i]);
            putchar('\n');
            for (size_t i=0;i<n;++i) printf("%u",(unsigned)out.recovery[i]);
            putchar('\n');
            numbers(out.posterior.post_x,n); numbers(out.posterior.post_y,n); numbers(out.posterior.post_z,n);
            if (out.postprocess_invoked) {
                CHECK(slva_workspace_reset(&w.list,&w.trellis)==SLVA_OK);
                for (uint64_t k=0;k<out.stats.candidates_evaluated;++k) {
                    double cost; CHECK(slva_next(&w.list,&w.partial,&cost)==SLVA_OK);
                    printf("tep %a ",cost);
                    for (size_t i=0;i<w.partial.length;++i) printf("%u",w.partial.data[i]);
                    putchar('\n');
                }
            }
            for (size_t iteration=1;iteration<=4;++iteration) {
                bp.max_iterations=iteration; bp.fixed_iterations=true;
                QbpResult post; CHECK(qbp_decode(&w.bp,&bp,&input,&measured,&post)==QUANTUM_OK);
                printf("iteration %zu\n",iteration);
                numbers(w.bp.v2c_x,E); numbers(w.bp.v2c_y,E); numbers(w.bp.v2c_z,E);
                numbers(w.bp.commutation,E); numbers(w.bp.c2v,E);
                numbers(post.post_x,n); numbers(post.post_y,n); numbers(post.post_z,n);
                for (size_t i=0;i<n;++i) printf("%u",(unsigned)post.hard_estimate[i]);
                putchar('\n');
            }
        }
    }
    free(prior); free(physical); bit_vector_free(&measured);
    quantum_decoder_free(&w); quantum_code_free(&code);
    binary_matrix_free(&hx); binary_matrix_free(&hz);
}

int main(int argc,char **argv)
{
    CHECK(argc==5);
    probe(argv[1],argv[2],2);
    probe(argv[3],argv[4],8);
    return 0;
}
