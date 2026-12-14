#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_decoder.h"
#include "bplcgcd/quantum_osd.h"
#include "bplcgcd/quantum_lcosd.h"
#include "bplcgcd/quantization.h"
#include "bplcgcd/quantization_config.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CLI_OK = 0, CLI_USAGE_ERROR = 2, CLI_FAILURE = 4 };
typedef enum { QNMS, BP_OSD, BP_LCGCD, QOSD_10 } QuantumAlgorithm;

typedef struct {
    const char *name;
    QuantumAlgorithm algorithm;
    size_t bp_iterations;
    bool bp_fixed_iterations;
    double nms_scale;
    size_t delta;
    uint64_t candidate_limit;
    BpPostPolicy post_policy;
    QuantumStopPolicy stop_policy;
    QuantumScoreMode score_mode;
    const double *alphas;
    size_t alpha_count, alpha_keep;
} QuantumExperiment;

#if QUANTIZATION_MODE == OFF && !BPLCGCD_SINGLE_LCGCD
static const double paperAlphas[] = {
    .125,.25,.375,.5,.625,.75,.875,1,1.125,1.25,1.375,1.5,1.625,1.75,1.875,2
};
#endif

/* Edit this array, then rebuild. Each row is one curve; active rows share samples.
 * Paper parameters; BP-OSD's joint dynamic MREIS is a documented project choice.
 * Single alpha reuses the one failed alpha0 output.
 * Legacy SWT: score_mode=POSTERIOR_SWT, alpha_count=0, chosen stop_policy. */
static const QuantumExperiment experiments[] = {
#if QUANTIZATION_MODE == OFF && !BPLCGCD_SINGLE_LCGCD
    {.name="qnms", .algorithm=QNMS, .bp_iterations=32, .nms_scale=.625},
    {.name="bp_osd", .algorithm=BP_OSD, .bp_iterations=32, .nms_scale=.625, .delta=8, .candidate_limit=1024, .stop_policy=QUANTUM_STOP_DISABLED, .score_mode=PRIOR_WEIGHT},
#endif
#if QUANTIZATION_MODE == ON
    {.name=QUANTIZATION_CURVE, .algorithm=BP_LCGCD, .bp_iterations=32, .nms_scale=.625, .delta=8, .candidate_limit=1024, .stop_policy=QUANTUM_STOP_DISABLED, .score_mode=PRIOR_WEIGHT},
#elif BPLCGCD_SINGLE_LCGCD
    {.name="float", .algorithm=BP_LCGCD, .bp_iterations=32, .nms_scale=.625, .delta=8, .candidate_limit=1024, .stop_policy=QUANTUM_STOP_DISABLED, .score_mode=PRIOR_WEIGHT},
#else
    {.name="bp_lcgcd", .algorithm=BP_LCGCD, .bp_iterations=32, .nms_scale=.625, .delta=8, .candidate_limit=1024, .stop_policy=QUANTUM_STOP_DISABLED, .score_mode=PRIOR_WEIGHT},
    {.name="bp_lcgcd_alpha", .algorithm=BP_LCGCD, .bp_iterations=32, .nms_scale=.625, .delta=8, .candidate_limit=1024, .stop_policy=QUANTUM_STOP_DISABLED, .score_mode=PRIOR_WEIGHT, .alphas=paperAlphas, .alpha_count=16, .alpha_keep=8},
#endif
    /* Legacy, independently selectable: {.name="qosd10", .algorithm=QOSD_10,
       .bp_iterations=32, .nms_scale=.625, .score_mode=PRIOR_WEIGHT}, */
};
enum { experimentNum = sizeof(experiments) / sizeof(experiments[0]) };

/* Infrequently changed numerical/resource defaults stay here. */
static const QuantumLcgcdConfig quantumLcDefaults = {
    .state_limit=4096, .slva_max_candidates=262144, .slva_max_bytes=128*1024*1024
};
static const double quantumSingletonMessage = 0;

typedef struct {
    const char *hxFile, *hzFile, *rsltFile;
    double pStart, pStop, pStep;
    uint64_t maxFrmNum, stopErrFrmNum, randSeed;
} QuantumSimPara;

typedef struct {
    uint64_t frmNum, errFrmNum, iterNum, postNum, candidateNum;
    double postSeconds;
    uint64_t phase1Failed, phase2IterNum;
    uint64_t budgetStops, exhaustedStops, resourceStops, trivialStops;
    uint64_t noCandidate, syndromeMismatch;
#if QUANTIZATION_MODE == ON
    QuantizationStats quant;
    size_t poolPeak;
#endif
} QuantumStatistic;

static const char *algorithm_name(QuantumAlgorithm algorithm)
{
    return algorithm==QNMS ? "QNMS" : algorithm==BP_OSD ? "BP-OSD" :
        algorithm==QOSD_10 ? "qOSD-10" : "BP-LCGCD";
}

static void print_help(FILE *stream)
{
    fputs("BP_LCGCD - Quantum experiment simulation\n"
          "Usage: bp_lcgcd --quantum HX HZ P_START P_STOP P_STEP MAX_FRAMES MAX_FAILURES SEED OUTPUT.csv\n"
          "Edit run_quantum_sim.sh for global parameters; edit experiments[] in src/apps/main.c for decoders.\n"
          "Require 0<p_start<=p_stop<1, step>0, and at least one nonzero stopping limit.\n"
          "Each experiment stops independently at MAX_FAILURES or MAX_FRAMES.\n"
          "MAX_FAILURES=0 uses fixed frames; MAX_FRAMES=0 removes the frame cap.\n"
          "Active experiments use the same physical error and syndrome for each frame ID.\n"
          "Identical BP parameters share one QNMS run and the same posterior.\n"
          "Exit codes: 0=completed/help, 2=usage error, 4=input/decode/I/O error.\n",stream);
}

static int parse_real(const char *text, double *value)
{
    char *end;
    errno=0;
    *value=strtod(text,&end);
    return end!=text && !*end && errno!=ERANGE && isfinite(*value);
}

static const char *status_name(DecodeStatus status)
{
    static const char *const names[] = {"NOT_RUN", "SUCCESS", "TRUNCATED", "NOT_IMPLEMENTED",
        "INVALID_ARGUMENT", "DIMENSION_MISMATCH", "INVALID_CANDIDATE", "NUMERIC_ERROR",
        "ALLOCATION_FAILED", "INCONSISTENT_SYNDROME"};
    return names[status];
}

static int parse_count(const char *text, uint64_t *value)
{
    char *end;
    errno=0;
    uintmax_t parsed=strtoumax(text,&end,10);
    if (*text<'0' || *text>'9' || *end || errno==ERANGE || parsed>UINT64_MAX) return 0;
    *value=(uint64_t)parsed;
    return 1;
}

static int QuantumParaGet(char **argv, QuantumSimPara *para)
{
    *para=(QuantumSimPara){.hxFile=argv[2], .hzFile=argv[3], .rsltFile=argv[10]};
    return parse_real(argv[4],&para->pStart) &&
           parse_real(argv[5],&para->pStop) &&
           parse_real(argv[6],&para->pStep) &&
           parse_count(argv[7],&para->maxFrmNum) &&
           parse_count(argv[8],&para->stopErrFrmNum) &&
           parse_count(argv[9],&para->randSeed) &&
           para->pStart>0 && para->pStop<1 && para->pStop>=para->pStart &&
           para->pStep>0 && para->pStart+para->pStep>para->pStart &&
           (para->maxFrmNum>0 || para->stopErrFrmNum>0) &&
           strcmp(para->rsltFile,para->hxFile) && strcmp(para->rsltFile,para->hzFile);
}

static void QuantumConfigPrint(FILE *fp, const QuantumSimPara *para,
                                const QuantumCode *code, size_t rank, size_t bpGroups)
{
    fputs("# BP_LCGCD quantum simulation configuration\n",fp);
    fprintf(fp,"# hx=%s\n# hz=%s\n",para->hxFile,para->hzFile);
    fprintf(fp,"# n=%zu k=%zu m=%zu syndrome_rank=%zu binary_variables=%zu search_dimension=%zu\n",
        code->graph.cols,code->graph.cols-rank,code->graph.rows,rank,code->hsyn.cols,code->hsyn.cols-rank);
    fprintf(fp,"# channel=depolarizing bp_schedule=flooding quantization=%s bp_groups=%zu\n",
        QUANTIZATION_MODE == ON ? "on" : "off",bpGroups);
    fprintf(fp,"# source_revision=%s source_dirty=%d sample_ids=0..frames-1\n",
        BPLCGCD_SOURCE_REVISION,BPLCGCD_SOURCE_DIRTY);
#if QUANTIZATION_MODE == ON
    const QuantizationConfig *q=&quantization_config;
    size_t n=code->graph.cols, E=code->graph.edge_count, length=2*n-rank+experiments[0].delta;
    uint64_t maxPath=length*quantization_max(q->width[Q_REL]);
    size_t maxDegree=0;
    for (size_t c=0;c<n;++c) {
        const QbpEdge *h=&code->graph.col_header[c];
        size_t degree=0;
        for (const QbpEdge *e=h->down;e!=h;e=e->down) ++degree;
        if (degree>maxDegree) maxDegree=degree;
    }
    uint64_t appBound=quantization_max(W_CH)+maxDegree*quantization_max(W_C2V);
    fprintf(fp,"# quantization_config curve=%s QUANTIZATION_MODE=ON widths=%u;%u;%u;%u;%u;%u resolution=%.17g model=Q-ref\n",
        QUANTIZATION_CURVE,W_CH,W_APP,W_V2C,W_LAMBDA,W_C2V,W_REL,q->resolution);
    fprintf(fp,"# rounding=floor(x/Delta+0.5) half_ties=positive_infinity saturation=symmetric_exclude_twos_complement_min diagnostics=%d\n",QUANTIZATION_DIAGNOSTICS);
    fprintf(fp,"# numeric_storage=double_integer_codes exact_integer_limit=2^53 unreachable=INFINITY singleton=lambda_quantize_before_signed_scale\n");
    fprintf(fp,"# bounds max_variable_degree=%zu app_sum_max=%" PRIu64 " app_sum_signed_bits=%u v2c_difference_max=%" PRIu64 " swt_difference_max=%" PRIu64 " alpha_product_max=%" PRIu64 "\n",
        maxDegree,appBound,1+quantization_bits(appBound),quantization_max(W_APP)+quantization_max(W_C2V),
        2*quantization_max(W_APP),5*quantization_max(W_LAMBDA));
    unsigned pathBits=quantization_bits(maxPath);
    uint64_t cells=(length+1)*((size_t)1<<experiments[0].delta);
    fprintf(fp,"# path_metrics length=%zu max=%" PRIu64 " bits=%u prefix_cells=%" PRIu64 " prefix_metric_bits=%" PRIu64 " prior_weight_bits=%u\n",
        length,maxPath,pathBits,cells,cells*pathBits,quantization_bits(n));
    fprintf(fp,"# path_storage_upper pool_capacity=%zu heap_metric_bits=%zu path_bitstrings_bits=%zu\n",
        quantumLcDefaults.slva_max_candidates,quantumLcDefaults.slva_max_candidates*pathBits,
        quantumLcDefaults.slva_max_candidates*length);
    fprintf(fp,"# storage_proxy message_bits=%zu reliability_bits=%zu heap_metric_bits=path_pool_peak*%u path_bitstrings_bits=path_pool_peak*%zu\n",
        3*n*(W_CH+W_APP)+E*(3*W_V2C+W_LAMBDA+W_C2V),2*n*W_REL,pathBits,length);
    fputs("# storage_excluded=GF2_matrices,topology,indices,heap_structure,predecessors,other_scratch; proxy_is_not_total_area; CPU_time_is_not_hardware_latency\n",fp);
    fprintf(fp,"# separate_storage fixed_GF2_logical_bits=%zu local_GF2_bits=%zu topology_software_bytes=%zu heap_structure_software_bytes=%zu pool_index_software_bytes=%zu LUT_bits=0\n",
        8*code->graph.rows*n+2*code->graph.rows*code->graph.rows,rank*(2*n-rank),
        (E+n+code->graph.rows)*sizeof(QbpEdge),quantumLcDefaults.slva_max_candidates*sizeof(SlvaCandidate),
        quantumLcDefaults.slva_max_candidates*sizeof(size_t));
#else
    fputs("# quantization_config QUANTIZATION_MODE=OFF model=float widths=none resolution=none rounding=none saturation=none\n",fp);
#endif
    fprintf(fp,"# p_start=%.17g p_stop=%.17g p_step=%.17g\n",para->pStart,para->pStop,para->pStep);
    fprintf(fp,"# max_frames=%" PRIu64 " max_logical_failures=%" PRIu64 " seed=%" PRIu64 "\n",
        para->maxFrmNum,para->stopErrFrmNum,para->randSeed);
    fprintf(fp,"# bp_message_clip=%.17g singleton_message=%.17g (degree-one checks only)\n",
        quantumSingletonMessage,quantumSingletonMessage ? quantumSingletonMessage : 50);
    for (size_t i=0; i<experimentNum; ++i) {
        const QuantumExperiment *e=&experiments[i];
        fprintf(fp,"# experiment=%s algorithm=%s bp_iterations=%zu bp_fixed_iterations=%s nms_scale=%.17g",
            e->name,algorithm_name(e->algorithm),e->bp_iterations,
            e->bp_fixed_iterations ? "true" : "false",e->nms_scale);
        if (e->algorithm==QOSD_10)
            fprintf(fp," osd_order=%d osd_l_max=%d post_policy=on_failure score_mode=PRIOR_WEIGHT",
                QUANTUM_OSD_ORDER,QUANTUM_OSD_CANDIDATES);
        else if (e->algorithm==BP_LCGCD || e->algorithm==BP_OSD)
            fprintf(fp," delta=%zu candidate_limit=%" PRIu64 " post_policy=%s stop_policy=%s score_mode=%s",
                e->delta,e->candidate_limit,e->post_policy==BP_POST_ALWAYS ? "always" : "on_failure",
                e->stop_policy==QUANTUM_STOP_DAI ? "dai" :
                e->stop_policy==QUANTUM_STOP_DISABLED ? "disabled" : "trivial",
                e->score_mode==PRIOR_WEIGHT ? "PRIOR_WEIGHT" : "POSTERIOR_SWT");
        if (e->algorithm==BP_OSD)
            fprintf(fp," osd_representation=joint_xz basis=dynamic_mreis delta_scope=global list_scope=pauli_candidates mreis_length=%zu",
                code->hsyn.cols-rank+e->delta);
        if (e->alpha_count) {
            fprintf(fp," alpha_count=%zu alpha_keep=%zu alphas=",e->alpha_count,e->alpha_keep);
            for (size_t t=0;t<e->alpha_count;++t)
                fprintf(fp,"%s%.17g",t ? ";" : "",e->alphas[t]);
        }
        fputc('\n',fp);
    }
    fprintf(fp,"# lc_defaults state_limit=%zu slva_max_candidates=%zu slva_max_bytes=%zu\n",
        quantumLcDefaults.state_limit,quantumLcDefaults.slva_max_candidates,quantumLcDefaults.slva_max_bytes);
    fputs("# stopping=per_experiment shared_samples=frame_id_prefix frames=experiment_actual_frames\n"
          "# bp_calls/bp_iterations=per-algorithm actual work including Phase I once; phase2 columns include alpha0 reuse\n"
          "# program_bp_calls/program_bp_iterations=shared program totals, repeated on each experiment row\n"
          "# phase2_all_failed_frames/phase1_failed_frames estimates eta2 conditional on Phase-I failure\n"
          "# post_invocations=frames with postprocessing; lc_branch_calls=LC-GCD runs; post_seconds excludes Phase-II BP\n"
          "# budget_stops/exhausted_stops/resource_stops=count postprocessing searches (LC branches or BP-OSD lists)\n",fp);
}

static void QuantumResultPrint(FILE *fp, double p, const QuantumExperiment *experiment,
                               const QuantumStatistic *stat,
                               uint64_t programCalls, uint64_t programIterations, const char *pointStop)
{
    uint64_t frmNum=stat->frmNum;
    uint64_t searches=experiment->algorithm==BP_LCGCD ? stat->candidateNum : 0;
    uint64_t phase2Branches=experiment->alpha_count*stat->phase1Failed, reusedBp=0;
    for (size_t t=0; t<experiment->alpha_count; ++t)
        if (experiment->alphas[t]==experiment->nms_scale) reusedBp+=stat->phase1Failed;
    uint64_t lcCalls=experiment->algorithm==BP_LCGCD ?
        stat->postNum*(experiment->alpha_count ? experiment->alpha_keep : 1) : 0;
    uint64_t daiStops=lcCalls ? lcCalls-stat->budgetStops-stat->exhaustedStops-stat->resourceStops-stat->trivialStops : 0;
    fprintf(fp,"%.17g,%s,%s,%" PRIu64 ",%" PRIu64 ",%.17g,%" PRIu64 ",%.17g,%" PRIu64 ",%.17g,%s,"
        "%" PRIu64 ",%.17g,%.17g,%" PRIu64 ",%.17g",
        p,experiment->name,algorithm_name(experiment->algorithm),
        frmNum,stat->errFrmNum,(double)stat->errFrmNum/frmNum,
        stat->iterNum,(double)stat->iterNum/frmNum,searches,(double)searches/frmNum,
        experiment->bp_fixed_iterations ? "fixed" : "normal",
        stat->postNum,stat->postSeconds,stat->postNum ? stat->postSeconds/stat->postNum : 0,
        stat->candidateNum,(double)stat->candidateNum/frmNum);
    fprintf(fp,",%s",experiment->algorithm==QNMS ? "NONE" :
        experiment->algorithm==QOSD_10 || experiment->score_mode==PRIOR_WEIGHT ? "PRIOR_WEIGHT" : "POSTERIOR_SWT");
    const uint64_t counts[] = {
        frmNum+phase2Branches-reusedBp,frmNum+phase2Branches,stat->iterNum+reusedBp*experiment->bp_iterations,
        stat->phase1Failed,phase2Branches,stat->phase2IterNum,experiment->alpha_count ? stat->postNum : 0,
        lcCalls,stat->budgetStops,stat->exhaustedStops,stat->resourceStops,
        stat->trivialStops,daiStops,stat->noCandidate,stat->syndromeMismatch};
    for (size_t i=0;i<sizeof(counts)/sizeof(*counts);++i) fprintf(fp,",%" PRIu64,counts[i]);
    fprintf(fp,",%" PRIu64 ",%" PRIu64 ",%s",programCalls,programIterations,pointStop);
#if QUANTIZATION_MODE == ON
    for (size_t k=0;k<Q_COUNT;++k)
        fprintf(fp,",%" PRIu64 ",%" PRIu64 ",%" PRIu64,
            stat->quant.count[k],stat->quant.saturated[k],stat->quant.zero[k]);
    fprintf(fp,",%zu",stat->poolPeak);
#endif
    fputc('\n',fp);
}

int main(int argc, char **argv)
{
    if (argc==1 || (argc==2 && (!strcmp(argv[1],"--help") || !strcmp(argv[1],"-h")))) {
        print_help(stdout);
        return CLI_OK;
    }
    QuantumSimPara simPara;
    if (argc!=11 || strcmp(argv[1],"--quantum") || !QuantumParaGet(argv,&simPara)) {
        print_help(stderr);
        return CLI_USAGE_ERROR;
    }

    BinaryMatrix hx={0},hz={0};
    QuantumCode quantumCode={0};
    QbpWorkspace bpDataMem[experimentNum]={0};
    QuantumOsdWorkspace *osdDataMem[experimentNum]={0};
    QuantumLcosdWorkspace *lcosdDataMem[experimentNum]={0};
    QuantumDecoderWorkspace lcDataMem[experimentNum]={0}, logicalOnlyDataMem={0};
    QuantumDecoderWorkspace *logicalDataMem=NULL;
    QbpConfig bpPara[experimentNum];
    size_t bpSource[experimentNum], bpGroupNum=0;
    BitVector syndrome={0};
    Pauli *physicalError=NULL;
    double *priorLlr=NULL;
    FILE *hxFp=fopen(simPara.hxFile,"r"), *hzFp=fopen(simPara.hzFile,"r"), *rsltFp=NULL;
    int exitCode=CLI_FAILURE;

    if (!hxFp || !hzFp || binary_matrix_load(hxFp,&hx)!=GF2_OK || binary_matrix_load(hzFp,&hz)!=GF2_OK || quantum_code_init(&quantumCode,&hx,&hz)!=QUANTUM_OK) {
        fputs("INPUT_ERROR: cannot load commuting Hx/Hz matrices.\n",stderr);
        goto finish;
    }
    fclose(hxFp); hxFp=NULL;
    fclose(hzFp); hzFp=NULL;
    size_t n=quantumCode.graph.cols;
    physicalError=malloc(n*sizeof(*physicalError));
    priorLlr=malloc(3*n*sizeof(double));
    if (!physicalError || !priorLlr || bit_vector_init(&syndrome,quantumCode.graph.rows)!=GF2_OK) {
        fputs("INPUT_ERROR: quantum workspace allocation failed.\n",stderr);
        goto finish;
    }

    for (size_t i=0; i<experimentNum; ++i) {
        const QuantumExperiment *experiment=&experiments[i];
        if (!experiment->name || !*experiment->name || strpbrk(experiment->name,",\r\n") ||
            !experiment->bp_iterations || !isfinite(experiment->nms_scale) ||
            experiment->nms_scale<=0 ||
            (experiment->algorithm!=QNMS && experiment->algorithm!=BP_OSD &&
             experiment->algorithm!=BP_LCGCD && experiment->algorithm!=QOSD_10)) {
            fprintf(stderr,"INPUT_ERROR: invalid experiment %zu.\n",i);
            goto finish;
        }
        for (size_t j=0; j<i; ++j)
            if (!strcmp(experiment->name,experiments[j].name)) {
                fprintf(stderr,"INPUT_ERROR: duplicate experiment name %s.\n",experiment->name);
                goto finish;
            }
        bpPara[i]=(QbpConfig){.max_iterations=experiment->bp_iterations,
            .fixed_iterations=experiment->bp_fixed_iterations, .nms_scale=experiment->nms_scale,
            .message_clip=quantumSingletonMessage};
#if QUANTIZATION_MODE == ON
        if (experiment->algorithm==BP_LCGCD && !experiment->alpha_count)
            bpPara[i].quantization=&quantization_config;
#endif
        bpSource[i]=i;
        for (size_t j=0; j<i; ++j)
            //检查之前是否存在 BP 参数相同的实验，复用
            if (bpPara[j].max_iterations==bpPara[i].max_iterations && bpPara[j].fixed_iterations==bpPara[i].fixed_iterations && bpPara[j].nms_scale==bpPara[i].nms_scale &&
                quantization_bp_equal(bpPara[j].quantization,bpPara[i].quantization)) {
                bpSource[i]=bpSource[j];
                break;
            }
        if (bpSource[i]==i) {
            if (qbp_workspace_init(&bpDataMem[i],&quantumCode)!=QUANTUM_OK) 
                goto finish;
            ++bpGroupNum;
        }
        if (experiment->algorithm==QOSD_10) {
            DecodeStatus status=quantum_osd_init(&osdDataMem[i],&quantumCode);
            if (status!=DECODE_SUCCESS) {
                fprintf(stderr,"INPUT_ERROR: %s init %s (qOSD-10 requires 2*n-rank(Hsyn)>=10).\n",
                    experiment->name,status_name(status));
                goto finish;
            }
        } else if (experiment->algorithm==BP_OSD || experiment->algorithm==BP_LCGCD) {
            if (experiment->score_mode==PRIOR_WEIGHT && simPara.pStop>=.75) {
                fputs("INPUT_ERROR: PRIOR_WEIGHT requires depolarizing p<0.75.\n",stderr);
                goto finish;
            }
            if (experiment->algorithm==BP_OSD) {
                QuantumLcosdConfig osdPara={.delta=experiment->delta,
                    .candidate_limit=experiment->candidate_limit, .score_mode=experiment->score_mode,
                    .state_limit=quantumLcDefaults.state_limit,
                    .slva_max_candidates=quantumLcDefaults.slva_max_candidates,
                    .slva_max_bytes=quantumLcDefaults.slva_max_bytes};
                DecodeStatus status=experiment->post_policy!=BP_POST_ON_FAILURE ||
                    experiment->stop_policy!=QUANTUM_STOP_DISABLED || experiment->alpha_count ?
                    DECODE_INVALID_ARGUMENT : quantum_lcosd_init(&lcosdDataMem[i],&quantumCode,&osdPara);
                if (status!=DECODE_SUCCESS) {
                    fprintf(stderr,"INPUT_ERROR: %s init %s (delta<=rank(Hsyn)).\n",
                        experiment->name,status_name(status));
                    goto finish;
                }
            } else {
                QuantumLcgcdConfig lcPara=quantumLcDefaults;
                lcPara.delta=experiment->delta;
                lcPara.candidate_limit=experiment->candidate_limit;
                lcPara.post_policy=experiment->post_policy;
                lcPara.stop_policy=experiment->stop_policy;
                lcPara.score_mode=experiment->score_mode;
                lcPara.alphas=experiment->alphas;
                lcPara.alpha_count=experiment->alpha_count;
                lcPara.alpha_keep=experiment->alpha_keep;
                lcPara.quantization=bpPara[i].quantization;
                DecodeStatus status=quantum_decoder_init(&lcDataMem[i],&quantumCode,&lcPara);
                if (status!=DECODE_SUCCESS) {
                    fprintf(stderr,"INPUT_ERROR: %s init %s.\n",experiment->name,status_name(status));
                    goto finish;
                }
                logicalDataMem=&lcDataMem[i];
            }
        }
        fprintf(stderr,"%s: %s BP=%zu (%s) scale=%.6g delta=%zu limit=%" PRIu64 " post=%s stop=%d\n",
            experiment->name,algorithm_name(experiment->algorithm),
            experiment->bp_iterations,experiment->bp_fixed_iterations ? "fixed" : "normal",
            experiment->nms_scale,experiment->delta,
            experiment->algorithm==QOSD_10 ? (uint64_t)QUANTUM_OSD_CANDIDATES : experiment->candidate_limit,
            experiment->post_policy==BP_POST_ALWAYS ? "always" : "on_failure",experiment->stop_policy);
    }
    /* A QNMS-only array still uses the existing TASK2 logical-check API. */
    if (!logicalDataMem) {
        QuantumLcgcdConfig checkPara={.slva_max_candidates=1};
        if (quantum_decoder_init(&logicalOnlyDataMem,&quantumCode,&checkPara)!=DECODE_SUCCESS) 
            goto finish;
        logicalDataMem=&logicalOnlyDataMem;
    }
    rsltFp=fopen(simPara.rsltFile,"wx");
    if (!rsltFp) { 
        perror(simPara.rsltFile); 
        goto finish;
    }
    QuantumConfigPrint(rsltFp,&simPara,&quantumCode,logicalDataMem->syndrome_form.rank,bpGroupNum);
    fputs("p,experiment,algorithm,frames,failures,ler,bp_iterations,avg_bp_iterations,"
          "lc_searches,avg_lc_searches,bp_mode,post_invocations,post_seconds,avg_post_seconds,"
          "post_candidates,avg_post_candidates,score_mode,bp_calls,bp_branches,bp_branch_iterations,"
          "phase1_failed_frames,phase2_bp_branches,phase2_bp_iterations,phase2_all_failed_frames,"
          "lc_branch_calls,budget_stops,exhausted_stops,resource_stops,trivial_stops,dai_stops,"
          "no_candidate_frames,syndrome_mismatch_frames,program_bp_calls,program_bp_iterations,point_stop",rsltFp);
#if QUANTIZATION_MODE == ON
    for (size_t k=0;k<Q_COUNT;++k)
        fprintf(rsltFp,",quant_%s,saturated_%s,zero_%s",quantization_kind_names[k],
            quantization_kind_names[k],quantization_kind_names[k]);
    fputs(",path_pool_peak",rsltFp);
#endif
    fputc('\n',rsltFp);
    if (ferror(rsltFp) || fflush(rsltFp)!=0) { fputs("IO_ERROR: CSV write failed.\n",stderr); goto finish; }
    
    QbpPrior prior={n,priorLlr,priorLlr+n,priorLlr+2*n};
    fprintf(stderr,"Quantum: n=%zu m=%zu k=%zu experiments=%d BP_groups=%zu seed=%" PRIu64 "\n",
        n,quantumCode.graph.rows,n-logicalDataMem->syndrome_form.rank,experimentNum,bpGroupNum,simPara.randSeed);

    for (size_t pointIdx=0; ; ++pointIdx) {
        double p=simPara.pStart+pointIdx*simPara.pStep;
        if (p>simPara.pStop+simPara.pStep*1e-9)
            break;
        p=fmin(p,simPara.pStop);

        PauliProbabilities chnnlPara;
        double priorXYZ[3];
        if (quantum_depolarizing_probabilities(p,&chnnlPara)!=QUANTUM_OK || quantum_prior_llr(&chnnlPara,priorXYZ)!=QUANTUM_OK) {
            fputs("INPUT_ERROR: cannot form finite channel prior.\n",stderr);
            goto finish;
        }
        for (size_t i=0; i<n; ++i) {
            priorLlr[i]=priorXYZ[0]; priorLlr[n+i]=priorXYZ[1]; priorLlr[2*n+i]=priorXYZ[2];
        }
        QuantumStatistic stat[experimentNum]={0};
        uint64_t frmNum=0, programCalls=0, programIterations=0;
        while (!simPara.maxFrmNum || frmNum<simPara.maxFrmNum) {
            //得到 depolarizing信道下的实际物理误差和对应的 measured_syndrome
            quantum_depolarizing_sample(p,simPara.randSeed,frmNum,n,physicalError);
            quantum_code_syndrome(&quantumCode,physicalError,n,&syndrome);

            QbpResult posterior[experimentNum];
            bool bpReady[experimentNum]={0};
            for (size_t i=0; i<experimentNum; ++i) {
                if (simPara.stopErrFrmNum && stat[i].errFrmNum>=simPara.stopErrFrmNum)
                    continue;
                size_t source=bpSource[i];
                /* The BP group remains usable after its first experiment stops. */
                if (!bpReady[source]) {
                    if (qbp_decode(&bpDataMem[source],&bpPara[source],&prior,&syndrome,&posterior[source])!=QUANTUM_OK) {
                        fprintf(stderr,"DECODE_ERROR: BP p=%.6g frame=%" PRIu64 "\n",p,frmNum);
                        goto finish;
                    }
                    bpReady[source]=true;
                    ++programCalls;
                    programIterations+=posterior[source].iterations_used;
                }
                posterior[i]=posterior[source];
                const QuantumExperiment *e=&experiments[i];
                bool multi=e->alpha_count!=0;
                QuantumDecodeResult result={.recovery=posterior[i].hard_estimate,
                    .candidate_valid=true, .syndrome_matched=posterior[i].syndrome_matched};
                bool postNeeded=experiments[i].algorithm==BP_OSD || experiments[i].algorithm==QOSD_10 ? !posterior[i].syndrome_matched :
                    experiments[i].algorithm==BP_LCGCD &&
                    (!posterior[i].syndrome_matched || experiments[i].post_policy==BP_POST_ALWAYS);
                if (multi || postNeeded) {
                    clock_t started=clock();
                    DecodeStatus status=multi ?
                        quantum_multi_alpha_decode(&lcDataMem[i],&bpPara[i],&prior,&posterior[i],&syndrome,&result) :
                        experiments[i].algorithm==BP_OSD ?
                        quantum_bp_lcosd_decode(lcosdDataMem[i],&posterior[i],&syndrome,&result) :
                        experiments[i].algorithm==QOSD_10 ?
                        quantum_bp_osd_decode(osdDataMem[i],&posterior[i],&syndrome,&result) :
                        quantum_lcgcd_decode(&lcDataMem[i],&posterior[i],&syndrome,&result);
                    double seconds=multi ? result.post_seconds : (double)(clock()-started)/CLOCKS_PER_SEC;
                    if (status!=DECODE_SUCCESS && status!=DECODE_TRUNCATED) {
                        fprintf(stderr,"DECODE_ERROR: %s %s\n",experiments[i].name,status_name(status));
                        goto finish;
                    }
                    stat[i].postNum+=result.postprocess_invoked;
                    stat[i].postSeconds+=seconds;
                    stat[i].candidateNum+=result.stats.candidates_evaluated;
                }
                if (multi) {
                    programCalls+=result.work.bp_calls-1;
                    programIterations+=result.work.bp_iterations-posterior[i].iterations_used;
                }
                QuantumRecoveryCheck check={0};
                if (result.candidate_valid)
                    quantum_recovery_check(logicalDataMem,physicalError,result.recovery,n,&check);
                ++stat[i].frmNum;
                stat[i].errFrmNum+=!check.logical_success;
                stat[i].iterNum+=multi ? result.work.bp_iterations : posterior[i].iterations_used;
                stat[i].phase1Failed+=!posterior[i].syndrome_matched;
                stat[i].phase2IterNum+=result.work.phase2_iterations;
                stat[i].budgetStops+=result.work.budget_stops;
                stat[i].exhaustedStops+=result.work.exhausted_stops;
                stat[i].resourceStops+=result.work.resource_stops;
                stat[i].trivialStops+=result.work.trivial_stops;
                stat[i].noCandidate+=!result.candidate_valid;
                stat[i].syndromeMismatch+=result.candidate_valid && !check.syndrome_matched;
#if QUANTIZATION_MODE == ON
                if (bpPara[i].quantization) {
                    quantization_stats_add(&stat[i].quant,posterior[i].quant_stats);
                    if (result.postprocess_invoked) quantization_stats_add(&stat[i].quant,&lcDataMem[i].quant_stats);
                    if (result.work.path_pool_peak>stat[i].poolPeak) stat[i].poolPeak=result.work.path_pool_peak;
                }
#endif
                if (simPara.stopErrFrmNum && stat[i].errFrmNum==simPara.stopErrFrmNum)
                    fprintf(stderr,"p=%.6g %s finished frames=%" PRIu64 " failures=%" PRIu64 " stop=failure_target\n",
                        p,e->name,stat[i].frmNum,stat[i].errFrmNum);
            }
            ++frmNum;
            bool allReached=simPara.stopErrFrmNum!=0;
            for (size_t i=0; i<experimentNum; ++i)
                if (stat[i].errFrmNum<simPara.stopErrFrmNum) 
                    allReached=false;
            if (allReached)
                break;
        }
        fprintf(stderr,"p=%.6g sampled_frames=%" PRIu64,p,frmNum);
        for (size_t i=0; i<experimentNum; ++i) {
            const char *pointStop=simPara.stopErrFrmNum && stat[i].errFrmNum==simPara.stopErrFrmNum ?
                "failure_target" : "max_limit";
            fprintf(stderr," | %s frames=%" PRIu64 " fail=%" PRIu64 " LER=%.5g BP=%.3f cand=%.3f post=%" PRIu64 " tpost=%.3fus stop=%s",experiments[i].name,
                stat[i].frmNum,stat[i].errFrmNum,(double)stat[i].errFrmNum/stat[i].frmNum,
                (double)stat[i].iterNum/stat[i].frmNum,(double)stat[i].candidateNum/stat[i].frmNum,
                stat[i].postNum,stat[i].postNum ? 1e6*stat[i].postSeconds/stat[i].postNum : 0,pointStop);
            QuantumResultPrint(rsltFp,p,&experiments[i],&stat[i],programCalls,programIterations,pointStop);
        }
        fputc('\n',stderr);
        if (ferror(rsltFp) || fflush(rsltFp)!=0) { fputs("IO_ERROR: CSV write failed.\n",stderr); goto finish; }
    }
    exitCode=CLI_OK;
finish:
    if (hxFp) fclose(hxFp);
    if (hzFp) fclose(hzFp);
    if (rsltFp && fclose(rsltFp)!=0) exitCode=CLI_FAILURE;
    for (size_t i=0; i<experimentNum; ++i) {
        qbp_workspace_free(&bpDataMem[i]);
        quantum_osd_free(osdDataMem[i]);
        quantum_lcosd_free(lcosdDataMem[i]);
        quantum_decoder_free(&lcDataMem[i]);
    }
    quantum_decoder_free(&logicalOnlyDataMem);
    quantum_code_free(&quantumCode);
    binary_matrix_free(&hx); binary_matrix_free(&hz);
    bit_vector_free(&syndrome);
    free(physicalError); free(priorLlr);
    return exitCode;
}
