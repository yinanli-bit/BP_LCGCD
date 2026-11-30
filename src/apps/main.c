#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_decoder.h"
#include "bplcgcd/quantum_osd.h"

#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CLI_OK = 0, CLI_USAGE_ERROR = 2, CLI_FAILURE = 4 };
typedef enum { QNMS, BP_OSD, BP_LCGCD } QuantumAlgorithm;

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
} QuantumExperiment;

/* Edit this array, then rebuild. Each row is one curve; all rows share frames.
 * delta/limit/post/stop are LC settings; OSD is always qOSD-10, 1024 candidates.
 * name      algorithm  T  fixed  scale  delta  limit  post policy     stop policy */
static const QuantumExperiment experiments[] = {
    {"qnms",     QNMS,     32, false, .625, 8, 128, BP_POST_ON_FAILURE, QUANTUM_STOP_DAI},
    {"bp_osd",   BP_OSD,   32, false, .625, 8, 128, BP_POST_ON_FAILURE, QUANTUM_STOP_DAI},
    {"bp_lcgcd", BP_LCGCD, 32, false, .625, 8, 128, BP_POST_ON_FAILURE, QUANTUM_STOP_TRIVIAL},
};
enum { experimentNum = sizeof(experiments) / sizeof(experiments[0]) };

/* Infrequently changed numerical/resource defaults stay here. */
static const QuantumLcgcdConfig quantumLcDefaults = {
    .state_limit=4096, .slva_max_candidates=65536, .slva_max_bytes=128*1024*1024
};
static const double quantumSingletonMessage = 0;

typedef struct {
    const char *hxFile, *hzFile, *rsltFile;
    double pStart, pStop, pStep;
    uint64_t maxFrmNum, stopErrFrmNum, randSeed;
} QuantumSimPara;

typedef struct {
    uint64_t errFrmNum, iterNum, searchNum;
    uint64_t postNum, candidateNum;
    double postSeconds;
} QuantumStatistic;

static const char *algorithm_name(QuantumAlgorithm algorithm)
{
    return algorithm==QNMS ? "QNMS" : algorithm==BP_OSD ? "BP-OSD" : "BP-LCGCD";
}

static void print_help(FILE *stream)
{
    fputs("BP_LCGCD - Quantum experiment simulation\n"
          "Usage: bp_lcgcd --quantum HX HZ P_START P_STOP P_STEP MAX_FRAMES MAX_FAILURES SEED OUTPUT.csv\n"
          "Edit run_quantum_sim.sh for global parameters; edit experiments[] in src/apps/main.c for decoders.\n"
          "Require 0<p_start<=p_stop<1, step>0, frames>0.\n"
          "MAX_FAILURES=0 uses a fixed frame count. Otherwise all experiments must reach the target.\n"
          "Every experiment uses the same physical error and syndrome in each frame.\n"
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
           para->pStep>0 && para->pStart+para->pStep>para->pStart && para->maxFrmNum>0 &&
           strcmp(para->rsltFile,para->hxFile) && strcmp(para->rsltFile,para->hzFile);
}

static void QuantumConfigPrint(FILE *fp, const QuantumSimPara *para,
                                const QuantumCode *code, size_t rank, size_t bpGroups)
{
    fputs("# BP_LCGCD quantum simulation configuration\n",fp);
    fprintf(fp,"# hx=%s\n# hz=%s\n",para->hxFile,para->hzFile);
    fprintf(fp,"# n=%zu k=%zu m=%zu syndrome_rank=%zu binary_variables=%zu\n",
        code->graph.cols,code->graph.cols-rank,code->graph.rows,rank,code->hsyn.cols);
    fprintf(fp,"# channel=depolarizing bp_schedule=flooding quantization=off bp_groups=%zu\n",bpGroups);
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
        if (e->algorithm==BP_OSD)
            fprintf(fp," osd_order=%d osd_l_max=%d post_policy=on_failure",
                QUANTUM_OSD_ORDER,QUANTUM_OSD_CANDIDATES);
        else if (e->algorithm==BP_LCGCD)
            fprintf(fp," delta=%zu candidate_limit=%" PRIu64 " post_policy=%s stop_policy=%s",
                e->delta,e->candidate_limit,e->post_policy==BP_POST_ALWAYS ? "always" : "on_failure",
                e->stop_policy==QUANTUM_STOP_DAI ? "dai" :
                e->stop_policy==QUANTUM_STOP_DISABLED ? "disabled" : "trivial");
        fputc('\n',fp);
    }
    fprintf(fp,"# lc_defaults state_limit=%zu slva_max_candidates=%zu slva_max_bytes=%zu\n",
        quantumLcDefaults.state_limit,quantumLcDefaults.slva_max_candidates,quantumLcDefaults.slva_max_bytes);
}

static void QuantumResultPrint(FILE *fp, double p, const QuantumExperiment *experiment,
                               uint64_t frmNum, const QuantumStatistic *stat)
{
    fprintf(fp,"%.17g,%s,%s,%" PRIu64 ",%" PRIu64 ",%.17g,%" PRIu64 ",%.17g,%" PRIu64 ",%.17g,%s,"
        "%" PRIu64 ",%.17g,%.17g,%" PRIu64 ",%.17g\n",
        p,experiment->name,algorithm_name(experiment->algorithm),
        frmNum,stat->errFrmNum,(double)stat->errFrmNum/frmNum,
        stat->iterNum,(double)stat->iterNum/frmNum,stat->searchNum,(double)stat->searchNum/frmNum,
        experiment->bp_fixed_iterations ? "fixed" : "normal",
        stat->postNum,stat->postSeconds,stat->postNum ? stat->postSeconds/stat->postNum : 0,
        stat->candidateNum,(double)stat->candidateNum/frmNum);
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
            experiment->nms_scale<=0 || experiment->nms_scale>1 ||
            (experiment->algorithm!=QNMS && experiment->algorithm!=BP_OSD && experiment->algorithm!=BP_LCGCD)) {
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
        bpSource[i]=i;
        for (size_t j=0; j<i; ++j)
            //检查之前是否存在 BP 参数相同的实验，复用
            if (bpPara[j].max_iterations==bpPara[i].max_iterations && bpPara[j].fixed_iterations==bpPara[i].fixed_iterations && bpPara[j].nms_scale==bpPara[i].nms_scale) {
                bpSource[i]=bpSource[j];
                break;
            }
        if (bpSource[i]==i) {
            if (qbp_workspace_init(&bpDataMem[i],&quantumCode)!=QUANTUM_OK) 
                goto finish;
            ++bpGroupNum;
        }
        if (experiment->algorithm==BP_OSD) {
            DecodeStatus status=quantum_osd_init(&osdDataMem[i],&quantumCode);
            if (status!=DECODE_SUCCESS) {
                fprintf(stderr,"INPUT_ERROR: %s init %s (qOSD-10 requires 2*n-rank(Hsyn)>=10).\n",
                    experiment->name,status_name(status));
                goto finish;
            }
        } else if (experiment->algorithm==BP_LCGCD) {
            QuantumLcgcdConfig lcPara=quantumLcDefaults;
            lcPara.delta=experiment->delta;
            lcPara.candidate_limit=experiment->candidate_limit;
            lcPara.post_policy=experiment->post_policy;
            lcPara.stop_policy=experiment->stop_policy;
            DecodeStatus status=quantum_decoder_init(&lcDataMem[i],&quantumCode,&lcPara);
            if (status!=DECODE_SUCCESS) {
                fprintf(stderr,"INPUT_ERROR: %s init %s.\n",experiment->name,status_name(status));
                goto finish;
            }
            logicalDataMem=&lcDataMem[i];
        }
        fprintf(stderr,"%s: %s BP=%zu (%s) scale=%.6g delta=%zu limit=%" PRIu64 " post=%s stop=%d\n",
            experiment->name,algorithm_name(experiment->algorithm),
            experiment->bp_iterations,experiment->bp_fixed_iterations ? "fixed" : "normal",
            experiment->nms_scale,experiment->delta,
            experiment->algorithm==BP_OSD ? (uint64_t)QUANTUM_OSD_CANDIDATES : experiment->candidate_limit,
            experiment->post_policy==BP_POST_ALWAYS ? "always" : "on_failure",experiment->stop_policy);
    }
    /* A QNMS-only array still uses the existing TASK2 logical-check API. */
    if (!logicalDataMem) {
        QuantumLcgcdConfig checkPara={.slva_max_candidates=1};
        if (quantum_decoder_init(&logicalOnlyDataMem,&quantumCode,&checkPara)!=DECODE_SUCCESS) 
            goto finish;
        logicalDataMem=&logicalOnlyDataMem;
    }
    rsltFp=fopen(simPara.rsltFile,"w");
    if (!rsltFp) { 
        perror(simPara.rsltFile); 
        goto finish;
    }
    QuantumConfigPrint(rsltFp,&simPara,&quantumCode,logicalDataMem->syndrome_form.rank,bpGroupNum);
    fputs("p,experiment,algorithm,frames,failures,ler,bp_iterations,avg_bp_iterations,"
          "lc_searches,avg_lc_searches,bp_mode,post_invocations,post_seconds,avg_post_seconds,"
          "post_candidates,avg_post_candidates\n",rsltFp);
    if (ferror(rsltFp) || fflush(rsltFp)!=0) { fputs("IO_ERROR: CSV write failed.\n",stderr); goto finish; }
    
    QbpPrior prior={n,priorLlr,priorLlr+n,priorLlr+2*n};
    fprintf(stderr,"Quantum: n=%zu m=%zu k=%zu experiments=%d BP_groups=%zu seed=%" PRIu64 "\n",
        n,quantumCode.graph.rows,n-logicalDataMem->syndrome_form.rank,experimentNum,bpGroupNum,simPara.randSeed);

    for (size_t pointIdx=0; ; ++pointIdx) {
        double p=simPara.pStart+pointIdx*simPara.pStep;
        if (p>simPara.pStop+simPara.pStep*1e-9) break;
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
        uint64_t frmNum=0;
        while (frmNum<simPara.maxFrmNum) {
            quantum_depolarizing_sample(p,simPara.randSeed,frmNum,n,physicalError);
            quantum_code_syndrome(&quantumCode,physicalError,n,&syndrome);
            QbpResult posterior[experimentNum];
            for (size_t i=0; i<experimentNum; ++i) {
                //代表实验真正进行BP
                if (bpSource[i]==i) {
                    if (qbp_decode(&bpDataMem[i],&bpPara[i],&prior,&syndrome,&posterior[i])!=QUANTUM_OK) {
                        fprintf(stderr,"DECODE_ERROR: BP p=%.6g frame=%" PRIu64 "\n",p,frmNum);
                        goto finish;
                    }
                } else posterior[i]=posterior[bpSource[i]];//不再执行QNMS，而是直接复用之前的 BP 输出
            }
            for (size_t i=0; i<experimentNum; ++i) {
                const Pauli *recovery=posterior[i].hard_estimate;
                uint64_t searches=0;
                bool postNeeded=experiments[i].algorithm==BP_OSD ? !posterior[i].syndrome_matched :
                    experiments[i].algorithm==BP_LCGCD &&
                    (!posterior[i].syndrome_matched || experiments[i].post_policy==BP_POST_ALWAYS);
                if (postNeeded) {
                    QuantumDecodeResult result;
                    clock_t started=clock();
                    DecodeStatus status=experiments[i].algorithm==BP_OSD ?
                        quantum_bp_osd_decode(osdDataMem[i],&posterior[i],&syndrome,&result) :
                        quantum_lcgcd_decode(&lcDataMem[i],&posterior[i],&syndrome,&result);
                    double seconds=(double)(clock()-started)/CLOCKS_PER_SEC;
                    if (status!=DECODE_SUCCESS && status!=DECODE_TRUNCATED) {
                        fprintf(stderr,"DECODE_ERROR: %s %s\n",experiments[i].name,status_name(status));
                        goto finish;
                    }
                    recovery=result.candidate_valid ? result.recovery : NULL;
                    stat[i].postNum+=result.postprocess_invoked;
                    stat[i].postSeconds+=seconds;
                    stat[i].candidateNum+=result.stats.candidates_evaluated;
                    if (experiments[i].algorithm==BP_LCGCD) 
                        searches=result.stats.candidates_evaluated;
                }
                QuantumRecoveryCheck check={0};
                if (recovery) 
                    quantum_recovery_check(logicalDataMem,physicalError,recovery,n,&check);
                stat[i].errFrmNum+=!check.logical_success;
                stat[i].iterNum+=posterior[i].iterations_used;
                stat[i].searchNum+=searches;
            }
            ++frmNum;
            bool allReached=simPara.stopErrFrmNum!=0;
            for (size_t i=0; i<experimentNum; ++i)
                if (stat[i].errFrmNum<simPara.stopErrFrmNum) 
                    allReached=false;
            if (allReached) 
                break;
        }
        fprintf(stderr,"p=%.6g frames=%" PRIu64,p,frmNum);
        for (size_t i=0; i<experimentNum; ++i) {
            fprintf(stderr," | %s fail=%" PRIu64 " LER=%.5g BP=%.3f cand=%.3f post=%" PRIu64 " tpost=%.3fus",experiments[i].name,
                stat[i].errFrmNum,(double)stat[i].errFrmNum/frmNum,
                (double)stat[i].iterNum/frmNum,(double)stat[i].candidateNum/frmNum,
                stat[i].postNum,stat[i].postNum ? 1e6*stat[i].postSeconds/stat[i].postNum : 0);
            QuantumResultPrint(rsltFp,p,&experiments[i],frmNum,&stat[i]);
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
        quantum_decoder_free(&lcDataMem[i]);
    }
    quantum_decoder_free(&logicalOnlyDataMem);
    quantum_code_free(&quantumCode);
    binary_matrix_free(&hx); binary_matrix_free(&hz);
    bit_vector_free(&syndrome);
    free(physicalError); free(priorLlr);
    return exitCode;
}
