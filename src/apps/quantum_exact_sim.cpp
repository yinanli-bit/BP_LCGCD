// Stream frame observations to a temporary CSV for tools/run_hw_p1.py.
// Only this experiment harness links the legacy comparison decoders.
extern "C" {
#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_lcosd.h"
}
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool ok, const char *message)
{
    if (!ok) throw std::runtime_error(message);
}

struct Experiment {
    QuantumCode code{};
    QuantumExactWorkspace exact{};
    QuantumDecoderWorkspace lc{};
    QuantumLcosdWorkspace *osd=nullptr;
    BitVector syndrome{};
    BinaryMatrix hx{},hz{};
    ~Experiment()
    {
        quantum_lcosd_free(osd);
        quantum_decoder_free(&lc);
        quantum_exact_free(&exact);
        bit_vector_free(&syndrome);
        quantum_code_free(&code);
        binary_matrix_free(&hx);
        binary_matrix_free(&hz);
    }

    static void load(BinaryMatrix &h, const char *path)
    {
        FILE *f=std::fopen(path,"r");
        require(f,"matrix open");
        auto status=binary_matrix_load(f,&h);
        std::fclose(f);
        require(status==GF2_OK,"matrix load");
    }

    void init(char **paths, bool legacy)
    {
        load(hx,paths[0]);
        load(hz,paths[1]);
        require(quantum_code_init(&code,&hx,&hz)==QUANTUM_OK,"code");
        require(bit_vector_init(&syndrome,hx.rows)==GF2_OK,"syndrome allocation");
        require(quantum_exact_init(&exact,&code)==DECODE_SUCCESS,"exact init");
        // Reuse the original offline stabilizer membership checker also
        // when legacy postprocessing is disabled. Never used by Exact-GCD.
        QuantumLcgcdConfig config{};
        config.score_mode=PRIOR_WEIGHT;
        config.stop_policy=QUANTUM_STOP_DISABLED;
        config.delta=legacy?8:0;
        config.candidate_limit=128;
        require(quantum_decoder_init(&lc,&code,&config)==DECODE_SUCCESS,"LC init");
        if (legacy) {
            auto cfg=quantum_lcosd_defaults;
            cfg.candidate_limit=128;
            require(quantum_lcosd_init(&osd,&code,&cfg)==DECODE_SUCCESS,"LCOSD init");
        }
    }

    bool success(const Pauli *physical, const Pauli *recovery)
    {
        QuantumRecoveryCheck c{};
        require(quantum_recovery_check(&lc,physical,recovery,hx.cols,&c)==QUANTUM_OK &&
                c.syndrome_matched,"invalid recovery");
        return c.logical_success;
    }

    void simulate(double p, size_t frames, size_t tmax, uint64_t seed, const std::vector<size_t> &limits);
};

double elapsed(std::clock_t start)
{
    return double(std::clock()-start)/CLOCKS_PER_SEC;
}

const char *reason(const QuantumExactResult &r)
{
    if (r.reason==DECODE_STOP_BUDGET) return "budget";
    if (r.reason==DECODE_STOP_EXHAUSTED) return "exhausted";
    if (r.early==QUANTUM_EARLY_TRIVIAL && r.proven) return "strict";
    if (r.early==QUANTUM_EARLY_DAI && !r.proven) return "dai";
    throw std::runtime_error("unclassified stop");
}

void Experiment::simulate(double p, size_t frames, size_t tmax, uint64_t seed,
                          const std::vector<size_t> &limits)
{
    const size_t n=hx.cols, cap=limits.front();
    PauliProbabilities probs{};
    double llr[3];
    require(quantum_depolarizing_probabilities(p,&probs)==QUANTUM_OK &&
            quantum_prior_llr(&probs,llr)==QUANTUM_OK,"channel");
    std::vector<double> prior(n,llr[0]);
    QbpPrior input{n,prior.data(),prior.data(),prior.data()};
    QbpConfig bp{};
    bp.max_iterations=tmax;
    bp.nms_scale=.625;
    bp.fixed_iterations=false;

    const char *names[]={"PW-OFF","SWT-OFF","SWT-TRIVIAL","SWT-DAI"};
    std::vector<Pauli> physical(n),prefix(n*cap),trace(n*cap),off(n);
    std::vector<PauliSwt> swt(n);
    size_t bp_calls=0, failed=0, searches=0, verified=0, comparisons=0;
    std::puts("frame,method,L,wrong,eval,best,updates,first,reason,push,pop,peek,expanded,peak,strict_tests,dai_tests,dai_qubits,fallback,changed,worse,cpu_s,bp_iterations,matched,logloss,hard_error");
    for (size_t f=0;f<frames;++f) {
        require(quantum_depolarizing_sample(p,seed,f,n,physical.data())==QUANTUM_OK &&
                quantum_code_syndrome(&code,physical.data(),n,&syndrome)==QUANTUM_OK,"sample");
        QbpResult post{};
        auto start=std::clock();
        auto b=qbp_decode(&exact.bp,&bp,&input,&syndrome,&post);
        double seconds=elapsed(start);
        ++bp_calls;
        require(b==QUANTUM_OK && post.iterations_used<=tmax &&
                (post.syndrome_matched || post.iterations_used==tmax),"bounded BP");
        // Evaluation only. No truth-dependent data enter any search call.
        bool bp_wrong=!post.syndrome_matched || !success(physical.data(),post.hard_estimate);
        double loss=0, hard=0;
        if (!post.syndrome_matched) {
            require(qbp_posterior_to_swt(&post,swt.data())==QUANTUM_OK,"posterior");
            for (size_t i=0;i<n;++i) {
                double sum=0;
                for (double w:swt[i].w) sum+=std::exp(-w);
                loss+=swt[i].w[physical[i]]+std::log(sum);
                hard+=post.hard_estimate[i]!=physical[i];
            }
        }
        std::printf("%zu,QNMS,0,%d,0,0,0,0,bp,0,0,0,0,0,0,0,0,0,0,0,%.9g,%zu,%d,%.12g,%.12g\n",
                    f,int(bp_wrong),seconds,post.iterations_used,post.syndrome_matched,loss/n,hard/n);
        if (post.syndrome_matched) continue;
        if (!failed) std::fprintf(stderr,"first_bp_failure=%zu\n",f);
        ++failed;
        size_t hit=0;
        for (size_t limit:limits) {
            QuantumExactResult golden{};
            for (int m=0;m<4;++m) {
                QuantumExactConfig cfg{limit,m?POSTERIOR_SWT:PRIOR_WEIGHT,
                    m<2?QUANTUM_STOP_DISABLED:m==2?QUANTUM_STOP_TRIVIAL:QUANTUM_STOP_DAI};
                QuantumExactTrace sink{cap,trace.data(),nullptr};
                QuantumExactResult r{};
                start=std::clock();
                auto status=quantum_exact_search(&exact,&cfg,&post,&syndrome,&sink,&r);
                seconds=elapsed(start);
                ++searches;
                if ((status!=DECODE_SUCCESS && status!=DECODE_TRUNCATED) || !r.recovery) {
                    std::fprintf(stderr,"frame=%zu L=%zu method=%s status=%d reason=%d\n",f,limit,names[m],status,r.reason);
                    throw std::runtime_error("postprocessing failure");
                }
                require(r.post_invoked && r.best_index && r.best_index<=r.evaluated &&
                        r.evaluated<=limit && r.evaluated==r.pops && r.pushes>=r.pops &&
                        std::equal(r.recovery,r.recovery+n,trace.data()+n*(r.best_index-1)),"candidate accounting");
                verified+=r.evaluated;
                // All arms record the same kind of trace. Logical diagnostics
                // run AFTER timing. Restrict hits to each actual prefix.
                if (limit==cap && !m) {
                    require(r.evaluated==cap,"budget exceeds space");
                    prefix=trace;
                    for (size_t j=0;j<cap;++j)
                        if (success(physical.data(),prefix.data()+n*j)) { hit=j+1; break; }
                } else require(std::equal(trace.data(),trace.data()+n*r.evaluated,prefix.data()),"prefix mismatch");
                if (m==1) {
                    golden=r;
                    std::copy_n(r.recovery,n,off.data());
                }
                bool changed=m>1 && !std::equal(off.begin(),off.end(),r.recovery);
                if (m==2) {
                    require(!changed && r.evaluated<=golden.evaluated && r.cost==golden.cost &&
                            r.best_index==golden.best_index,"strict mismatch");
                    ++comparisons;
                }
                bool wrong=!success(physical.data(),r.recovery);
                size_t first=hit<=r.evaluated?hit:0;
                require(wrong || first,"diagnostic mismatch");
                std::printf("%zu,%s,%zu,%d,%zu,%zu,%zu,%zu,%s,%llu,%llu,%llu,%llu,%zu,%llu,%llu,%zu,%d,%d,%d,%.9g,0,0,0,0\n",
                    f,names[m],limit,int(wrong),r.evaluated,r.best_index,r.updates,first,reason(r),
                    (unsigned long long)r.pushes,(unsigned long long)r.pops,(unsigned long long)r.peeks,
                    (unsigned long long)r.expanded,r.heap_peak,(unsigned long long)r.strict_tests,
                    (unsigned long long)r.dai_tests,r.dai_qubits,int(r.bound_unavailable),int(changed),
                    int(m>1 && r.cost>golden.cost),seconds);
            }
        }
        if (osd) for (int mode:{0,1}) {
            QuantumDecodeResult r{};
            start=std::clock();
            auto status=mode?quantum_bp_lcosd_decode(osd,&post,&syndrome,&r):
                             quantum_lcgcd_decode(&lc,&post,&syndrome,&r);
            seconds=elapsed(start);
            require((status==DECODE_SUCCESS || status==DECODE_TRUNCATED) && r.candidate_valid &&
                    r.stop_reason==DECODE_STOP_BUDGET && r.stats.candidates_evaluated==128,"legacy result");
            bool wrong=!success(physical.data(),r.recovery);
            std::printf("%zu,%s,128,%d,128,0,0,0,budget,0,0,0,0,0,0,0,0,0,0,0,%.9g,0,0,0,0\n",
                        f,mode?"LCOSD":"LC-GCD",int(wrong),seconds);
        }
    }
    require(bp_calls==frames && searches==failed*4*limits.size(),"shared BP accounting");
    std::fprintf(stderr,"n=%zu rows=%zu rank=%zu Kb=%zu bp_calls=%zu failed=%zu exact_calls=%zu "
        "verified_candidates=%zu strict_pairs=%zu strict_mismatches=0 prefix_mismatches=0 resource=0\n",
        n,hx.rows,exact.form.rank,2*n-exact.form.rank,bp_calls,failed,searches,verified,comparisons);
    require(!std::fflush(stdout),"write");
}

size_t number(const char *s)
{
    require(s && *s && std::strspn(s,"0123456789")==std::strlen(s),"unsigned integer expected");
    return std::stoull(s);
}
}

int main(int argc,char **argv)
{
    try {
        require(argc>=9,"usage: quantum_exact_sim hx hz p frames Tmax seed legacy(0/1) L1 [L...]");
        size_t pos;
        double p=std::stod(argv[3],&pos);
        size_t frames=number(argv[4]), tmax=number(argv[5]), seed=number(argv[6]), legacy=number(argv[7]);
        require(pos==std::strlen(argv[3]) && p>0 && p<.75 && frames && tmax && legacy<=1,"parameter range");
        std::vector<size_t> limits;
        for (int i=8;i<argc;++i) limits.push_back(number(argv[i]));
        std::sort(limits.rbegin(),limits.rend());
        require(limits.back() && std::adjacent_find(limits.begin(),limits.end())==limits.end(),"positive unique limits");
        Experiment e;
        e.init(argv+1,legacy);
        require(limits.front()<=SIZE_MAX/e.hx.cols/sizeof(Pauli),"trace overflow");
        e.simulate(p,frames,tmax,seed,limits);
    } catch (const std::exception &ex) {
        std::fprintf(stderr,"ERROR %s\n",ex.what());
        return 1;
    }
}
