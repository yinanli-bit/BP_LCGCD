#pragma once
#include "bplcgcd/css_gcd.hpp"
extern "C" {
#include "bplcgcd/quantum_channel.h"
#include "bplcgcd/quantum_exact_gcd.h"
#include "bplcgcd/quantum_lcosd.h"
#include "bplcgcd/tep.h"
}
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <memory>
#include <numeric>
#include <string>
#include <stdexcept>

namespace experiment {
using namespace css;
inline void require(bool ok, const char *reason)
{
    if (!ok)
        throw std::runtime_error(reason);
}
struct Setup {
    BinaryMatrix hx{}, hz{};
    QuantumCode code{};
    BitVector s{};
    QuantumExactWorkspace exact{};
    QuantumDecoderWorkspace lc{};
    QuantumLcosdWorkspace *osd = nullptr;
    ~Setup()
    {
        quantum_lcosd_free(osd);
        quantum_decoder_free(&lc);
        quantum_exact_free(&exact);
        bit_vector_free(&s);
        quantum_code_free(&code);
        binary_matrix_free(&hx);
        binary_matrix_free(&hz);
    }
    void init(char **paths, bool legacy)
    {
        for (auto m : {&hx, &hz}) {
            FILE *fp = std::fopen(*paths++, "r");
            require(fp, "open");
            auto st = binary_matrix_load(fp, m);
            std::fclose(fp);
            require(st == GF2_OK, "matrix");
        }
        require(quantum_code_init(&code, &hx, &hz) == QUANTUM_OK && bit_vector_init(&s, hx.rows) == GF2_OK,
                "input");
        require(quantum_exact_init(&exact, &code) == DECODE_SUCCESS, "exact init");
        QuantumLcgcdConfig cfg{};
        cfg.delta = 8;
        cfg.candidate_limit = 128;
        cfg.stop_policy = QUANTUM_STOP_DISABLED;
        cfg.score_mode = PRIOR_WEIGHT;
        require(quantum_decoder_init(&lc, &code, &cfg) == DECODE_SUCCESS, "LC init");
        if (legacy) {
            auto o = quantum_lcosd_defaults;
            o.candidate_limit = 128;
            require(quantum_lcosd_init(&osd, &code, &o) == DECODE_SUCCESS, "OSD init");
        }
    }
    bool good(const Pauli *err, const Pauli *rec)
    {
        QuantumRecoveryCheck v{};
        require(quantum_recovery_check(&lc, err, rec, hx.cols, &v) == QUANTUM_OK && v.syndrome_matched,
                "invalid recovery");
        return v.logical_success;
    }
};

// A k-bit syndrome-independent projection per axis, used only after scoring.
// Span of the opposite kernel modulo the measured stabilizer checks.
struct Diagnostics {
    const Bank &b;
    std::vector<Bits> masks[2];
    explicit Diagnostics(const Bank &bank) : b(bank)
    {
        for (int a = 0; a < 2; a++) {
            std::array<Bits, N> rows{};
            auto extend = [&](Bits w) {
                for (int j = 0; j < b.n; j++)
                    if (w[j]) {
                        if (rows[j].none()) {
                            rows[j] = w;
                            return true;
                        }
                        w ^= rows[j];
                    }
                return false;
            };
            for (auto &h : b.axes[a].H)
                extend(h);
            for (auto &g : b.axes[1 - a].bank[0].generator)
                if (extend(g))
                    masks[a].push_back(g);
            require(masks[a].size() ==
                        b.n - b.axes[0].bank[0].pivot.size() - b.axes[1].bank[0].pivot.size(),
                    "logical dimension");
        }
    }
    bool correct(const Pair &w, const Pair &err) const
    {
        auto dx = w.x ^ err.x, dz = w.z ^ err.z;
        for (auto &h : masks[0])
            if ((dx & h).count() % 2)
                return false;
        for (auto &h : masks[1])
            if ((dz & h).count() % 2)
                return false;
        return true;
    }
};

}
