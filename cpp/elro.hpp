// elro.hpp
// Elastic Latch–Recoil Optimization (ELRO): Domain-Agnostic Header-Only C++17 Library
// Copyright (c) 2026 Surya Halder. All Rights Reserved. Prior written permission required for use.
//
// Features:
//   - Strict evaluation-budget enforcement (FE <= maxEvaluations)
//   - Phase 1: Initial colony evaluation
//   - Phase 2 (70% FE): Three-state Elastic Latch Colony Loop
//       * State A: Latch Release (DE/current-to-pbest/1 + 0.65x greedy momentum extension)
//       * State B: Elastic Rebound (opposition reflection, cross-block symmetry, truncated Cauchy leaps)
//       * State C: Tight Damped Contraction (decaying Gaussian contraction)
//       * Elite-Guided Colony Alarm on prolonged global stalls
//   - Phase 3 (30% FE): Deterministic Multi-Scale Hooke-Jeeves + Diagonal Pattern Move
//       + Coupled Paired-Dimension Probes

#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace elro {

struct Config {
    std::vector<double> lower;
    std::vector<double> upper;
    int populationSize = 25;
    int maxEvaluations = 2000;
    double refineFraction = 0.30; // Fraction of budget reserved for Phase 3 Hooke-Jeeves
    // Optional ablation flags (all true in full ELRO)
    bool enableLatchRelease = true;
    bool enableElasticRebound = true;
    bool enableDampedContraction = true;
    bool enableColonyAlarm = true;
    bool enableMomentumExt = true;
    bool enablePairedProbes = true;
    bool enableSymmetryCoupling = false;
};

struct Stats {
    int strikes = 0;
    int escapes = 0;
    int resets = 0;
    int alarms = 0;
    int polish = 0;
    int refine = 0;
};

struct Result {
    std::string algorithm = "ELRO";
    std::vector<double> bestX;
    double bestFit = std::numeric_limits<double>::infinity();
    std::vector<double> history; // bestFit after every single evaluation (length == maxEvaluations)
    int evaluations = 0;
    unsigned int seed = 1;
    int iterations = 0;
    Stats states;
};

inline std::vector<double> clampVec(const std::vector<double>& x,
                                    const std::vector<double>& lb,
                                    const std::vector<double>& ub) {
    std::vector<double> out(x.size());
    for (size_t i = 0; i < x.size(); ++i) {
        out[i] = std::min(ub[i], std::max(lb[i], x[i]));
    }
    return out;
}

template <typename ObjectiveFn>
Result optimize(ObjectiveFn&& objective,
                const Config& cfg,
                unsigned int seed = 1,
                const std::vector<std::vector<double>>& initial = {}) {
    const size_t dim = cfg.lower.size();
    if (dim == 0 || cfg.upper.size() != dim) {
        throw std::invalid_argument("Lower and upper bounds must match non-zero dimension.");
    }
    if (cfg.maxEvaluations <= 0) {
        throw std::invalid_argument("maxEvaluations must be positive.");
    }

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::normal_distribution<double> norm01(0.0, 1.0);
    auto randU = [&]() { return u01(rng); };
    auto randN = [&]() { return norm01(rng); };
    auto randInt = [&](int lo, int hi) {
        std::uniform_int_distribution<int> dist(lo, hi);
        return dist(rng);
    };

    const std::vector<double>& lb = cfg.lower;
    const std::vector<double>& ub = cfg.upper;
    std::vector<double> span(dim);
    for (size_t d = 0; d < dim; ++d) {
        span[d] = ub[d] - lb[d];
    }

    const int n = initial.empty() ? cfg.populationSize : static_cast<int>(initial.size());
    std::vector<std::vector<double>> positions(n, std::vector<double>(dim));
    if (initial.empty()) {
        for (int i = 0; i < n; ++i) {
            for (size_t d = 0; d < dim; ++d) {
                positions[i][d] = lb[d] + randU() * span[d];
            }
        }
    } else {
        for (int i = 0; i < n; ++i) {
            positions[i] = clampVec(initial[i], lb, ub);
        }
    }

    const int maxEval = cfg.maxEvaluations;
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double kPi = 3.14159265358979323846;

    std::vector<double> fitness(n, inf);
    std::vector<int> stagnation(n, 0);

    Result res;
    res.seed = seed;
    res.bestX = positions[0];
    res.history.assign(maxEval, inf);

    auto evalAndRecord = [&](const std::vector<double>& x, double& outCost) -> bool {
        double f = objective(x);
        if (!std::isfinite(f)) {
            f = 1e20;
        }
        const int idx = res.evaluations;
        res.evaluations += 1;
        bool improved = false;
        if (f < res.bestFit) {
            res.bestFit = f;
            res.bestX = x;
            improved = true;
        }
        res.history[idx] = res.bestFit;
        outCost = f;
        return improved;
    };

    // ---------------- Phase 1: Initial Colony Evaluation ----------------
    const int initCount = std::min(n, maxEval);
    for (int i = 0; i < initCount; ++i) {
        evalAndRecord(positions[i], fitness[i]);
    }
    if (initCount < n) {
        int validIdx = static_cast<int>(
            std::min_element(fitness.begin(), fitness.begin() + initCount) - fitness.begin());
        for (int i = initCount; i < n; ++i) {
            positions[i] = positions[validIdx];
            fitness[i] = fitness[validIdx];
        }
    }

    int noImproveSteps = 0;
    const int desiredRefine = (cfg.refineFraction > 0.0)
        ? std::max(12, static_cast<int>(std::lround(cfg.refineFraction * maxEval)))
        : 0;
    const int refineBudget = std::min(desiredRefine, std::max(0, maxEval - res.evaluations));
    const int mainLimit = maxEval - refineBudget;

    auto sortOrder = [&]() {
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return fitness[a] < fitness[b]; });
        return order;
    };

    // ---------------- Phase 2: Multi-State Elastic Latch Colony Search ----------------
    while (res.evaluations < mainLimit) {
        res.iterations += 1;
        const double frac = static_cast<double>(res.evaluations) / maxEval;

        std::vector<int> order = sortOrder();
        const int topK = std::max(2, static_cast<int>(std::ceil(0.25 * n)));

        std::vector<double> eliteMean(dim, 0.0);
        for (int k = 0; k < topK; ++k) {
            for (size_t d = 0; d < dim; ++d) {
                eliteMean[d] += positions[order[k]][d];
            }
        }
        for (size_t d = 0; d < dim; ++d) {
            eliteMean[d] /= topK;
        }

        std::vector<double> eliteStd(dim, 0.0);
        for (size_t d = 0; d < dim; ++d) {
            if (topK > 1) {
                double acc = 0.0;
                for (int k = 0; k < topK; ++k) {
                    double diff = positions[order[k]][d] - eliteMean[d];
                    acc += diff * diff;
                }
                eliteStd[d] = std::sqrt(acc / (topK - 1)) + 1e-4 * span[d];
            } else {
                eliteStd[d] = 1e-4 * span[d];
            }
        }

        // Elite-Guided Colony Alarm
        if (cfg.enableColonyAlarm &&
            noImproveSteps >= std::max(2 * n, 25) &&
            frac < 0.65 &&
            (mainLimit - res.evaluations) >= static_cast<int>(std::ceil(0.3 * n))) {
            res.states.alarms += 1;
            noImproveSteps = 0;
            const int worstCount = std::max(2, static_cast<int>(std::ceil(0.30 * n)));
            for (int w = 1; w <= worstCount; ++w) {
                if (res.evaluations >= mainLimit) break;
                const int idx = order[n - w];
                std::vector<double> probe(dim);
                if (w % 2 == 1) {
                    for (size_t d = 0; d < dim; ++d) {
                        double cStep = std::clamp(std::tan(kPi * (randU() - 0.5)), -3.0, 3.0);
                        probe[d] = res.bestX[d] + 0.06 * cStep * eliteStd[d];
                    }
                } else {
                    for (size_t d = 0; d < dim; ++d) {
                        probe[d] = eliteMean[d] + 0.20 * randN() * eliteStd[d];
                    }
                }
                probe = clampVec(probe, lb, ub);
                double f = 0.0;
                bool improved = evalAndRecord(probe, f);
                res.states.resets += 1;
                if (f < fitness[idx]) {
                    positions[idx] = probe;
                    fitness[idx] = f;
                    stagnation[idx] = 0;
                }
                if (improved) noImproveSteps = 0;
            }
            order = sortOrder();
        }

        // Iterate agents in ascending fitness rank order
        for (int r = 0; r < n; ++r) {
            if (res.evaluations >= mainLimit) break;
            const int i = order[r];
            const std::vector<double> xi = positions[i];
            const int pbestIdx = order[randInt(0, topK - 1)];
            const std::vector<double>& pbest = positions[pbestIdx];

            int r1 = i, r2 = i;
            if (n >= 3) {
                do { r1 = randInt(0, n - 1); } while (r1 == i);
                do { r2 = randInt(0, n - 1); } while (r2 == i || r2 == r1);
            }

            std::vector<double> trial(dim);

            const bool triggerEscape = cfg.enableElasticRebound &&
                ((res.iterations == 1 && (r + 1) > static_cast<int>(std::ceil(0.5 * n))) ||
                 stagnation[i] >= 3);

            if (triggerEscape) {
                // ---- State B: Elastic Rebound ----
                res.states.escapes += 1;
                stagnation[i] = 0;

                if (res.iterations <= 2 && (res.states.escapes % 2 == 1)) {
                    // Opposition-based reflection across box center + small jitter
                    for (size_t d = 0; d < dim; ++d) {
                        double opp = lb[d] + ub[d] - xi[d];
                        trial[d] = opp + 0.02 * span[d] * randN();
                    }
                } else if (cfg.enableSymmetryCoupling && (res.states.escapes % 3 == 0) && dim >= 2 && (dim % 2 == 0)) {
                    // Cross-half symmetry coupling + decaying Gaussian perturbation
                    trial = res.bestX;
                    const size_t half = dim / 2;
                    for (size_t d = 0; d < half; ++d) {
                        trial[half + d] = res.bestX[d] * (0.80 + 0.40 * randU());
                    }
                    for (size_t d = 0; d < dim; ++d) {
                        trial[d] += 0.02 * (1.0 - frac) * span[d] * randN();
                    }
                } else {
                    // Elite-centered truncated Cauchy ballistic jump
                    for (size_t d = 0; d < dim; ++d) {
                        double cStep = std::clamp(std::tan(kPi * (randU() - 0.5)), -3.0, 3.0);
                        trial[d] = res.bestX[d] +
                                   0.05 * (1.0 - 0.6 * frac) * cStep * (eliteStd[d] + 0.02 * span[d]);
                    }
                }
            } else if (cfg.enableDampedContraction && frac > 0.55) {
                // ---- State C: Tight Damped Contraction ----
                res.states.polish += 1;
                const double factor = 0.030 * std::pow(1.0 - 0.8 * frac, 1.5) + 0.003;
                for (size_t d = 0; d < dim; ++d) {
                    double radius = factor * span[d];
                    double step = 0.45 * randU() * (res.bestX[d] - xi[d]) +
                                  0.30 * (pbest[d] - xi[d]);
                    trial[d] = res.bestX[d] + 0.5 * step + radius * randN();
                }
            } else if (cfg.enableLatchRelease) {
                // ---- State A: Latch Release (DE/current-to-pbest/1) ----
                res.states.strikes += 1;
                const double F1 = 0.55 + 0.35 * (1.0 - frac) * randU();
                const double F2 = 0.35 + 0.25 * randU();
                const double CR = 0.80 + 0.15 * frac;
                const int jrand = randInt(0, static_cast<int>(dim) - 1);

                trial = xi;
                for (size_t d = 0; d < dim; ++d) {
                    double snap = F1 * (res.bestX[d] - xi[d]) +
                                  F2 * (pbest[d] - xi[d]) +
                                  0.45 * (1.0 - 0.4 * frac) * (positions[r1][d] - positions[r2][d]);
                    if (randU() < CR || static_cast<int>(d) == jrand) {
                        trial[d] = xi[d] + snap;
                    }
                }
            } else {
                // Fallback perturbation if Latch Release disabled in ablation
                res.states.strikes += 1;
                for (size_t d = 0; d < dim; ++d) {
                    trial[d] = xi[d] + 0.10 * (1.0 - 0.8 * frac) * span[d] * randN();
                }
            }

            trial = clampVec(trial, lb, ub);
            double f = 0.0;
            bool improved = evalAndRecord(trial, f);

            if (f < fitness[i]) {
                std::vector<double> stepDir(dim);
                for (size_t d = 0; d < dim; ++d) {
                    stepDir[d] = trial[d] - positions[i][d];
                }
                positions[i] = trial;
                fitness[i] = f;
                stagnation[i] = 0;

                // Greedy momentum extension on new global best
                if (cfg.enableMomentumExt && improved && res.evaluations < mainLimit) {
                    std::vector<double> ext(dim);
                    for (size_t d = 0; d < dim; ++d) {
                        ext[d] = trial[d] + 0.65 * stepDir[d];
                    }
                    ext = clampVec(ext, lb, ub);
                    double fExt = 0.0;
                    bool impExt = evalAndRecord(ext, fExt);
                    res.states.strikes += 1;
                    if (fExt < fitness[i]) {
                        positions[i] = ext;
                        fitness[i] = fExt;
                    }
                    improved = improved || impExt;
                }
            } else {
                stagnation[i] += 1;
            }

            if (improved) {
                noImproveSteps = 0;
            } else {
                noImproveSteps += 1;
            }
        }
    }

    // ---------------- Phase 3: Multi-Scale Hooke-Jeeves & Paired Refinement ----------------
    if (res.evaluations < maxEval) {
        std::vector<double> stepSize(dim);
        for (size_t d = 0; d < dim; ++d) {
            stepSize[d] = 0.040 * span[d];
        }

        // Interleave first/second half indices for even dimensions, sequential otherwise
        std::vector<size_t> dimOrder;
        dimOrder.reserve(dim);
        if (dim % 2 == 0) {
            const size_t half = dim / 2;
            for (size_t k = 0; k < half; ++k) {
                dimOrder.push_back(k);
                dimOrder.push_back(half + k);
            }
        } else {
            dimOrder.resize(dim);
            std::iota(dimOrder.begin(), dimOrder.end(), 0);
        }

        int sweepCount = 0;
        while (res.evaluations < maxEval) {
            res.iterations += 1;
            sweepCount += 1;
            const std::vector<double> baseX = res.bestX;
            const double baseFit = res.bestFit;

            for (size_t k = 0; k < dim; ++k) {
                if (res.evaluations >= maxEval) break;
                const size_t d = dimOrder[k];

                std::vector<double> probePlus = res.bestX;
                probePlus[d] = std::min(ub[d], res.bestX[d] + stepSize[d]);
                double dummy = 0.0;
                bool imp1 = evalAndRecord(probePlus, dummy);
                res.states.refine += 1;

                if (!imp1 && res.evaluations < maxEval) {
                    std::vector<double> probeMinus = res.bestX;
                    probeMinus[d] = std::max(lb[d], res.bestX[d] - stepSize[d]);
                    bool imp2 = evalAndRecord(probeMinus, dummy);
                    res.states.refine += 1;
                    if (imp2) {
                        stepSize[d] = std::min(0.15 * span[d], 1.20 * stepSize[d]);
                    } else {
                        stepSize[d] = std::max(1e-5 * span[d], 0.50 * stepSize[d]);
                    }
                } else if (imp1) {
                    stepSize[d] = std::min(0.15 * span[d], 1.20 * stepSize[d]);
                }
            }

            // Diagonal Hooke-Jeeves Pattern Move
            if (res.bestFit < baseFit && res.evaluations < maxEval) {
                std::vector<double> pat(dim);
                for (size_t d = 0; d < dim; ++d) {
                    pat[d] = res.bestX[d] + 0.80 * (res.bestX[d] - baseX[d]);
                }
                pat = clampVec(pat, lb, ub);
                double dummy = 0.0;
                evalAndRecord(pat, dummy);
                res.states.refine += 1;
            }

            // Paired-dimension probes after first 2 sweeps (up to 3 coupled pairs per sweep)
            if (cfg.enablePairedProbes && dim >= 2 && (dim % 2 == 0) &&
                sweepCount >= 2 && res.evaluations < maxEval) {
                const size_t half = dim / 2;
                const size_t numPairs = std::min<size_t>(3, half);
                for (size_t p = 0; p < numPairs; ++p) {
                    if (res.evaluations >= maxEval) break;
                    const size_t pairIdx = (half <= 3)
                        ? p
                        : static_cast<size_t>(randInt(0, static_cast<int>(half) - 1));
                    const size_t d1 = pairIdx;
                    const size_t d2 = half + pairIdx;
                    const double pairStep = 0.5 * (stepSize[d1] + stepSize[d2]);

                    std::vector<double> probe = res.bestX;
                    probe[d1] = std::min(ub[d1], res.bestX[d1] + pairStep);
                    probe[d2] = std::min(ub[d2], res.bestX[d2] + pairStep);
                    probe = clampVec(probe, lb, ub);
                    double dummy = 0.0;
                    bool impP = evalAndRecord(probe, dummy);
                    res.states.refine += 1;

                    if (!impP && res.evaluations < maxEval) {
                        std::vector<double> probe2 = res.bestX;
                        probe2[d1] = std::max(lb[d1], res.bestX[d1] - pairStep);
                        probe2[d2] = std::max(lb[d2], res.bestX[d2] - pairStep);
                        probe2 = clampVec(probe2, lb, ub);
                        evalAndRecord(probe2, dummy);
                        res.states.refine += 1;
                    }
                }
            }
        }
    }

    return res;
}

} // namespace elro
