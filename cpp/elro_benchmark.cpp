// elro_benchmark.cpp
// Reproducible domain-independent benchmark suite for:
//   Elastic Latch–Recoil Optimization (ELRO) vs. Standard PSO, Canonical DE, and GWO
//   Suite A: 10 Shifted Continuous Benchmarks (D=10 @ 2,000 FEs, D=30 @ 6,000 FEs, 30 paired runs)
//            Shifting optima away from origin eliminates artificial zero-attraction bias.
//   Suite B: 3 Classical Engineering Design Problems (Spring, Welded Beam, Pressure Vessel, 30 runs)
//   Suite C: Component Ablation Study (Full ELRO vs. 4 ablated variants, D=10, 30 runs)
//
// Compile: g++ -O3 -std=c++17 elro_benchmark.cpp -o elro_benchmark

#include "elro.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

constexpr double PI_VAL = 3.14159265358979323846;

struct BenchFunc {
    std::string id;
    std::string name;
    std::string category;
    double lb;
    double ub;
    std::function<double(const std::vector<double>&)> fn;
};

static std::vector<double> makeShift(size_t dim, double lb, double ub, unsigned int seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(-0.35, 0.35);
    std::vector<double> s(dim);
    double span = ub - lb;
    double mid = 0.5 * (lb + ub);
    for (size_t d = 0; d < dim; ++d) {
        s[d] = mid + u(rng) * span;
    }
    return s;
}

static std::vector<BenchFunc> buildShiftedBenchmarks(size_t dim) {
    auto s1  = makeShift(dim, -100.0, 100.0, 101);
    auto s2  = makeShift(dim, -10.0,  10.0,  102);
    auto s3  = makeShift(dim, -100.0, 100.0, 103);
    auto s4  = makeShift(dim, -30.0,  30.0,  104);
    auto s5  = makeShift(dim, -100.0, 100.0, 105);
    auto s6  = makeShift(dim, -5.0,   10.0,  106);
    auto s7  = makeShift(dim, -5.12,  5.12,  107);
    auto s8  = makeShift(dim, -32.0,  32.0,  108);
    auto s9  = makeShift(dim, -600.0, 600.0, 109);
    auto s10 = makeShift(dim, -10.0,  10.0,  110);

    return {
        {"F1", "Shifted Sphere", "Unimodal Separable", -100.0, 100.0, [s1](const std::vector<double>& x) {
            double s = 0.0;
            for (size_t i = 0; i < x.size(); ++i) { double z = x[i] - s1[i]; s += z * z; }
            return s;
        }},
        {"F2", "Shifted Schwefel 2.22", "Unimodal Separable", -10.0, 10.0, [s2](const std::vector<double>& x) {
            double s = 0.0, p = 1.0;
            for (size_t i = 0; i < x.size(); ++i) {
                double a = std::abs(x[i] - s2[i]);
                s += a; p *= a;
            }
            return s + p;
        }},
        {"F3", "Shifted Ellipsoid", "Ill-Conditioned Unimodal", -100.0, 100.0, [s3](const std::vector<double>& x) {
            double s = 0.0;
            const double D = static_cast<double>(x.size());
            for (size_t i = 0; i < x.size(); ++i) {
                double z = x[i] - s3[i];
                double w = (D > 1.0) ? std::pow(1e6, static_cast<double>(i) / (D - 1.0)) : 1.0;
                s += w * z * z;
            }
            return s;
        }},
        {"F4", "Shifted Rosenbrock", "Non-Separable Valley", -30.0, 30.0, [s4](const std::vector<double>& x) {
            double s = 0.0;
            for (size_t i = 0; i + 1 < x.size(); ++i) {
                double zi = (x[i] - s4[i]) + 1.0;
                double znext = (x[i + 1] - s4[i + 1]) + 1.0;
                double a = znext - zi * zi;
                double b = 1.0 - zi;
                s += 100.0 * a * a + b * b;
            }
            return s;
        }},
        {"F5", "Shifted Schwefel 1.2", "Coupled Unimodal", -100.0, 100.0, [s5](const std::vector<double>& x) {
            double s = 0.0, acc = 0.0;
            for (size_t i = 0; i < x.size(); ++i) {
                acc += (x[i] - s5[i]);
                s += acc * acc;
            }
            return s;
        }},
        {"F6", "Shifted Zakharov", "Coupled Non-Separable", -5.0, 10.0, [s6](const std::vector<double>& x) {
            double s1 = 0.0, s2 = 0.0;
            for (size_t i = 0; i < x.size(); ++i) {
                double z = x[i] - s6[i];
                s1 += z * z;
                s2 += 0.5 * (i + 1.0) * z;
            }
            return s1 + s2 * s2 + std::pow(s2, 4.0);
        }},
        {"F7", "Shifted Rastrigin", "Multimodal Separable", -5.12, 5.12, [s7](const std::vector<double>& x) {
            double s = 10.0 * static_cast<double>(x.size());
            for (size_t i = 0; i < x.size(); ++i) {
                double z = x[i] - s7[i];
                s += z * z - 10.0 * std::cos(2.0 * PI_VAL * z);
            }
            return s;
        }},
        {"F8", "Shifted Ackley", "Multimodal Non-Separable", -32.0, 32.0, [s8](const std::vector<double>& x) {
            const double D = static_cast<double>(x.size());
            double s1 = 0.0, s2 = 0.0;
            for (size_t i = 0; i < x.size(); ++i) {
                double z = x[i] - s8[i];
                s1 += z * z;
                s2 += std::cos(2.0 * PI_VAL * z);
            }
            return -20.0 * std::exp(-0.2 * std::sqrt(s1 / D)) - std::exp(s2 / D) + 20.0 + std::exp(1.0);
        }},
        {"F9", "Shifted Griewank", "Multimodal Coupled", -600.0, 600.0, [s9](const std::vector<double>& x) {
            double s = 0.0, p = 1.0;
            for (size_t i = 0; i < x.size(); ++i) {
                double z = x[i] - s9[i];
                s += (z * z) / 4000.0;
                p *= std::cos(z / std::sqrt(static_cast<double>(i + 1)));
            }
            return s - p + 1.0;
        }},
        {"F10", "Shifted Levy", "Multimodal Complex Valley", -10.0, 10.0, [s10](const std::vector<double>& x) {
            auto w = [](double zi) { return 1.0 + (zi - 1.0) / 4.0; };
            double z0 = (x[0] - s10[0]) + 1.0;
            double w0 = w(z0);
            double s = std::pow(std::sin(PI_VAL * w0), 2.0);
            for (size_t i = 0; i + 1 < x.size(); ++i) {
                double zi = (x[i] - s10[i]) + 1.0;
                double wi = w(zi);
                double term = std::pow(wi - 1.0, 2.0) *
                              (1.0 + 10.0 * std::pow(std::sin(PI_VAL * wi + 1.0), 2.0));
                s += term;
            }
            double zEnd = (x.back() - s10.back()) + 1.0;
            double wEnd = w(zEnd);
            s += std::pow(wEnd - 1.0, 2.0) * (1.0 + std::pow(std::sin(2.0 * PI_VAL * wEnd), 2.0));
            return s;
        }}
    };
}

// -------------------- 3 Classic Engineering Design Problems --------------------
struct EngProblem {
    std::string id;
    std::string name;
    std::vector<double> lb;
    std::vector<double> ub;
    std::function<double(const std::vector<double>&)> fn;
};

static std::vector<EngProblem> buildEngineeringProblems() {
    auto penalty = [](const std::vector<double>& g) {
        double p = 0.0;
        for (double gi : g) {
            if (gi > 0.0) p += 1e5 * (gi * gi + gi);
        }
        return p;
    };

    // E1: Tension/Compression Spring Design (x = [d, D, N], min weight)
    EngProblem e1;
    e1.id = "E1"; e1.name = "Spring Design";
    e1.lb = {0.05, 0.25, 2.0};
    e1.ub = {2.00, 1.30, 15.0};
    e1.fn = [penalty](const std::vector<double>& x) {
        double d = x[0], D = x[1], N = x[2];
        double f = (N + 2.0) * D * d * d;
        double g1 = 1.0 - (D * D * D * N) / (71785.0 * std::pow(d, 4.0));
        double g2 = (4.0 * D * D - d * D) / (12566.0 * (D * d * d * d - std::pow(d, 4.0)))
                  + 1.0 / (5108.0 * d * d) - 1.0;
        double g3 = 1.0 - (140.45 * d) / (D * D * N);
        double g4 = (D + d) / 1.5 - 1.0;
        return f + penalty({g1, g2, g3, g4});
    };

    // E2: Welded Beam Design (x = [h, l, t, b], min cost)
    EngProblem e2;
    e2.id = "E2"; e2.name = "Welded Beam";
    e2.lb = {0.1, 0.1, 0.1, 0.1};
    e2.ub = {2.0, 10.0, 10.0, 2.0};
    e2.fn = [penalty](const std::vector<double>& x) {
        double h = x[0], l = x[1], t = x[2], b = x[3];
        double f = 1.10471 * h * h * l + 0.04811 * t * b * (14.0 + l);
        double P = 6000.0, L = 14.0, E = 30e6, G = 12e6;
        double tMax = 13600.0, sMax = 30000.0, dMax = 0.25;
        double tau1 = P / (std::sqrt(2.0) * h * l);
        double M = P * (L + 0.5 * l);
        double R = std::sqrt(0.25 * l * l + std::pow(0.5 * (h + t), 2.0));
        double J = 2.0 * (std::sqrt(2.0) * h * l * (l * l / 12.0 + std::pow(0.5 * (h + t), 2.0)));
        double tau2 = M * R / J;
        double tau = std::sqrt(tau1 * tau1 + 2.0 * tau1 * tau2 * (l / (2.0 * R)) + tau2 * tau2);
        double sigma = (6.0 * P * L) / (b * t * t);
        double delta = (4.0 * P * L * L * L) / (E * t * t * t * b);
        double Pc = (4.013 * E * std::sqrt((t * t * std::pow(b, 6.0)) / 36.0) / (L * L))
                  * (1.0 - (t / (2.0 * L)) * std::sqrt(E / (4.0 * G)));
        double g1 = tau - tMax;
        double g2 = sigma - sMax;
        double g3 = h - b;
        double g4 = 0.10471 * h * h + 0.04811 * t * b * (14.0 + l) - 5.0;
        double g5 = 0.125 - h;
        double g6 = delta - dMax;
        double g7 = P - Pc;
        return f + penalty({g1 / tMax, g2 / sMax, g3, g4, g5, g6 / dMax, g7 / P});
    };

    // E3: Pressure Vessel Design (x = [Ts, Th, R, L], continuous benchmark)
    EngProblem e3;
    e3.id = "E3"; e3.name = "Pressure Vessel";
    e3.lb = {0.0625, 0.0625, 10.0, 10.0};
    e3.ub = {6.1875, 6.1875, 200.0, 200.0};
    e3.fn = [penalty](const std::vector<double>& x) {
        double Ts = x[0], Th = x[1], R = x[2], L = x[3];
        double f = 0.6224 * Ts * R * L + 1.7781 * Th * R * R + 3.1661 * Ts * Ts * L + 19.84 * Ts * Ts * R;
        double g1 = -Ts + 0.0193 * R;
        double g2 = -Th + 0.00954 * R;
        double g3 = -PI_VAL * R * R * L - (4.0 / 3.0) * PI_VAL * R * R * R + 1296000.0;
        double g4 = L - 240.0;
        return f + penalty({g1, g2, g3 / 1296000.0, g4 / 240.0});
    };

    return {e1, e2, e3};
}

// -------------------- Baselines: PSO, DE, GWO --------------------
template <typename ObjectiveFn>
elro::Result runPSO(ObjectiveFn&& objective, const elro::Config& cfg, unsigned int seed,
                    const std::vector<std::vector<double>>& initial) {
    const size_t dim = cfg.lower.size();
    const int n = static_cast<int>(initial.size());
    const int maxEval = cfg.maxEvaluations;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<double> vmax(dim);
    for (size_t d = 0; d < dim; ++d) vmax[d] = 0.20 * (cfg.upper[d] - cfg.lower[d]);
    std::vector<std::vector<double>> x = initial, v(n, std::vector<double>(dim, 0.0)), pbest = initial;
    std::vector<double> pfit(n, std::numeric_limits<double>::infinity());
    elro::Result res; res.algorithm = "PSO"; res.bestX = x[0];
    res.history.assign(maxEval, std::numeric_limits<double>::infinity());
    auto evalRec = [&](const std::vector<double>& z) -> double {
        double f = objective(z); if (!std::isfinite(f)) f = 1e20;
        if (f < res.bestFit) { res.bestFit = f; res.bestX = z; }
        res.history[res.evaluations++] = res.bestFit; return f;
    };
    for (int i = 0; i < n && res.evaluations < maxEval; ++i) pfit[i] = evalRec(x[i]);
    const int maxIter = std::max(1, (maxEval - n + n - 1) / n);
    int iter = 0;
    while (res.evaluations < maxEval) {
        iter++; double w = 0.90 - 0.50 * std::min(1.0, static_cast<double>(iter) / maxIter);
        for (int i = 0; i < n && res.evaluations < maxEval; ++i) {
            for (size_t d = 0; d < dim; ++d) {
                double vel = w * v[i][d] + 2.0 * u01(rng) * (pbest[i][d] - x[i][d]) + 2.0 * u01(rng) * (res.bestX[d] - x[i][d]);
                vel = std::clamp(vel, -vmax[d], vmax[d]);
                double prop = x[i][d] + vel;
                if (prop < cfg.lower[d]) { prop = cfg.lower[d] + (cfg.lower[d] - prop); vel *= -0.5; }
                else if (prop > cfg.upper[d]) { prop = cfg.upper[d] - (prop - cfg.upper[d]); vel *= -0.5; }
                x[i][d] = std::clamp(prop, cfg.lower[d], cfg.upper[d]); v[i][d] = vel;
            }
            double fit = evalRec(x[i]);
            if (fit < pfit[i]) { pfit[i] = fit; pbest[i] = x[i]; }
        }
    }
    return res;
}

template <typename ObjectiveFn>
elro::Result runDE(ObjectiveFn&& objective, const elro::Config& cfg, unsigned int seed,
                   const std::vector<std::vector<double>>& initial) {
    const size_t dim = cfg.lower.size();
    const int n = static_cast<int>(initial.size());
    const int maxEval = cfg.maxEvaluations;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_int_distribution<int> iDim(0, static_cast<int>(dim) - 1), iPop(0, n - 1);
    std::vector<std::vector<double>> x = initial;
    std::vector<double> fit(n, std::numeric_limits<double>::infinity());
    elro::Result res; res.algorithm = "DE"; res.bestX = x[0];
    res.history.assign(maxEval, std::numeric_limits<double>::infinity());
    auto evalRec = [&](const std::vector<double>& z) -> double {
        double f = objective(z); if (!std::isfinite(f)) f = 1e20;
        if (f < res.bestFit) { res.bestFit = f; res.bestX = z; }
        res.history[res.evaluations++] = res.bestFit; return f;
    };
    for (int i = 0; i < n && res.evaluations < maxEval; ++i) fit[i] = evalRec(x[i]);
    while (res.evaluations < maxEval) {
        for (int i = 0; i < n && res.evaluations < maxEval; ++i) {
            int r1, r2, r3;
            do { r1 = iPop(rng); } while (r1 == i);
            do { r2 = iPop(rng); } while (r2 == i || r2 == r1);
            do { r3 = iPop(rng); } while (r3 == i || r3 == r1 || r3 == r2);
            int jrand = iDim(rng);
            std::vector<double> u = x[i];
            for (size_t d = 0; d < dim; ++d) {
                if (u01(rng) < 0.90 || static_cast<int>(d) == jrand)
                    u[d] = std::clamp(x[r1][d] + 0.50 * (x[r2][d] - x[r3][d]), cfg.lower[d], cfg.upper[d]);
            }
            double fT = evalRec(u);
            if (fT <= fit[i]) { x[i] = u; fit[i] = fT; }
        }
    }
    return res;
}

template <typename ObjectiveFn>
elro::Result runGWO(ObjectiveFn&& objective, const elro::Config& cfg, unsigned int seed,
                    const std::vector<std::vector<double>>& initial) {
    const size_t dim = cfg.lower.size();
    const int n = static_cast<int>(initial.size());
    const int maxEval = cfg.maxEvaluations;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::vector<std::vector<double>> x = initial;
    std::vector<double> fit(n, std::numeric_limits<double>::infinity());
    elro::Result res; res.algorithm = "GWO"; res.bestX = x[0];
    res.history.assign(maxEval, std::numeric_limits<double>::infinity());
    auto evalRec = [&](const std::vector<double>& z) -> double {
        double f = objective(z); if (!std::isfinite(f)) f = 1e20;
        if (f < res.bestFit) { res.bestFit = f; res.bestX = z; }
        res.history[res.evaluations++] = res.bestFit; return f;
    };
    for (int i = 0; i < n && res.evaluations < maxEval; ++i) fit[i] = evalRec(x[i]);
    const int maxIter = std::max(1, (maxEval - n + n - 1) / n);
    int iter = 0;
    while (res.evaluations < maxEval) {
        iter++;
        std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
        std::partial_sort(ord.begin(), ord.begin() + std::min(3, n), ord.end(), [&](int a, int b) { return fit[a] < fit[b]; });
        const auto& a1 = x[ord[0]]; const auto& b1 = x[ord[std::min(1, n - 1)]]; const auto& d1 = x[ord[std::min(2, n - 1)]];
        double a = 2.0 * (1.0 - std::min(1.0, static_cast<double>(iter) / maxIter));
        for (int i = 0; i < n && res.evaluations < maxEval; ++i) {
            std::vector<double> nx(dim);
            for (size_t d = 0; d < dim; ++d) {
                double X1 = a1[d] - (2.0 * a * u01(rng) - a) * std::abs(2.0 * u01(rng) * a1[d] - x[i][d]);
                double X2 = b1[d] - (2.0 * a * u01(rng) - a) * std::abs(2.0 * u01(rng) * b1[d] - x[i][d]);
                double X3 = d1[d] - (2.0 * a * u01(rng) - a) * std::abs(2.0 * u01(rng) * d1[d] - x[i][d]);
                nx[d] = std::clamp((X1 + X2 + X3) / 3.0, cfg.lower[d], cfg.upper[d]);
            }
            x[i] = nx; fit[i] = evalRec(x[i]);
        }
    }
    return res;
}

static std::vector<std::vector<double>> genPairedInit(int pop, const std::vector<double>& lb, const std::vector<double>& ub, unsigned int seed) {
    std::mt19937_64 rng(seed);
    std::vector<std::vector<double>> init(pop, std::vector<double>(lb.size()));
    for (int i = 0; i < pop; ++i)
        for (size_t d = 0; d < lb.size(); ++d) {
            std::uniform_real_distribution<double> dist(lb[d], ub[d]);
            init[i][d] = dist(rng);
        }
    return init;
}

int main() {
    const int nRuns = 30;
    const std::vector<std::pair<int, int>> suites = {{10, 2000}, {30, 6000}};

    std::ofstream rawOut("benchmark_raw.csv");
    rawOut << "Dim,MaxFE,FuncID,FuncName,Category,Run,Algorithm,BestFit\n";
    std::ofstream convOut("benchmark_conv_d10.csv");
    convOut << "FuncID,Eval,PSO_Med,DE_Med,GWO_Med,ELRO_Med\n";
    std::ofstream conv30Out("benchmark_conv_d30.csv");
    conv30Out << "FuncID,Eval,PSO_Med,DE_Med,GWO_Med,ELRO_Med\n";

    for (auto [dim, maxFE] : suites) {
        auto funcs = buildShiftedBenchmarks(dim);
        const int pop = (dim == 10) ? 25 : 30;
        for (const auto& bf : funcs) {
            elro::Config cfg;
            cfg.lower.assign(dim, bf.lb); cfg.upper.assign(dim, bf.ub);
            cfg.populationSize = pop; cfg.maxEvaluations = maxFE;
            std::vector<std::vector<double>> hPSO(maxFE), hDE(maxFE), hGWO(maxFE), hELRO(maxFE);

            for (int run = 1; run <= nRuns; ++run) {
                auto init = genPairedInit(pop, cfg.lower, cfg.upper, 1000 * dim + run);
                auto rPSO  = runPSO(bf.fn, cfg, 10000 + run, init);
                auto rDE   = runDE(bf.fn, cfg, 20000 + run, init);
                auto rGWO  = runGWO(bf.fn, cfg, 30000 + run, init);
                auto rELRO = elro::optimize(bf.fn, cfg, 40000 + run, init);

                rawOut << dim << "," << maxFE << "," << bf.id << "," << bf.name << "," << bf.category << "," << run << ",PSO,"  << std::setprecision(12) << rPSO.bestFit  << "\n"
                       << dim << "," << maxFE << "," << bf.id << "," << bf.name << "," << bf.category << "," << run << ",DE,"   << std::setprecision(12) << rDE.bestFit   << "\n"
                       << dim << "," << maxFE << "," << bf.id << "," << bf.name << "," << bf.category << "," << run << ",GWO,"  << std::setprecision(12) << rGWO.bestFit  << "\n"
                       << dim << "," << maxFE << "," << bf.id << "," << bf.name << "," << bf.category << "," << run << ",ELRO," << std::setprecision(12) << rELRO.bestFit << "\n";

                for (int e = 0; e < maxFE; ++e) {
                    hPSO[e].push_back(rPSO.history[e]); hDE[e].push_back(rDE.history[e]);
                    hGWO[e].push_back(rGWO.history[e]); hELRO[e].push_back(rELRO.history[e]);
                }
            }
            auto med = [](std::vector<double> v) {
                std::sort(v.begin(), v.end());
                return 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
            };
            std::ofstream& outRef = (dim == 10) ? convOut : conv30Out;
            const int stride = (dim == 10) ? 20 : 50;
            for (int e = 0; e < maxFE; e += stride) {
                outRef << bf.id << "," << (e + 1) << "," << std::setprecision(10)
                       << med(hPSO[e]) << "," << med(hDE[e]) << "," << med(hGWO[e]) << "," << med(hELRO[e]) << "\n";
            }
            outRef << bf.id << "," << maxFE << "," << std::setprecision(10)
                   << med(hPSO[maxFE - 1]) << "," << med(hDE[maxFE - 1]) << "," << med(hGWO[maxFE - 1]) << "," << med(hELRO[maxFE - 1]) << "\n";
        }
    }

    // Suite B: Engineering benchmarks
    std::ofstream engOut("engineering_raw.csv");
    engOut << "ProbID,ProbName,Run,Algorithm,BestFit\n";
    for (const auto& ep : buildEngineeringProblems()) {
        elro::Config cfg;
        cfg.lower = ep.lb; cfg.upper = ep.ub;
        cfg.populationSize = 25; cfg.maxEvaluations = 2000;
        for (int run = 1; run <= nRuns; ++run) {
            auto init = genPairedInit(25, cfg.lower, cfg.upper, 5000 + run);
            auto rPSO  = runPSO(ep.fn, cfg, 10000 + run, init);
            auto rDE   = runDE(ep.fn, cfg, 20000 + run, init);
            auto rGWO  = runGWO(ep.fn, cfg, 30000 + run, init);
            auto rELRO = elro::optimize(ep.fn, cfg, 40000 + run, init);
            engOut << ep.id << "," << ep.name << "," << run << ",PSO,"  << std::setprecision(12) << rPSO.bestFit  << "\n"
                   << ep.id << "," << ep.name << "," << run << ",DE,"   << std::setprecision(12) << rDE.bestFit   << "\n"
                   << ep.id << "," << ep.name << "," << run << ",GWO,"  << std::setprecision(12) << rGWO.bestFit  << "\n"
                   << ep.id << "," << ep.name << "," << run << ",ELRO," << std::setprecision(12) << rELRO.bestFit << "\n";
        }
    }

    // Suite C: Ablation on Shifted D=10
    std::ofstream ablOut("ablation_d10.csv");
    ablOut << "FuncID,FuncName,Run,Variant,BestFit\n";
    for (const auto& bf : buildShiftedBenchmarks(10)) {
        elro::Config baseCfg;
        baseCfg.lower.assign(10, bf.lb); baseCfg.upper.assign(10, bf.ub);
        baseCfg.populationSize = 25; baseCfg.maxEvaluations = 2000;
        for (int run = 1; run <= nRuns; ++run) {
            auto init = genPairedInit(25, baseCfg.lower, baseCfg.upper, 10000 + run);
            auto rFull = elro::optimize(bf.fn, baseCfg, 40000 + run, init);
            auto c1 = baseCfg; c1.refineFraction = 0.0;        auto rNoHJ   = elro::optimize(bf.fn, c1, 40000 + run, init);
            auto c2 = baseCfg; c2.enableElasticRebound = false; auto rNoEsc  = elro::optimize(bf.fn, c2, 40000 + run, init);
            auto c3 = baseCfg; c3.enableDampedContraction = false; auto rNoPol = elro::optimize(bf.fn, c3, 40000 + run, init);
            auto c4 = baseCfg; c4.enablePairedProbes = false;  auto rNoPair = elro::optimize(bf.fn, c4, 40000 + run, init);

            ablOut << bf.id << "," << bf.name << "," << run << ",Full_ELRO,"         << std::setprecision(12) << rFull.bestFit   << "\n"
                   << bf.id << "," << bf.name << "," << run << ",No_HookeJeeves,"    << std::setprecision(12) << rNoHJ.bestFit   << "\n"
                   << bf.id << "," << bf.name << "," << run << ",No_ElasticRebound,"  << std::setprecision(12) << rNoEsc.bestFit  << "\n"
                   << bf.id << "," << bf.name << "," << run << ",No_DampedContraction,"<< std::setprecision(12) << rNoPol.bestFit  << "\n"
                   << bf.id << "," << bf.name << "," << run << ",No_PairedProbes,"  << std::setprecision(12) << rNoPair.bestFit << "\n";
        }
    }

    std::cout << "Shifted CEC-style + Engineering + Ablation benchmarks finished cleanly.\n";
    return 0;
}
