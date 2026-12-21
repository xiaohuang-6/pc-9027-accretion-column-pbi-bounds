#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

struct Metrics {
    double meanL, fracRmsL, fracRmsLWelford;
    double meanH, fracRmsH;
    double meanE, fracRmsE;
    double hEnd, LEnd;
};

static Metrics run_column(double rate, double B, int b, double dt, double T,
                          bool consistent_ou, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal;
    double E = 1.0, h = 1.0, u = 0.0, z = 0.0, m = 1.0;
    const int64_t n = std::llround(T / dt);
    const double tau_z = -0.001 / std::log(0.99);
    const double rho = consistent_ou ? std::exp(-dt / tau_z) : 0.99;
    const double sig = std::sqrt(1.0 - rho * rho);
    double sL = 0.0, sL2 = 0.0, sH = 0.0, sH2 = 0.0, sE = 0.0, sE2 = 0.0;
    double w_mean = 0.0, w_m2 = 0.0;
    double Lx = 0.0;
    int64_t cnt = 0;
    for (int64_t t = 0; t < n; ++t) {
        z = rho * z + sig * normal(rng);
        const double mult = b ? std::exp(0.6 * z - 0.18) : 1.0;
        const double tau = m / h / (1.0 + B * B) * mult;
        Lx = E / (0.15 + tau);
        const double settle = m / (0.5 + h);
        const double p = E / (3.0 * h);
        u += dt * ((p - 0.2 * rate - 0.1 * m) / m - 2.0 * u);
        u = std::max(u, (0.05 - h) / dt);
        h += dt * u;
        E += dt * (rate - Lx - p * u - 0.1 * E * settle / m);
        m += dt * (rate - settle);
        if (t >= n / 2) {
            ++cnt;
            sL += Lx; sL2 += Lx * Lx;
            sH += h;  sH2 += h * h;
            sE += E;  sE2 += E * E;
            const double d = Lx - w_mean;
            w_mean += d / static_cast<double>(cnt);
            w_m2 += d * (Lx - w_mean);
        }
    }
    const double inv = 1.0 / static_cast<double>(cnt);
    const double mL = sL * inv, mH = sH * inv, mE = sE * inv;
    const double rmsL_naive = std::sqrt(std::max(0.0, sL2 * static_cast<double>(cnt) / (sL * sL) - 1.0));
    const double rmsL_welf = std::sqrt(std::max(0.0, w_m2 * inv)) / w_mean;
    const double rmsH = std::sqrt(std::max(0.0, sH2 * inv / (mH * mH) - 1.0));
    const double rmsE = std::sqrt(std::max(0.0, sE2 * inv / (mE * mE) - 1.0));
    return {mL, rmsL_naive, rmsL_welf, mH, rmsH, mE, rmsE, h, Lx};
}

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "ablations_data.json";
    std::ofstream f(out_path);
    if (!f) return 2;
    f << std::setprecision(12);
    f << "{\n";
    f << "  \"description\": \"Deterministic local CPU follow-up ablations of solve.cpp column()\",\n";

    // Ablation A: transient decay (b=0, B=0.2, dt=0.001, T in {100, 400, 800})
    f << "  \"ablation_A_transient\": [\n";
    bool first = true;
    for (double rate : {1.0, 3.0, 5.0, 7.0}) {
        for (double T : {100.0, 400.0, 800.0}) {
            const Metrics res = run_column(rate, 0.2, 0, 0.001, T, false, 1ULL);
            f << (first ? "" : ",\n")
              << "    {\"rate\": " << rate << ", \"B\": 0.2, \"T\": " << T
              << ", \"dt\": 0.001, \"meanL\": " << res.meanL
              << ", \"fracRmsL_naive\": " << res.fracRmsL
              << ", \"fracRmsL_welford\": " << res.fracRmsLWelford
              << ", \"hEnd\": " << res.hEnd << ", \"LEnd\": " << res.LEnd << "}";
            first = false;
        }
    }
    f << "\n  ],\n";

    // Ablation A2: deterministic forward-Euler dt convergence (b=0, rate=7, B=0.2, T=100)
    f << "  \"ablation_A2_euler_dt\": [\n";
    first = true;
    for (double dt : {0.004, 0.002, 0.001, 0.0005, 0.00025}) {
        const Metrics res = run_column(7.0, 0.2, 0, dt, 100.0, false, 1ULL);
        f << (first ? "" : ",\n")
          << "    {\"rate\": 7, \"B\": 0.2, \"T\": 100, \"dt\": " << dt
          << ", \"meanL\": " << res.meanL
          << ", \"fracRmsL_welford\": " << res.fracRmsLWelford
          << ", \"hEnd\": " << res.hEnd << "}";
        first = false;
    }
    f << "\n  ],\n";

    // Ablation B: fixed rho=0.99 vs consistent OU (b=1, rate=7, B=0.2, T=200, 8 seeds)
    f << "  \"ablation_B_ar1_scaling\": [\n";
    first = true;
    const int nseeds = 8;
    for (int mode = 0; mode < 2; ++mode) {
        const bool consistent = (mode == 1);
        for (double dt : {0.004, 0.002, 0.001, 0.0005, 0.00025, 0.000125}) {
            double mL = 0.0, rL = 0.0, mH = 0.0, rH = 0.0, mE = 0.0, rE = 0.0;
            for (int s = 0; s < nseeds; ++s) {
                const Metrics res = run_column(7.0, 0.2, 1, dt, 200.0, consistent, 1000ULL + s);
                mL += res.meanL; rL += res.fracRmsLWelford;
                mH += res.meanH; rH += res.fracRmsH;
                mE += res.meanE; rE += res.fracRmsE;
            }
            const double inv = 1.0 / nseeds;
            f << (first ? "" : ",\n")
              << "    {\"mode\": \"" << (consistent ? "consistent_ou" : "fixed_rho_0.99")
              << "\", \"dt\": " << dt << ", \"T\": 200, \"n_seeds\": " << nseeds
              << ", \"meanL\": " << mL * inv << ", \"rmsL\": " << rL * inv
              << ", \"meanH\": " << mH * inv << ", \"rmsH\": " << rH * inv
              << ", \"meanE\": " << mE * inv << ", \"rmsE\": " << rE * inv << "}";
            first = false;
        }
    }
    f << "\n  ]\n}\n";
    f.close();
    return f ? 0 : 1;
}
