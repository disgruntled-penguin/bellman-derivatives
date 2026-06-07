#pragma once
//arbitrage removal iterative executable strategy

//checks a sorted call option chain for static noarbitrage violations across
//a nonuniform strike grid K0 < K1 < ... < Kn1 and optionally repairs
//the midprice curve to produce a valid monotone convex call price surface

//noarbitrage conditions enforced mid prices continuous dividend yield q
//1 nonneg C(K) >= 0
//2 lower bound C(K) >= max(F*exp(-rT) - K*exp(-rT), 0) where F = S*exp((r-q)T)
//3  upper bound C(K) <= S*exp(-qT)
//4 vertical spread C(Ki) >= C(Ki+1) monotone decreasing
//5 butterfly C(Ki+1) <= lam*C(Ki) + (1-lam)*C(Ki+2) lam=(K3-K2)/(K3-K1) convex

#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <sstream>

//data types

struct OptionQuote {
    double K;    //strike
    double bid;  //bid price (≥ 0)
    double ask;  //ask price (≥ bid)
    double mid() const noexcept { return 0.5 * (bid + ask); }
};

struct ArbitrageViolation {
    enum class Kind { NonNegative, LowerBound, UpperBound, Vertical, Butterfly };
    Kind        kind;
    int         index;    //primary quote index involved
    std::string detail;
};

static inline std::string to_string(ArbitrageViolation::Kind k) {
    switch (k) {
        case ArbitrageViolation::Kind::NonNegative: return "non-negative";
        case ArbitrageViolation::Kind::LowerBound:  return "lower-bound";
        case ArbitrageViolation::Kind::UpperBound:  return "upper-bound";
        case ArbitrageViolation::Kind::Vertical:    return "vertical-spread";
        case ArbitrageViolation::Kind::Butterfly:   return "butterfly";
    }
    return "unknown";
}

//arbitrage checker
//returns list of violated conditions empty means no static arbitrage found
//quotes must be sorted by strike in ascending order
inline std::vector<ArbitrageViolation> check_static_arbitrage(
    const std::vector<OptionQuote>& quotes,
    double S, double r, double q, double T)
{
    std::vector<ArbitrageViolation> violations;
    if (quotes.size() < 2) return violations;

    const double df  = std::exp(-r * T);
    const double fwd = S * std::exp((r - q) * T);
    const double ub  = S * std::exp(-q * T);

    auto fmt = [](double v) {
        std::ostringstream os;
        os << std::fixed;
        os.precision(4);
        os << v;
        return os.str();
    };

    //i nonneg ii lower bound iii upper bound per quote
    for (int i = 0; i < (int)quotes.size(); ++i) {
        double C = quotes[i].mid();
        double K = quotes[i].K;
        double lb = std::max(df * (fwd - K), 0.0);

        if (C < 0)
            violations.push_back({ArbitrageViolation::Kind::NonNegative, i,
                "C=" + fmt(C) + " < 0"});
        if (C < lb - 1e-10)
            violations.push_back({ArbitrageViolation::Kind::LowerBound, i,
                "C=" + fmt(C) + " < lb=" + fmt(lb) + " at K=" + fmt(K)});
        if (C > ub + 1e-10)
            violations.push_back({ArbitrageViolation::Kind::UpperBound, i,
                "C=" + fmt(C) + " > ub=" + fmt(ub) + " at K=" + fmt(K)});
    }

    //iv vertical spread C must be monotone decreasing in K
    for (int i = 0; i + 1 < (int)quotes.size(); ++i) {
        double Ci  = quotes[i].mid();
        double Ci1 = quotes[i + 1].mid();
        if (Ci < Ci1 - 1e-10)
            violations.push_back({ArbitrageViolation::Kind::Vertical, i,
                "C(K=" + fmt(quotes[i].K) + ")=" + fmt(Ci) +
                " < C(K=" + fmt(quotes[i+1].K) + ")=" + fmt(Ci1)});
    }

    //v butterfly spread C must be convex in K
    for (int i = 0; i + 2 < (int)quotes.size(); ++i) {
        double K1 = quotes[i].K,   C1 = quotes[i].mid();
        double K2 = quotes[i+1].K, C2 = quotes[i+1].mid();
        double K3 = quotes[i+2].K, C3 = quotes[i+2].mid();
        double lambda = (K3 - K2) / (K3 - K1);
        double convex_lb = lambda * C1 + (1.0 - lambda) * C3;
        if (C2 > convex_lb + 1e-10)
            violations.push_back({ArbitrageViolation::Kind::Butterfly, i + 1,
                "C(K=" + fmt(K2) + ")=" + fmt(C2) +
                " > convex_lb=" + fmt(convex_lb)});
    }

    return violations;
}

//convex repair
//projects midprice vector onto the convex monotone decreasing cone using two passes
//1 pool adjacent violators PAV for monotone decreasing
//2 upper convex hull tighten for convexity in K
//returns repaired prices input quotes unchanged
inline std::vector<double> repair_convexity(const std::vector<OptionQuote>& quotes) {
    int n = (int)quotes.size();
    std::vector<double> C(n);
    for (int i = 0; i < n; ++i) C[i] = quotes[i].mid();

    //pass 1 PAV enforce C[i] >= C[i+1] monotone nonincreasing
    //merge adjacent blocks that violate ordering by averaging
    struct Block { double sum; int count; };
    std::vector<Block> blocks;
    for (int i = 0; i < n; ++i) {
        blocks.push_back({C[i], 1});
        while (blocks.size() >= 2) {
            auto& b1 = blocks[blocks.size() - 2];
            auto& b2 = blocks[blocks.size() - 1];
            if (b1.sum / b1.count < b2.sum / b2.count) {
                b1.sum += b2.sum;
                b1.count += b2.count;
                blocks.pop_back();
            } else break;
        }
    }
    int idx = 0;
    for (auto& b : blocks)
        for (int k = 0; k < b.count; ++k)
            C[idx++] = b.sum / b.count;

    //pass 2 convex hull tighten enforce butterfly convexity in K
    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 1; i + 1 < n; ++i) {
            double K1 = quotes[i-1].K, K2 = quotes[i].K, K3 = quotes[i+1].K;
            double lambda = (K3 - K2) / (K3 - K1);
            double lb = lambda * C[i-1] + (1.0 - lambda) * C[i+1];
            if (C[i] > lb + 1e-10) { C[i] = lb; changed = true; }
        }
    }
    return C;
}
