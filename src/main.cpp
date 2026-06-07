#include <cmath>
#include <iostream>
#include <iomanip>
#include <string>
#include <type_traits>
#include "market_data.hpp"
#include "payoff.hpp"
#include "lattice.hpp"
#include "solver.hpp"
#include "aries.hpp"
#include "fx_graph.hpp"

//BSM closed form reference

namespace bsm {
    static double N(double x) noexcept { return 0.5 * std::erfc(-x * M_SQRT1_2); }

    double call(const MarketData& md) noexcept {
        double sq = std::sqrt(md.T);
        double d1 = (std::log(md.S / md.K) +
                     (md.r - md.q + 0.5 * md.sigma * md.sigma) * md.T) / (md.sigma * sq);
        double d2 = d1 - md.sigma * sq;
        return md.S * std::exp(-md.q * md.T) * N(d1) - md.K * std::exp(-md.r * md.T) * N(d2);
    }

    double put(const MarketData& md) noexcept {
        double sq = std::sqrt(md.T);
        double d1 = (std::log(md.S / md.K) +
                     (md.r - md.q + 0.5 * md.sigma * md.sigma) * md.T) / (md.sigma * sq);
        double d2 = d1 - md.sigma * sq;
        return md.K * std::exp(-md.r * md.T) * N(-d2) - md.S * std::exp(-md.q * md.T) * N(-d1);
    }
}

static const std::string HDR(50, '=');

//convergence table
template<typename Lattice, Payoff P>
void convergence_table(const MarketData& base, const P& payoff,
                       ExerciseStyle style, const std::string& label, double ref)
{
    std::cout << "\n  " << label << "  (ref = "
              << std::fixed << std::setprecision(6) << ref << ")\n";
    std::cout << "  " << std::setw(6)  << "N"
              << std::setw(12) << "Price"
              << std::setw(12) << "Error" << "\n"
              << "  " << std::string(30, '-') << "\n";

    for (int N : {10, 50, 100, 200, 500, 1000}) {
        MarketData md = base;
        md.N = N;
        if constexpr (std::is_same_v<Lattice, LeisenReimer>)
            if (md.N % 2 == 0) md.N = N + 1;

        Lattice lat(md);
        auto res = solve(lat, payoff, style);
        std::cout << "  " << std::setw(6)  << md.N
                  << std::setw(12) << std::setprecision(6) << res.price
                  << std::setw(12) << (res.price - ref) << "\n";
    }
}

int main() {
    //base market parameters

    MarketData md;
    md.S     = 100.0;
    md.K     = 100.0;
    md.r     = 0.05;
    md.sigma = 0.20;
    md.T     = 1.0;
    md.q     = 0.0;
    md.N     = 1;   //placeholder: overwritten per test

    double bsm_call = bsm::call(md);
    double bsm_put  = bsm::put(md);

    //Lattice convergence
    std::cout << HDR << "\n  BSM reference (S=100 K=100 r=5% σ=20% T=1y)\n" << HDR << "\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "  European Call : " << bsm_call << "\n";
    std::cout << "  European Put  : " << bsm_put  << "\n";

    std::cout << "\n" << HDR << "\n  European Call — lattice convergence\n" << HDR << "\n";
    convergence_table<CRR>          (md, Call{}, ExerciseStyle::European, "CRR",           bsm_call);
    convergence_table<Tian>         (md, Call{}, ExerciseStyle::European, "Tian",          bsm_call);
    convergence_table<LeisenReimer> (md, Call{}, ExerciseStyle::European, "Leisen-Reimer", bsm_call);
    convergence_table<BoyleTrinomial>(md, Call{}, ExerciseStyle::European, "Boyle Trinomial", bsm_call);

    std::cout << "\n" << HDR << "\n  American Put — N=500/501 across models\n" << HDR << "\n";
    std::cout << "  (European BSM put = " << bsm_put << ")\n";
    for (auto& [name, N] : std::vector<std::pair<std::string,int>>{
            {"CRR  N=500", 500}, {"Tian N=500", 500}, {"LR   N=501", 501}, {"Boyle N=500", 500}}) {
        MarketData m = md; m.N = N;
        double price = 0;
        if      (name[0] == 'C') { CRR            lat(m); price = solve(lat, Put{}, ExerciseStyle::American).price; }
        else if (name[0] == 'T') { Tian           lat(m); price = solve(lat, Put{}, ExerciseStyle::American).price; }
        else if (name[0] == 'L') { LeisenReimer   lat(m); price = solve(lat, Put{}, ExerciseStyle::American).price; }
        else                     { BoyleTrinomial lat(m); price = solve(lat, Put{}, ExerciseStyle::American).price; }
        std::cout << "  " << name << " : " << price
                  << "  (EEP = " << price - bsm_put << ")\n";
    }

    //ARIES Static Arbitrage Filter
    std::cout << "\n" << HDR << "\n  ARIES — Static Arbitrage Filter (Milestone 1.2)\n" << HDR << "\n";

    //Build a clean call chain using BSM prices
    std::vector<double> strikes = {80, 90, 100, 110, 120};
    std::vector<OptionQuote> quotes;
    for (double K : strikes) {
        MarketData m = md; m.K = K;
        double fair = bsm::call(m);
        double spread = fair * 0.02;  //2% bid-ask
        quotes.push_back({K, fair - spread, fair + spread});
    }

    std::cout << "\n  Clean chain (BSM mids):\n";
    std::cout << "  " << std::setw(8) << "K"
              << std::setw(10) << "Bid"
              << std::setw(10) << "Ask"
              << std::setw(10) << "Mid" << "\n";
    for (auto& q : quotes)
        std::cout << "  " << std::setw(8) << q.K
                  << std::setw(10) << std::setprecision(4) << q.bid
                  << std::setw(10) << q.ask
                  << std::setw(10) << q.mid() << "\n";

    auto v1 = check_static_arbitrage(quotes, md.S, md.r, md.q, md.T);
    std::cout << "  Violations: " << v1.size() << " (expected 0)\n";

    //inject two violations flip K=90 and K=100 vertical and bump K=100 high butterfly
    std::vector<OptionQuote> bad_quotes = quotes;
    bad_quotes[1].bid = bad_quotes[1].ask = bad_quotes[2].mid() + 1.0;  //C90 < C100+1 vertical
    bad_quotes[2].bid = bad_quotes[2].ask = bad_quotes[1].mid() + 2.0;  //butterfly violation at K=100

    std::cout << "\n  Contaminated chain (injected violations):\n";
    for (auto& q : bad_quotes)
        std::cout << "  " << std::setw(8) << q.K
                  << std::setw(10) << std::setprecision(4) << q.mid() << "\n";

    auto v2 = check_static_arbitrage(bad_quotes, md.S, md.r, md.q, md.T);
    std::cout << "  Violations found: " << v2.size() << "\n";
    for (auto& v : v2)
        std::cout << "    [" << to_string(v.kind) << " @idx=" << v.index << "] " << v.detail << "\n";

    //Repair
    auto repaired = repair_convexity(bad_quotes);
    std::cout << "\n  Repaired mids: ";
    for (double c : repaired) std::cout << std::setprecision(4) << c << "  ";
    std::cout << "\n";

    //Re-check after repair
    std::vector<OptionQuote> repaired_quotes = bad_quotes;
    for (int i = 0; i < (int)repaired.size(); ++i)
        repaired_quotes[i].bid = repaired_quotes[i].ask = repaired[i];
    auto v3 = check_static_arbitrage(repaired_quotes, md.S, md.r, md.q, md.T);
    std::cout << "  Post-repair violations: " << v3.size()
              << " (lower-bound violations require full LP — PAV+convex repair only)\n";

    //FX Graph Cycle Arbitrage Bellman Ford
    std::cout << "\n" << HDR << "\n  FX Graph — Bellman-Ford Cycle Detector (Milestone 1.3)\n" << HDR << "\n";

    //4 currencies USD0 EUR1 GBP2 JPY3
    //introduce a triangular arbitrage USD EUR GBP USD
    //fair rates EURUSD=1.08 GBPUSD=1.27 GBPEUR=1.177
    //arbitrage bump GBPEUR slightly above fair so USD EUR GBP USD > 1

    std::vector<FxEdge> edges = {
        {0, 1, 1.0 / 1.08},    //USD EUR = 0.9259
        {1, 0, 1.08},          //EUR USD = 1.08
        {0, 2, 1.0 / 1.27},    //USD GBP = 0.7874
        {2, 0, 1.27},          //GBP USD = 1.27
        {1, 2, 1.0 / 1.190},   //EUR GBP = 0.8403 fair approx 1/1.177=0.8496 quoted tighter
        {2, 1, 1.205},         //GBP EUR = 1.205 bumped above fair 1.177 arb exists
        {0, 3, 149.0},         //USD JPY
        {3, 0, 1.0 / 149.0},   //JPY USD
    };

    std::cout << "\n  Rates table:\n";
    std::vector<std::string> ccy = {"USD", "EUR", "GBP", "JPY"};
    for (auto& e : edges)
        std::cout << "  " << ccy[e.from] << "→" << ccy[e.to]
                  << " : " << std::setprecision(6) << e.rate << "\n";

    auto arb = detect_fx_arbitrage(4, edges);
    if (arb) {
        std::cout << "\n  Arbitrage cycle detected!\n  Path: ";
        for (int i = 0; i < (int)arb->path.size(); ++i) {
            if (i) std::cout << " → ";
            std::cout << ccy[arb->path[i]];
        }
        std::cout << "\n  Log-profit : " << std::setprecision(6) << arb->profit << "\n";
        std::cout << "  Gross return: " << arb->gross
                  << "  (profit = " << (arb->gross - 1.0)*100 << "%)\n";
    } else {
        std::cout << "  No arbitrage detected.\n";
    }

    //Verify no false positive: derive cross rate GBP/EUR = GBPUSD / EURUSD exactly.
    //1.27/1.08 ensures the triangle USD→EUR→GBP→USD has product exactly 1.
    std::vector<FxEdge> clean = {
        {0, 1, 1.0/1.08},  {1, 0, 1.08},
        {0, 2, 1.0/1.27},  {2, 0, 1.27},
        {1, 2, 1.08/1.27}, {2, 1, 1.27/1.08},  //exact cross rate
    };
    auto arb2 = detect_fx_arbitrage(3, clean);
    std::cout << "\n  Exactly consistent cross rates — arbitrage detected: "
              << (arb2 ? "YES (unexpected!)" : "NO (correct)") << "\n";

    return 0;
}
