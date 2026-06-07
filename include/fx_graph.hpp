#pragma once
//directed graph cycle pathfinder

//models the FX trading book as a directed weighted graph
//nodes are currencies indexed 0 to n1
//edges are from to rate where 1 unit of from buys rate units of to
//weight is neglog(rate)

//a negative weight cycle means a sequence of conversions whose
//product of exchange rates exceeds 1.0 a riskfree profit opportunity

//detection Bellman Ford with N+1 relaxation passes
//after N passes shortest paths are found if no negative cycle
//if a relaxation still fires on pass N+1 a negative cycle exists
//we then trace back through predecessors to extract the cycle path

//logsum avoids floatingpoint rounding w products
//profit = sum log(rate_i) along cycle > 0 means arbitrage exists

#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <optional>

//data types

struct FxEdge {
    int    from;   //source currency index
    int    to;     //destination currency index
    double rate;   //mid exchange rate (1 unit of 'from' -> 'rate' units of 'to')
};

struct ArbitrageCycle {
    std::vector<int> path;   //currency indices forming the directed cycle
    double           profit; //Σ log(rate) along the cycle (> 0 ⟹ arbitrage)
    double           gross;  //exp(profit) — gross return on 1 unit starting capital
};

//bellman ford detector
//returns first arbitrage cycle found or nullopt if none
//n is number of currency nodes 0idxd
//edges are directed FX quotes

inline std::optional<ArbitrageCycle> detect_fx_arbitrage(
    int n,
    const std::vector<FxEdge>& edges)
{
    if (n <= 1 || edges.empty()) return std::nullopt;

    //init with zero dist so we detect cycles reachable from any node
    std::vector<double> dist(n, 0.0);
    std::vector<int>    pred(n, -1);

    int last_updated = -1;

    //N relaxation passes N1 suffices for SSSP the Nth detects negative cycles
    for (int pass = 0; pass < n; ++pass) {
        last_updated = -1;
        for (const auto& e : edges) {
            if (e.rate <= 0.0) continue;
            double w = -std::log(e.rate);              //negative log: lower = better
            if (dist[e.from] + w < dist[e.to] - 1e-9) {
                dist[e.to]   = dist[e.from] + w;
                pred[e.to]   = e.from;
                last_updated = e.to;
            }
        }
    }

    if (last_updated == -1) return std::nullopt;  //no negative cycle found

    //walk N steps back through predecessors to land inside cycle
    int node = last_updated;
    for (int i = 0; i < n; ++i) node = pred[node];

    //extract the cycle by following predecessors til it revisit node
    std::vector<int> cycle;
    int cur = node;
    do {
        cycle.push_back(cur);
        cur = pred[cur];
    } while (cur != node && (int)cycle.size() <= n);
    cycle.push_back(node);
    std::reverse(cycle.begin(), cycle.end());

    //compute log profit along the extracted cycle
    double log_profit = 0.0;
    for (int i = 0; i + 1 < (int)cycle.size(); ++i) {
        int f = cycle[i], t = cycle[i + 1];
        for (const auto& e : edges)
            if (e.from == f && e.to == t) {
                log_profit += std::log(e.rate);
                break;
            }
    }

    //discard numerical noise
    if (log_profit < 1e-8) return std::nullopt;

    return ArbitrageCycle{ cycle, log_profit, std::exp(log_profit) };
}
