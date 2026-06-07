#pragma once
#include <vector>
#include <algorithm>
#include "lattice.hpp"
#include "payoff.hpp"

enum class ExerciseStyle { European, American };

struct PricingResult {
    double price;
    //optimal exercise boundary per time step index 0 is step 0
    //each entry is the lowest node index j 0based from bottom of layer
    //at which early exercise is optimal or 1 if none at that step
    //populated only for American options with 2branch binomial lattices
    std::vector<int> boundary;
};

//1D backward induction
//a single contiguous vector holds the current timeslice option values
//inplace update sweeps from j=0 upward exploiting that each node j only
//reads children j and j+1 binomial or j j+1 j+2 trinomial all of
//which are not yet overwritten when j is processed

//memory O(N) instead of O(N2) for the full tree
//cache all reads/writes are sequential on one hot vector


template<typename Lattice, Payoff P>
PricingResult solve(const Lattice& lat, const P& payoff, ExerciseStyle style) {
    const MarketData& md      = lat.md;
    const int         N       = md.N;
    const int         B       = lat.num_branches();   //2 binomial 3 trinomial
    const double      disc    = lat.disc;
    const double      pu      = lat.p_up();
    const double      pd      = lat.p_dn();
    const double      pm      = lat.p_mid();          //0 for binomial

    //Terminal layer
    const int terminal_width = lat.width(N);
    std::vector<double> V(terminal_width);
    for (int j = 0; j < terminal_width; ++j)
        V[j] = payoff(lat.node_price(N, j), md.K);

    std::vector<int> boundary;
    if (style == ExerciseStyle::American && B == 2)
        boundary.resize(N, -1);

    //backward sweep step N1 down to step 0
    for (int i = N - 1; i >= 0; --i) {
        const int w = lat.width(i);

        if (B == 2) {
            //binomial V[j] = disc * (pu * V[j+1] + pd * V[j])
            for (int j = 0; j < w; ++j) {
                double cont = disc * (pu * V[j + 1] + pd * V[j]);
                if (style == ExerciseStyle::American) {
                    double intr = payoff(lat.node_price(i, j), md.K);
                    if (intr > cont) {
                        V[j] = intr;
                        boundary[i] = j;   //record highest early exercise node
                    } else {
                        V[j] = cont;
                    }
                } else {
                    V[j] = cont;
                }
            }
        } else {
            //trinomial V[j] = disc*(pu*V[j+2] + pm*V[j+1] + pd*V[j])
            //children of node j: j dn j+1 mid j+2 up all unmodified when j is written
            
            for (int j = 0; j < w; ++j) {
                double cont = disc * (pu * V[j + 2] + pm * V[j + 1] + pd * V[j]);
                if (style == ExerciseStyle::American) {
                    double intr = payoff(lat.node_price(i, j), md.K);
                    V[j] = std::max(cont, intr);
                } else {
                    V[j] = cont;
                }
            }
        }
    }

    return { V[0], std::move(boundary) };
}
