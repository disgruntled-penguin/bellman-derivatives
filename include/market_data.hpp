#pragma once
#include <vector>
#include <stdexcept>
#include <string>

struct Dividend {
    double time;  //ex-dividend time in years
    double rate;  //proportional rate (e.g. 0.02 = 2%)
};

struct MarketData {
    double S;              //spot price
    double K;              //strike price
    double r;              //risk-free rate (continuously compounded)
    double sigma;          //annualised volatility
    double T;              //time to expiry in years
    int    N;              //lattice time steps
    double q   = 0.0;     //continuous dividend yield
    std::vector<Dividend> dividends;

    void validate() const {
        if (S     <= 0) throw std::invalid_argument("S must be positive");
        if (K     <= 0) throw std::invalid_argument("K must be positive");
        if (sigma <= 0) throw std::invalid_argument("sigma must be positive");
        if (T     <= 0) throw std::invalid_argument("T must be positive");
        if (N     <= 0) throw std::invalid_argument("N must be positive");
        if (q     <  0) throw std::invalid_argument("q must be non-negative");
        for (auto& d : dividends)
            if (d.rate < 0 || d.rate >= 1)
                throw std::invalid_argument("dividend rate must be in [0, 1)");
    }
};
