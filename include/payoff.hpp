#pragma once
#include <concepts>
#include <algorithm>

//concept
//any type callable as (double spot, double strike) -> double

template<typename P>
concept Payoff = requires(P p, double spot, double strike) {
    { p(spot, strike) } -> std::convertible_to<double>;
};

//vanilla
struct Call {
    double operator()(double S, double K) const noexcept {
        return std::max(S - K, 0.0);
    }
};

struct Put {
    double operator()(double S, double K) const noexcept {
        return std::max(K - S, 0.0);
    }
};

//digital cash or nothing
struct DigitalCall {
    double operator()(double S, double K) const noexcept {
        return S > K ? 1.0 : 0.0;
    }
};

struct DigitalPut {
    double operator()(double S, double K) const noexcept {
        return S < K ? 1.0 : 0.0;
    }
};

//barrier wrapper
//wraps any inner payoff knockoutin logic applied per node during pricing
//note a singlenode barrier check is an approximation continuous barrier
//monitoring requires additional correction terms Broadie Glasserman Kou

enum class BarrierType { UpOut, DownOut, UpIn, DownIn };

template<Payoff Inner>
struct BarrierPayoff {
    Inner       inner;
    double      barrier;
    BarrierType type;

    double operator()(double S, double K) const noexcept {
        bool hit = (type == BarrierType::UpOut || type == BarrierType::UpIn)
                   ? S >= barrier
                   : S <= barrier;
        if (type == BarrierType::UpOut || type == BarrierType::DownOut)
            return hit ? 0.0 : inner(S, K);
        return hit ? inner(S, K) : 0.0;
    }
};
