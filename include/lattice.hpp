#pragma once
#include <cmath>
#include <stdexcept>
#include <string>
#include "market_data.hpp"

//CRTP base
//derived must implement up_impl down_impl p_up_impl returning double
//
//derived may shadow any of these defaults
//p_dn default 1 minus p_up binomial
//p_mid default 0.0 binomial no middle branch
//num_branches default 2 binomial
//width(step) default step+1 binomial
//node_price_impl(i,j) default S*u^j*d^(i-j) binomial j in 0..i
//
//all method resolution happens at template instantiation time zero vtable cost

template<typename Derived>
class LatticeBase {
public:
    const MarketData& md;
    const double dt;    //Δt = T / N
    const double disc;  //exp(−r·Δt)

    explicit LatticeBase(const MarketData& md)
        : md(md), dt(md.T / md.N), disc(std::exp(-md.r * dt)) {}

    //primary probability interface
    double up()   const { return static_cast<const Derived*>(this)->up_impl(); }
    double down() const { return static_cast<const Derived*>(this)->down_impl(); }
    double p_up() const { return static_cast<const Derived*>(this)->p_up_impl(); }

    //binomial defaults trinomial classes shadow these
    double p_dn()      const { return 1.0 - p_up(); }
    double p_mid()     const { return 0.0; }
    int    num_branches() const { return 2; }
    int    width(int step) const { return step + 1; }

    //node price dispatch
    //calls Derived::node_price_impl if present otherwise uses the binomial default
    double node_price(int i, int j) const {
        return static_cast<const Derived*>(this)->node_price_impl(i, j);
    }
    //binomial default S*u^j*d^(i-j) j in 0..i
    double node_price_impl(int i, int j) const {
        return md.S * std::pow(up(), j) * std::pow(down(), i - j);
    }

protected:
    void check_prob(double p, const char* model) const {
        if (p <= 0.0 || p >= 1.0)
            throw std::runtime_error(
                std::string(model) + ": invalid probability p=" + std::to_string(p));
    }
};

//Cox Ross rubinstein (1979)
//u = exp(σ√Δt), d = 1/u.  O(1/N) convergence; oscillates near ATM strikes

class CRR : public LatticeBase<CRR> {
public:
    explicit CRR(const MarketData& md) : LatticeBase<CRR>(md) {
        u_ = std::exp(md.sigma * std::sqrt(dt));
        d_ = 1.0 / u_;
        p_ = (std::exp((md.r - md.q) * dt) - d_) / (u_ - d_);
        check_prob(p_, "CRR");
    }
    double up_impl()   const { return u_; }
    double down_impl() const { return d_; }
    double p_up_impl() const { return p_; }
private:
    double u_, d_, p_;
};

//Tian (1993)
//Matches the first three moments of GBM, smoother convergence than CRR

class Tian : public LatticeBase<Tian> {
public:
    explicit Tian(const MarketData& md) : LatticeBase<Tian>(md) {
        double m  = std::exp((md.r - md.q) * dt);
        double v  = std::exp(md.sigma * md.sigma * dt);
        double sq = std::sqrt(v * v + 2.0 * v - 3.0);
        u_ = 0.5 * m * v * (v + 1.0 + sq);
        d_ = 0.5 * m * v * (v + 1.0 - sq);
        p_ = (m - d_) / (u_ - d_);
        check_prob(p_, "Tian");
    }
    double up_impl()   const { return u_; }
    double down_impl() const { return d_; }
    double p_up_impl() const { return p_; }
private:
    double u_, d_, p_;
};

//Leisen-Reimer 1996
//Peizer-Pratt inversion forces a node directly onto K
//achieves O(1/N2) convergence requires odd N

class LeisenReimer : public LatticeBase<LeisenReimer> {
public:
    explicit LeisenReimer(const MarketData& md) : LatticeBase<LeisenReimer>(md) {
        if (md.N % 2 == 0)
            throw std::invalid_argument("LeisenReimer requires odd N");
        double sqrtT = std::sqrt(md.T);
        double d1 = (std::log(md.S / md.K) +
                     (md.r - md.q + 0.5 * md.sigma * md.sigma) * md.T)
                    / (md.sigma * sqrtT);
        double d2  = d1 - md.sigma * sqrtT;
        double fwd = std::exp((md.r - md.q) * dt);
        double p_rn = pp(d2, md.N);
        double p_st = pp(d1, md.N);
        p_ = p_rn;
        u_ = fwd * p_st / p_rn;
        d_ = (fwd - p_rn * u_) / (1.0 - p_rn);
        check_prob(p_, "LeisenReimer");
    }
    double up_impl()   const { return u_; }
    double down_impl() const { return d_; }
    double p_up_impl() const { return p_; }
private:
    double u_, d_, p_;
    static double pp(double z, int n) noexcept {
        double denom = n + 1.0/3.0 + 0.1 / (n + 1.0);
        double x     = z / denom;
        double arg   = std::max(0.25 - 0.25 * std::exp(-x * x * (n + 1.0/6.0)), 0.0);
        return 0.5 + std::copysign(std::sqrt(arg), z);
    }
};

//Boyle Trinomial 1986
//three branches per node up u=exp(lam*sigma*sqrt(dt)) mid m=1 down d=1/u
//with lam = sqrt(3) probabilities derived by matching moments 1 and 2 of GBM
//
//lattice geometry differs from binomial
//width(step i) = 2i+1 nodes j in 0..2i
//node_price(i,j) = S*u^(j-i)
//children of node j at step i: j dn j+1 mid j+2 up at step i+1

class BoyleTrinomial : public LatticeBase<BoyleTrinomial> {
public:
    static constexpr double LAMBDA = 1.7320508075688772;  //√3

    explicit BoyleTrinomial(const MarketData& md) : LatticeBase<BoyleTrinomial>(md) {
        u_  = std::exp(LAMBDA * md.sigma * std::sqrt(dt));
        d_  = 1.0 / u_;
        double a = std::exp((md.r - md.q) * dt);
        double b = a * a * std::exp(md.sigma * md.sigma * dt);

        //solve the 3equation moment system
        //pu + pm + pd = 1
        //pu*u + pm + pd*d = a first moment
        //pu*u2 + pm + pd*d2 = b second moment
        pd_ = (b - 1.0 - (a - 1.0) * (u_ + 1.0)) / ((d_ - 1.0) * (d_ - u_));
        pu_ = ((a - 1.0) - pd_ * (d_ - 1.0)) / (u_ - 1.0);
        pm_ = 1.0 - pu_ - pd_;

        if (pu_ <= 0 || pm_ <= 0 || pd_ <= 0)
            throw std::runtime_error("BoyleTrinomial: non-positive probability — dt too large");
    }

    double up_impl()      const { return u_; }
    double down_impl()    const { return d_; }
    double p_up_impl()    const { return pu_; }

    //shadow binomial defaults
    double p_dn()         const { return pd_; }
    double p_mid()        const { return pm_; }
    int    num_branches() const { return 3; }
    int    width(int step) const { return 2 * step + 1; }

    //trinomial node price S*u^(j-i) j in 0..2i
    double node_price_impl(int i, int j) const {
        return md.S * std::pow(u_, j - i);
    }

private:
    double u_, d_, pu_, pm_, pd_;
};
