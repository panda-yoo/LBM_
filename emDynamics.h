#ifndef EM_DYNAMICS_H
#define EM_DYNAMICS_H

/**
 * emDynamics.h  –  Palabos BGK Dynamics for Maxwell's equations
 *
 * Uses the built-in Palabos D3Q7 lattice (palabos3D.h).
 * Three Dynamics classes, all inheriting BasicBulkDynamics<T,D>:
 *
 *   ElectricDynamics   – f_e[7]  → Ez
 *   MagneticXDynamics  – f_hx[7] → Hx
 *   MagneticYDynamics  – f_hy[7] → Hy
 *
 * BGK collision  (τ=1/2, ω=2, Eq. 2a/2b of paper):
 *   f_i ← f_i + 2(f_i^eq − f_i)  =  2 f_i^eq − f_i
 *
 * Equilibrium distributions (Hauser & Verhey, Eq. 3a/3b):
 *
 *  Electric (Eq. 3a):
 *   e_0^eq = (ε_r − 1) Ez
 *   e_i^eq = (1/6)[Ez − (c_i × H)_z]      i=1..6
 *          = (1/6)[Ez − (cx_i·Hy − cy_i·Hx)]
 *
 *  Magnetic Hx (Eq. 3b):
 *   hx_0^eq = (μ_r − 1) Hx
 *   hx_i^eq = (1/6)[Hx − cy_i·Ez]         i=1..6
 *
 *  Magnetic Hy (Eq. 3b):
 *   hy_0^eq = (μ_r − 1) Hy
 *   hy_i^eq = (1/6)[Hy + cx_i·Ez]         i=1..6
 *
 * D3Q7 velocity indices (Palabos convention):
 *   0:(0,0,0)  1:(+1,0,0)  2:(-1,0,0)
 *   3:(0,+1,0) 4:(0,-1,0)  5:(0,0,+1)  6:(0,0,-1)
 *
 * cx_i = c[i][0],  cy_i = c[i][1]  (z-component not needed for TMz)
 *
 * Inter-lattice coupling via external scalar slots:
 *   eLat  : getExternal(0)=Hx, getExternal(1)=Hy
 *   hxLat : getExternal(0)=Ez
 *   hyLat : getExternal(0)=Ez
 * Written by EMCouplingProcessor before each collideAndStream().
 */

#include "palabos3D.h"
#include "palabos3D.hh"
#include "emDescriptor.h"

namespace plb {

/* helper: sum all q populations */
template<typename T, template<typename U> class D>
inline T emSumPop(Cell<T,D> const& cell) {
    T s = T();
    for (plint i = 0; i < D<T>::q; ++i) s += cell[i];
    return s;
}

/* ================================================================
 * ElectricDynamics  (f_e → Ez)
 * ================================================================ */
template<typename T, template<typename U> class D>
class ElectricDynamics : public BasicBulkDynamics<T,D> {
public:
    explicit ElectricDynamics(T eps_r_ = T(1), T omega_ = T(1.0))
        : BasicBulkDynamics<T,D>(omega_), eps_r(eps_r_) {}

    explicit ElectricDynamics(HierarchicUnserializer& s)
        : BasicBulkDynamics<T,D>(T(1.0)), eps_r(T(1))
    {
        this->unserialize(s);
    }

    ElectricDynamics<T,D>* clone() const override {
        return new ElectricDynamics<T,D>(*this);
    }
    int getId() const override { return id; }

    void collide(Cell<T,D>& cell, BlockStatistics& stats) override {
        T Ez = emSumPop<T,D>(cell);
        T Hx = *cell.getExternal(0);
        T Hy = *cell.getExternal(1);
        T omega = this->getOmega();
        for (plint i = 0; i < D<T>::q; ++i)
            cell[i] += omega * (feq(i, Ez, Hx, Hy) - cell[i]);
    }

    T computeEquilibrium(plint iPop, T rhoBar,
                         Array<T,D<T>::d> const& j,
                         T, T) const override {
        return feq(iPop, rhoBar + T(1), j[0], j[1]);
    }

    void serialize(HierarchicSerializer& s) const override {
        BasicBulkDynamics<T,D>::serialize(s);
        s.addValue(eps_r);
    }
    void unserialize(HierarchicUnserializer& s) override {
        BasicBulkDynamics<T,D>::unserialize(s);
        eps_r = s.readValue<T>();
    }

    /* --- required stubs --- */
    void regularize(Cell<T,D>&, T, Array<T,D<T>::d> const&, T,
                    Array<T,SymmetricTensor<T,D>::n> const&, T) const override {}
    T computeDensity(Cell<T,D> const& c) const override { return emSumPop<T,D>(c); }
    T computePressure(Cell<T,D> const& c) const override { return computeDensity(c); }
    void computeVelocity(Cell<T,D> const&, Array<T,D<T>::d>& u) const override { u.resetToZero(); }
    T computeTemperature(Cell<T,D> const&) const override { return T(); }
    void computePiNeq(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeShearStress(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeHeatFlux(Cell<T,D> const&, Array<T,D<T>::d>&) const override {}
    void computeMoment(Cell<T,D> const&, plint, T*) const override {}
    T computeRhoBar(Cell<T,D> const& c) const override { return computeDensity(c) - T(1); }
    void computeRhoBarJ(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j) const override {
        rb = computeRhoBar(c); j.resetToZero();
    }
    T computeEbar(Cell<T,D> const&) const override { return T(); }
    void computeRhoBarJPiNeq(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j,
                              Array<T,SymmetricTensor<T,D>::n>& p) const override {
        computeRhoBarJ(c,rb,j); p.resetToZero();
    }
    plint numDecomposedVariables(plint) const override { return 0; }
    void decompose(Cell<T,D> const&, std::vector<T>&, plint) const override {}
    void recompose(Cell<T,D>&, std::vector<T> const&, plint) const override {}
    void rescale(std::vector<T>&, T, T, plint) const override {}

    static int id;

private:
    T eps_r;

    /* Eq. 3a: e_i^eq */
    T feq(plint i, T Ez, T Hx, T Hy) const {
        if (i == 0) return (eps_r - T(1)) * Ez;
        T cx_i = T(D<T>::c[i][0]);
        T cy_i = T(D<T>::c[i][1]);
        return (T(1)/T(6)) * (Ez - (cx_i*Hy - cy_i*Hx));
    }
};

/* ================================================================
 * MagneticXDynamics  (f_hx → Hx)
 * ================================================================ */
template<typename T, template<typename U> class D>
class MagneticXDynamics : public BasicBulkDynamics<T,D> {
public:
    explicit MagneticXDynamics(T mu_r_ = T(1), T omega_ = T(1.0))
        : BasicBulkDynamics<T,D>(omega_), mu_r(mu_r_) {}

    explicit MagneticXDynamics(HierarchicUnserializer& s)
        : BasicBulkDynamics<T,D>(T(1.0)), mu_r(T(1))
    {
        this->unserialize(s);
    }

    MagneticXDynamics<T,D>* clone() const override {
        return new MagneticXDynamics<T,D>(*this);
    }
    int getId() const override { return id; }

    void collide(Cell<T,D>& cell, BlockStatistics&) override {
        T Hx = emSumPop<T,D>(cell);
        T Ez = *cell.getExternal(0);
        T omega = this->getOmega();
        for (plint i = 0; i < D<T>::q; ++i)
            cell[i] += omega * (feq(i, Hx, Ez) - cell[i]);
    }

    T computeEquilibrium(plint iPop, T rhoBar,
                         Array<T,D<T>::d> const& j,
                         T, T) const override {
        return feq(iPop, rhoBar + T(1), j[0]);
    }

    void serialize(HierarchicSerializer& s) const override {
        BasicBulkDynamics<T,D>::serialize(s);
        s.addValue(mu_r);
    }
    void unserialize(HierarchicUnserializer& s) override {
        BasicBulkDynamics<T,D>::unserialize(s);
        mu_r = s.readValue<T>();
    }

    /* --- stubs --- */
    void regularize(Cell<T,D>&, T, Array<T,D<T>::d> const&, T,
                    Array<T,SymmetricTensor<T,D>::n> const&, T) const override {}
    T computeDensity(Cell<T,D> const& c) const override { return emSumPop<T,D>(c); }
    T computePressure(Cell<T,D> const& c) const override { return computeDensity(c); }
    void computeVelocity(Cell<T,D> const&, Array<T,D<T>::d>& u) const override { u.resetToZero(); }
    T computeTemperature(Cell<T,D> const&) const override { return T(); }
    void computePiNeq(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeShearStress(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeHeatFlux(Cell<T,D> const&, Array<T,D<T>::d>&) const override {}
    void computeMoment(Cell<T,D> const&, plint, T*) const override {}
    T computeRhoBar(Cell<T,D> const& c) const override { return computeDensity(c)-T(1); }
    void computeRhoBarJ(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j) const override {
        rb = computeRhoBar(c); j.resetToZero();
    }
    T computeEbar(Cell<T,D> const&) const override { return T(); }
    void computeRhoBarJPiNeq(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j,
                              Array<T,SymmetricTensor<T,D>::n>& p) const override {
        computeRhoBarJ(c,rb,j); p.resetToZero();
    }
    plint numDecomposedVariables(plint) const override { return 0; }
    void decompose(Cell<T,D> const&, std::vector<T>&, plint) const override {}
    void recompose(Cell<T,D>&, std::vector<T> const&, plint) const override {}
    void rescale(std::vector<T>&, T, T, plint) const override {}

    static int id;

private:
    T mu_r;

    /* Eq. 3b: hx_i^eq  — (c_i × Ez_hat)_x = cy_i·Ez */
    T feq(plint i, T Hx, T Ez) const {
        if (i == 0) return (mu_r - T(1)) * Hx;
        T cy_i = T(D<T>::c[i][1]);
        return (T(1)/T(6)) * (Hx - cy_i * Ez);
    }
};

/* ================================================================
 * MagneticYDynamics  (f_hy → Hy)
 * ================================================================ */
template<typename T, template<typename U> class D>
class MagneticYDynamics : public BasicBulkDynamics<T,D> {
public:
    explicit MagneticYDynamics(T mu_r_ = T(1), T omega_ = T(1.0))
        : BasicBulkDynamics<T,D>(omega_), mu_r(mu_r_) {}

    explicit MagneticYDynamics(HierarchicUnserializer& s)
        : BasicBulkDynamics<T,D>(T(1.0)), mu_r(T(1))
    {
        this->unserialize(s);
    }

    MagneticYDynamics<T,D>* clone() const override {
        return new MagneticYDynamics<T,D>(*this);
    }
    int getId() const override { return id; }

    void collide(Cell<T,D>& cell, BlockStatistics&) override {
        T Hy = emSumPop<T,D>(cell);
        T Ez = *cell.getExternal(0);
        T omega = this->getOmega();
        for (plint i = 0; i < D<T>::q; ++i)
            cell[i] += omega * (feq(i, Hy, Ez) - cell[i]);
    }

    T computeEquilibrium(plint iPop, T rhoBar,
                         Array<T,D<T>::d> const& j,
                         T, T) const override {
        return feq(iPop, rhoBar + T(1), j[0]);
    }

    void serialize(HierarchicSerializer& s) const override {
        BasicBulkDynamics<T,D>::serialize(s);
        s.addValue(mu_r);
    }
    void unserialize(HierarchicUnserializer& s) override {
        BasicBulkDynamics<T,D>::unserialize(s);
        mu_r = s.readValue<T>();
    }

    /* --- stubs --- */
    void regularize(Cell<T,D>&, T, Array<T,D<T>::d> const&, T,
                    Array<T,SymmetricTensor<T,D>::n> const&, T) const override {}
    T computeDensity(Cell<T,D> const& c) const override { return emSumPop<T,D>(c); }
    T computePressure(Cell<T,D> const& c) const override { return computeDensity(c); }
    void computeVelocity(Cell<T,D> const&, Array<T,D<T>::d>& u) const override { u.resetToZero(); }
    T computeTemperature(Cell<T,D> const&) const override { return T(); }
    void computePiNeq(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeShearStress(Cell<T,D> const&, Array<T,SymmetricTensor<T,D>::n>&) const override {}
    void computeHeatFlux(Cell<T,D> const&, Array<T,D<T>::d>&) const override {}
    void computeMoment(Cell<T,D> const&, plint, T*) const override {}
    T computeRhoBar(Cell<T,D> const& c) const override { return computeDensity(c)-T(1); }
    void computeRhoBarJ(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j) const override {
        rb = computeRhoBar(c); j.resetToZero();
    }
    T computeEbar(Cell<T,D> const&) const override { return T(); }
    void computeRhoBarJPiNeq(Cell<T,D> const& c, T& rb, Array<T,D<T>::d>& j,
                              Array<T,SymmetricTensor<T,D>::n>& p) const override {
        computeRhoBarJ(c,rb,j); p.resetToZero();
    }
    plint numDecomposedVariables(plint) const override { return 0; }
    void decompose(Cell<T,D> const&, std::vector<T>&, plint) const override {}
    void recompose(Cell<T,D>&, std::vector<T> const&, plint) const override {}
    void rescale(std::vector<T>&, T, T, plint) const override {}

    static int id;

private:
    T mu_r;

    /* Eq. 3b: hy_i^eq  — (c_i × Ez_hat)_y = -cx_i·Ez */
    T feq(plint i, T Hy, T Ez) const {
        if (i == 0) return (mu_r - T(1)) * Hy;
        T cx_i = T(D<T>::c[i][0]);
        return (T(1)/T(6)) * (Hy + cx_i * Ez);
    }
};

/* --- static ID registration for Palabos serialization --- */
template<typename T, template<typename U> class D>
int ElectricDynamics<T,D>::id =
    meta::registerGeneralDynamics<T,D,ElectricDynamics<T,D>>("ElectricDynamics");

template<typename T, template<typename U> class D>
int MagneticXDynamics<T,D>::id =
    meta::registerGeneralDynamics<T,D,MagneticXDynamics<T,D>>("MagneticXDynamics");

template<typename T, template<typename U> class D>
int MagneticYDynamics<T,D>::id =
    meta::registerGeneralDynamics<T,D,MagneticYDynamics<T,D>>("MagneticYDynamics");

} // namespace plb

#endif // EM_DYNAMICS_H
