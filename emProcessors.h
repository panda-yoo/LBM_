#ifndef EM_PROCESSORS_H
#define EM_PROCESSORS_H

/**
 * emProcessors.h  –  Palabos processors for EM FDTD (Yee scheme)
 *
 * Uses palabos3D.h and MultiBlockLattice3D (Nz=1 slab for 2D TMz EM).
 * Field values are stored in f[0] of each lattice:
 *   lattices[0] = eLat   (Ez in f[0])
 *   lattices[1] = hxLat  (Hx in f[0])
 *   lattices[2] = hyLat  (Hy in f[0])
 *
 * Yee FDTD equations (TMz, free space eps=mu=1):
 *   Hx[i,j] -= dt * (Ez[i,j+1] - Ez[i,j])   (-∂_y Ez)
 *   Hy[i,j] += dt * (Ez[i+1,j] - Ez[i,j])   (+∂_x Ez)
 *   Ez[i,j] += dt/eps * ((Hy[i,j]-Hy[i-1,j]) - (Hx[i,j]-Hx[i,j-1]))
 *
 * Processors:
 *   FDTDHUpdateProcessor   – update Hx,Hy from Ez
 *   FDTDEUpdateProcessor   – update Ez from Hx,Hy (with dielectric eps_r)
 *   LeftBoundaryProcessor  – hard-source TMz plane wave at x=0
 *   OpenBoundaryProcessor  – Mur 0th-order ABC (copy) on Ez
 *   PECZeroProcessor       – zero Ez inside PEC cylinder
 */

#include "palabos3D.h"
#include "palabos3D.hh"
#include "emDescriptor.h"
#include "emDynamics.h"
#include <cmath>
#include <vector>

namespace plb {

/* ================================================================
 * FDTDHUpdateProcessor
 * Updates Hx and Hy from Ez (Yee H-step).
 * Apply to domain {0, Nx-2, 0, Ny-2, 0, 0} so that x+1 and y+1
 * always address valid interior cells.
 * ================================================================ */
template<typename T, template<typename U> class D>
class FDTDHUpdateProcessor : public LatticeBoxProcessingFunctional3D<T,D>
{
public:
    explicit FDTDHUpdateProcessor(T dt_) : dt(dt_) {}

    void process(Box3D domain,
                 std::vector<BlockLattice3D<T,D>*> lattices) override
    {
        BlockLattice3D<T,D>& eLat  = *lattices[0];
        BlockLattice3D<T,D>& hxLat = *lattices[1];
        BlockLattice3D<T,D>& hyLat = *lattices[2];

        for (plint x=domain.x0; x<=domain.x1; ++x)
        for (plint y=domain.y0; y<=domain.y1; ++y)
        for (plint z=domain.z0; z<=domain.z1; ++z) {
            T Ez_ij   = eLat.get(x,   y,   z)[0];
            T Ez_ip1j = eLat.get(x+1, y,   z)[0];
            T Ez_ijp1 = eLat.get(x,   y+1, z)[0];

            // Hx[i,j] -= dt*(Ez[i,j+1]-Ez[i,j])  → -∂_y Ez
            hxLat.get(x,y,z)[0] -= dt * (Ez_ijp1 - Ez_ij);
            // Hy[i,j] += dt*(Ez[i+1,j]-Ez[i,j])  → +∂_x Ez
            hyLat.get(x,y,z)[0] += dt * (Ez_ip1j - Ez_ij);
        }
    }

    FDTDHUpdateProcessor<T,D>* clone() const override {
        return new FDTDHUpdateProcessor<T,D>(*this);
    }
    void getTypeOfModification(std::vector<modif::ModifT>& m) const override {
        m[0] = modif::nothing;
        m[1] = modif::staticVariables;
        m[2] = modif::staticVariables;
    }
    BlockDomain::DomainT appliesTo() const override { return BlockDomain::bulk; }

private:
    T dt;
};

/* ================================================================
 * FDTDEUpdateProcessor
 * Updates Ez from Hx and Hy (Yee E-step).
 * Handles dielectric cylinder (eps_r inside, 1 outside).
 * Apply to domain {1, Nx-2, 1, Ny-2, 0, 0} so that x-1 and y-1
 * always address valid cells.
 * Boundaries (x=0,Nx-1 and y=0,Ny-1) are handled by dedicated BCs.
 * ================================================================ */
template<typename T, template<typename U> class D>
class FDTDEUpdateProcessor : public LatticeBoxProcessingFunctional3D<T,D>
{
public:
    FDTDEUpdateProcessor(T dt_, T eps_r_, T cx_, T cy_, T a_)
        : dt(dt_), eps_r(eps_r_), cx(cx_), cy(cy_), a(a_) {}

    void process(Box3D domain,
                 std::vector<BlockLattice3D<T,D>*> lattices) override
    {
        BlockLattice3D<T,D>& eLat  = *lattices[0];
        BlockLattice3D<T,D>& hxLat = *lattices[1];
        BlockLattice3D<T,D>& hyLat = *lattices[2];

        for (plint x=domain.x0; x<=domain.x1; ++x)
        for (plint y=domain.y0; y<=domain.y1; ++y)
        for (plint z=domain.z0; z<=domain.z1; ++z) {
            T Hy_ij   = hyLat.get(x,   y, z)[0];
            T Hy_im1j = hyLat.get(x-1, y, z)[0];
            T Hx_ij   = hxLat.get(x,   y, z)[0];
            T Hx_ijm1 = hxLat.get(x, y-1, z)[0];

            // Local permittivity: eps_r inside cylinder, 1 outside
            T dx = T(x) - cx, dy = T(y) - cy;
            T local_eps = (dx*dx + dy*dy <= a*a) ? eps_r : T(1);

            // Ez[i,j] += dt/eps*(∂_x Hy - ∂_y Hx)
            eLat.get(x,y,z)[0] += (dt / local_eps) *
                ((Hy_ij - Hy_im1j) - (Hx_ij - Hx_ijm1));
        }
    }

    FDTDEUpdateProcessor<T,D>* clone() const override {
        return new FDTDEUpdateProcessor<T,D>(*this);
    }
    void getTypeOfModification(std::vector<modif::ModifT>& m) const override {
        m[0] = modif::staticVariables;
        m[1] = modif::nothing;
        m[2] = modif::nothing;
    }
    BlockDomain::DomainT appliesTo() const override { return BlockDomain::bulk; }

private:
    T dt, eps_r, cx, cy, a;
};

/* ================================================================
 * LeftBoundaryProcessor
 * Hard-source TMz plane wave at x=0: Ez = E0*sin(omega*step*dt).
 * Only writes to eLat (Ez); Hx and Hy at x=0 evolve freely.
 * ================================================================ */
template<typename T, template<typename U> class D>
class LeftBoundaryProcessor : public LatticeBoxProcessingFunctional3D<T,D>
{
public:
    LeftBoundaryProcessor(T E0_, T omega_, T dt_, plint* step_)
        : E0(E0_), omega(omega_), dt(dt_), step(step_) {}

    void process(Box3D domain,
                 std::vector<BlockLattice3D<T,D>*> lattices) override
    {
        BlockLattice3D<T,D>& eLat = *lattices[0];
        // Physical time = FDTD step * dt
        T t  = T(*step) * dt;
        T Ez = E0 * std::sin(omega * t);

        for (plint x=domain.x0; x<=domain.x1; ++x)
        for (plint y=domain.y0; y<=domain.y1; ++y)
        for (plint z=domain.z0; z<=domain.z1; ++z) {
            eLat.get(x,y,z)[0] = Ez;
        }
    }

    LeftBoundaryProcessor<T,D>* clone() const override {
        return new LeftBoundaryProcessor<T,D>(*this);
    }
    void getTypeOfModification(std::vector<modif::ModifT>& m) const override {
        m[0] = modif::staticVariables;
        m[1] = modif::nothing;
        m[2] = modif::nothing;
    }
    BlockDomain::DomainT appliesTo() const override { return BlockDomain::bulk; }

private:
    T E0, omega, dt;
    plint* step;
};

/* ================================================================
 * OpenBoundaryProcessor
 * 0th-order Mur ABC: copy Ez from adjacent interior cell.
 * Operates only on eLat (Ez in f[0]).
 * dir: 0=right (x=Nx-1, copy from x-1)
 *      1=top   (y=Ny-1, copy from y-1)
 *      2=bottom(y=0,    copy from y+1)
 * ================================================================ */
template<typename T, template<typename U> class D>
class OpenBoundaryProcessor : public LatticeBoxProcessingFunctional3D<T,D>
{
public:
    explicit OpenBoundaryProcessor(int dir_) : dir(dir_) {}

    void process(Box3D domain,
                 std::vector<BlockLattice3D<T,D>*> lattices) override
    {
        BlockLattice3D<T,D>& eLat = *lattices[0];

        for (plint x=domain.x0; x<=domain.x1; ++x)
        for (plint y=domain.y0; y<=domain.y1; ++y)
        for (plint z=domain.z0; z<=domain.z1; ++z) {
            plint xn=x, yn=y;
            if      (dir==0) xn = x-1;
            else if (dir==1) yn = y-1;
            else             yn = y+1;

            eLat.get(x,y,z)[0] = eLat.get(xn,yn,z)[0];
        }
    }

    OpenBoundaryProcessor<T,D>* clone() const override {
        return new OpenBoundaryProcessor<T,D>(*this);
    }
    void getTypeOfModification(std::vector<modif::ModifT>& m) const override {
        m[0] = modif::staticVariables;
        m[1] = modif::nothing;
        m[2] = modif::nothing;
    }
    BlockDomain::DomainT appliesTo() const override { return BlockDomain::bulk; }

private:
    int dir;
};

/* ================================================================
 * PECZeroProcessor
 * Zeroes Ez (and Hx, Hy) inside the PEC cylinder (Ez=0 on PEC).
 * ================================================================ */
template<typename T, template<typename U> class D>
class PECZeroProcessor : public LatticeBoxProcessingFunctional3D<T,D>
{
public:
    PECZeroProcessor(T cx_, T cy_, T a_) : cx(cx_), cy(cy_), a(a_) {}

    void process(Box3D domain,
                 std::vector<BlockLattice3D<T,D>*> lattices) override
    {
        BlockLattice3D<T,D>& eLat  = *lattices[0];
        BlockLattice3D<T,D>& hxLat = *lattices[1];
        BlockLattice3D<T,D>& hyLat = *lattices[2];

        for (plint x=domain.x0; x<=domain.x1; ++x)
        for (plint y=domain.y0; y<=domain.y1; ++y)
        for (plint z=domain.z0; z<=domain.z1; ++z) {
            T dx=T(x)-cx, dy=T(y)-cy;
            if (dx*dx + dy*dy <= a*a) {
                eLat.get(x,y,z)[0]  = T();
                hxLat.get(x,y,z)[0] = T();
                hyLat.get(x,y,z)[0] = T();
            }
        }
    }

    PECZeroProcessor<T,D>* clone() const override {
        return new PECZeroProcessor<T,D>(*this);
    }
    void getTypeOfModification(std::vector<modif::ModifT>& m) const override {
        m[0] = modif::staticVariables;
        m[1] = modif::staticVariables;
        m[2] = modif::staticVariables;
    }
    BlockDomain::DomainT appliesTo() const override { return BlockDomain::bulk; }

private:
    T cx, cy, a;
};

} // namespace plb

#endif // EM_PROCESSORS_H
