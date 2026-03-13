
#ifndef PROCESSORS_HPP
#define PROCESSORS_HPP

#include "palabos2D.h"
#include <cmath>
#include <algorithm>

namespace plb {

template <typename T, template <typename U> class ChemDescriptor, template <typename U> class FluidDescriptor>
class ReactionProcessor : public BoxProcessingFunctional2D
{
public:
    ReactionProcessor(T a_, T b_, T eps_, T dt_, T rhoTh_, plint nSub_ = 1)
        : a(a_), b(b_), eps(eps_), dt(dt_), rhoTh(rhoTh_), nSub(nSub_)
    {
    }

    void processGenericBlocks(Box2D domain, std::vector<AtomicBlock2D*> blocks) override
    {
        auto& chemX = *dynamic_cast<BlockLattice2D<T, ChemDescriptor>*>(blocks[0]);
        auto& chemY = *dynamic_cast<BlockLattice2D<T, ChemDescriptor>*>(blocks[1]);
        auto& fluid = *dynamic_cast<BlockLattice2D<T, FluidDescriptor>*>(blocks[2]);

        const T minVal = (T)1e-6;
        const T maxVal = (T)2.0;
        const T denomGuard = (T)1e-12;
        const T dtSub = dt / (T)nSub;

        for (plint i = domain.x0; i <= domain.x1; i++) {
            for (plint j = domain.y0; j <= domain.y1; j++) {
                T rho = fluid.get(i, j).computeDensity();

                if (rho > rhoTh) {
                    T cX = chemX.get(i, j).computeDensity();
                    T cY = chemY.get(i, j).computeDensity();

                    // Sub-step the stiff ODE with Heun's method (RK2)
                    for (plint s = 0; s < nSub; ++s) {
                        cX = std::max(minVal, std::min(maxVal, cX));
                        cY = std::max(minVal, std::min(maxVal, cY));

                        // Evaluate RHS at current state
                        T denom1 = cX + a + denomGuard;
                        T Jx1 = (cX * ((T)1 - cX) - b * cY * (cX - a) / denom1) / eps;
                        T Jy1 = cX - cY;

                        // Euler predictor
                        T cXp = cX + dtSub * Jx1;
                        T cYp = cY + dtSub * Jy1;
                        cXp = std::max(minVal, std::min(maxVal, cXp));
                        cYp = std::max(minVal, std::min(maxVal, cYp));

                        // Evaluate RHS at predicted state
                        T denom2 = cXp + a + denomGuard;
                        T Jx2 = (cXp * ((T)1 - cXp) - b * cYp * (cXp - a) / denom2) / eps;
                        T Jy2 = cXp - cYp;

                        // Heun corrector (average of two slopes)
                        cX += dtSub * (T)0.5 * (Jx1 + Jx2);
                        cY += dtSub * (T)0.5 * (Jy1 + Jy2);
                    }

                    // Final clamp
                    cX = std::max(minVal, std::min(maxVal, cX));
                    cY = std::max(minVal, std::min(maxVal, cY));

                    // Update populations preserving the non-equilibrium part
                    rescalePopulations(chemX.get(i, j), cX);
                    rescalePopulations(chemY.get(i, j), cY);
                }
            }
        }
    }

    void getTypeOfModification(std::vector<modif::ModifT>& modified) const override
    {
        modified.resize(3);
        modified[0] = modif::staticVariables;
        modified[1] = modif::staticVariables;
        modified[2] = modif::nothing;
    }

    ReactionProcessor* clone() const override
    {
        return new ReactionProcessor(*this);
    }

private:
    // Set new density while preserving the non-equilibrium part of the populations.
    // Computes fNeq = f - feq(oldRho, u), then writes f = feq(newRho, u) + fNeq.
    static void rescalePopulations(Cell<T, ChemDescriptor>& cell, T rhoNew)
    {
        enum { velOffset = ChemDescriptor<T>::ExternalField::velocityBeginsAt };

        Array<T, ChemDescriptor<T>::d> u;
        T* ext = cell.getExternal(velOffset);
        for (plint d = 0; d < ChemDescriptor<T>::d; ++d) {
            u[d] = ext[d];
        }

        T rhoBarOld = cell.getDynamics().computeRhoBar(cell);
        T rhoBarNew = rhoNew - (T)1;

        for (plint iPop = 0; iPop < ChemDescriptor<T>::q; ++iPop) {
            T fEqOld = cell.getDynamics().computeEquilibrium(iPop, rhoBarOld, u, (T)1);
            T fNeq   = cell[iPop] - fEqOld;
            T fEqNew = cell.getDynamics().computeEquilibrium(iPop, rhoBarNew, u, (T)1);
            cell[iPop] = fEqNew + fNeq;
        }
    }

    T a, b, eps, dt, rhoTh;
    plint nSub;
};

template<typename T,
    template<typename U> class ChemDescriptor,
    template<typename U> class FluidDescriptor>
class ChemicalSurfaceTensionProcessor
    : public BoxProcessingFunctional2D
{
public:

    ChemicalSurfaceTensionProcessor(T alpha_, T c0_, T omega_)
        : alpha(alpha_), c0(c0_), invOmega((T)1 / omega_) {
    }

    void processGenericBlocks(
        Box2D domain,
        std::vector<AtomicBlock2D*> blocks) override
    {
        auto& chemX =
            *dynamic_cast<BlockLattice2D<T, ChemDescriptor>*>(blocks[0]);

        auto& fluidA =
            *dynamic_cast<BlockLattice2D<T, FluidDescriptor>*>(blocks[1]);

        auto& fluidB =
            *dynamic_cast<BlockLattice2D<T, FluidDescriptor>*>(blocks[2]);

        enum {
            densityOffset  = FluidDescriptor<T>::ExternalField::densityBeginsAt,
            momentumOffset = FluidDescriptor<T>::ExternalField::momentumBeginsAt
        };

        for (plint i = domain.x0; i <= domain.x1; i++) {
            for (plint j = domain.y0; j <= domain.y1; j++)
            {
                T cX = chemX.get(i, j).computeDensity();
                T deltaG = alpha * (cX - c0);

                if (std::abs(deltaG) < (T)1e-14) continue;

                // Compute density gradient of partner species (same stencil as Shan-Chen)
                // For fluidA, the partner is fluidB and vice versa
                Array<T, FluidDescriptor<T>::d> gradB, gradA;
                gradB.resetToZero();
                gradA.resetToZero();
                for (plint iPop = 0; iPop < FluidDescriptor<T>::q; ++iPop) {
                    plint nx = i + FluidDescriptor<T>::c[iPop][0];
                    plint ny = j + FluidDescriptor<T>::c[iPop][1];
                    T rhoB = *fluidB.get(nx, ny).getExternal(densityOffset);
                    T rhoA = *fluidA.get(nx, ny).getExternal(densityOffset);
                    for (int iD = 0; iD < FluidDescriptor<T>::d; ++iD) {
                        gradB[iD] += FluidDescriptor<T>::t[iPop] * rhoB
                                   * FluidDescriptor<T>::c[iPop][iD];
                        gradA[iD] += FluidDescriptor<T>::t[iPop] * rhoA
                                   * FluidDescriptor<T>::c[iPop][iD];
                    }
                }

                // Add Marangoni correction: deltaG * rhoContribution_partner * invOmega * rho
                // to the momentum external field of each species
                {
                    Cell<T, FluidDescriptor>& cellA = fluidA.get(i, j);
                    T rhoA = *cellA.getExternal(densityOffset);
                    T* momA = cellA.getExternal(momentumOffset);
                    for (int iD = 0; iD < FluidDescriptor<T>::d; ++iD) {
                        momA[iD] += -deltaG * gradB[iD] * invOmega * rhoA;
                    }
                }
                {
                    Cell<T, FluidDescriptor>& cellB = fluidB.get(i, j);
                    T rhoB = *cellB.getExternal(densityOffset);
                    T* momB = cellB.getExternal(momentumOffset);
                    for (int iD = 0; iD < FluidDescriptor<T>::d; ++iD) {
                        momB[iD] += -deltaG * gradA[iD] * invOmega * rhoB;
                    }
                }
            }
        }
    }

    void getTypeOfModification(
        std::vector<modif::ModifT>& modified) const override
    {
        modified.resize(3);

        modified[0] = modif::nothing;          // chemX read only
        modified[1] = modif::staticVariables;  // modify fluidA momentum
        modified[2] = modif::staticVariables;  // modify fluidB momentum
    }

    ChemicalSurfaceTensionProcessor* clone() const override
    {
        return new ChemicalSurfaceTensionProcessor(*this);
    }

private:

    T alpha;
    T c0;
    T invOmega;
};



}  // namespace plb

#endif  // PROCESSORS_HPP
