#pragma comment(lib, "C:/Users/prana/source/repos/PalabosLib/x64/Debug/PalabosLib.lib")

#include "palabos2D.h"
#include "palabos2D.hh"
#include "multiBlock/multiDataProcessorWrapper2D.h"
#include "multiPhysics/shanChenLattices2D.h"
#include "multiPhysics/advectionDiffusion2D.h"
#include "multiPhysics/advectionDiffusion2D.hh"
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <filesystem>
#include "Processors.h"

using namespace plb;
using namespace std;

typedef double T;
#define FLUID_DESCRIPTOR descriptors::ShanChenD2Q9Descriptor
#define CHEM_DESCRIPTOR  descriptors::VelocityD2Q9Descriptor

// ==========================================
// Initialization: set equilibrium populations
// ==========================================

template<typename T, template<typename U> class FluidDescriptor, template<typename U> class ChemDescriptor>
void initializeDroplet(
    MultiBlockLattice2D<T, FluidDescriptor>& fluidA,
    MultiBlockLattice2D<T, FluidDescriptor>& fluidB,
    MultiBlockLattice2D<T, ChemDescriptor>& chemX,
    MultiBlockLattice2D<T, ChemDescriptor>& chemY,
    plint nx, plint ny)
{
    plint cx = nx / 2;
    plint cy = ny / 2;
    T R = (T)40;
    T W = (T)10;  // interface width for smooth tanh profile

    T rhoHigh = (T)1.0;
    T rhoLow  = (T)1e-4;

    Array<T, FluidDescriptor<T>::d> zeroVelFluid;
    zeroVelFluid.resetToZero();
    Array<T, ChemDescriptor<T>::d> zeroVelChem;
    zeroVelChem.resetToZero();

    for (plint i = 0; i < nx; i++) {
        for (plint j = 0; j < ny; j++) {
            T r = sqrt((T)((i - cx) * (i - cx) + (j - cy) * (j - cy)));

            // Smooth tanh profile to reduce spurious currents at the interface
            T phi = (T)0.5 * ((T)1 - tanh((r - R) / W));
            T rhoA = rhoLow + (rhoHigh - rhoLow) * phi;
            T rhoB = rhoLow + (rhoHigh - rhoLow) * ((T)1 - phi);

            // ---- Fluid A: write equilibrium populations directly ----
            Cell<T, FluidDescriptor>& cellA = fluidA.get(i, j);
            for (plint iPop = 0; iPop < FluidDescriptor<T>::q; ++iPop) {
                cellA[iPop] = cellA.getDynamics().computeEquilibrium(
                    iPop, rhoA - (T)1, zeroVelFluid, (T)0);
            }
            // Initialize Shan-Chen external fields: density and momentum
            *cellA.getExternal(FluidDescriptor<T>::ExternalField::densityBeginsAt) = rhoA;
            zeroVelFluid.to_cArray(cellA.getExternal(FluidDescriptor<T>::ExternalField::momentumBeginsAt));

            // ---- Fluid B ----
            Cell<T, FluidDescriptor>& cellB = fluidB.get(i, j);
            for (plint iPop = 0; iPop < FluidDescriptor<T>::q; ++iPop) {
                cellB[iPop] = cellB.getDynamics().computeEquilibrium(
                    iPop, rhoB - (T)1, zeroVelFluid, (T)0);
            }
            *cellB.getExternal(FluidDescriptor<T>::ExternalField::densityBeginsAt) = rhoB;
            zeroVelFluid.to_cArray(cellB.getExternal(FluidDescriptor<T>::ExternalField::momentumBeginsAt));

            // ---- Chemical species ----
            T cX0 = (T)0.05 + (T)0.45 * phi;
            T cY0 = (T)0.05 + (T)0.15 * phi;

            Cell<T, ChemDescriptor>& cellCX = chemX.get(i, j);
            for (plint iPop = 0; iPop < ChemDescriptor<T>::q; ++iPop) {
                cellCX[iPop] = cellCX.getDynamics().computeEquilibrium(
                    iPop, cX0 - (T)1, zeroVelChem, (T)0);
            }

            Cell<T, ChemDescriptor>& cellCY = chemY.get(i, j);
            for (plint iPop = 0; iPop < ChemDescriptor<T>::q; ++iPop) {
                cellCY[iPop] = cellCY.getDynamics().computeEquilibrium(
                    iPop, cY0 - (T)1, zeroVelChem, (T)0);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor>
void writeDatVelocity(
    MultiBlockLattice2D<T, Descriptor>& latticeA,
    MultiBlockLattice2D<T, Descriptor>& latticeB,
    plint nx, plint ny,
    const string& fileName)
{
    std::filesystem::path outPath = std::filesystem::path(global::directories().getOutputDir()) / fileName;
    std::error_code ec;
    std::filesystem::create_directories(outPath.parent_path(), ec);
    ofstream out(outPath.string().c_str());
    if (!out.is_open()) {
        pcout << "Warning: could not open " << outPath.string() << " for writing\n";
        return;
    }
    out << "x y uxA uyA uxB uyB\n";
    out << std::setprecision(16);
    for (plint y = 0; y < ny; ++y) {
        for (plint x = 0; x < nx; ++x) {
            Array<T, Descriptor<T>::d> uA, uB;
            latticeA.get(x, y).computeVelocity(uA);
            latticeB.get(x, y).computeVelocity(uB);
            out << x << " " << y
                << " " << uA[0] << " " << uA[1]
                << " " << uB[0] << " " << uB[1] << "\n";
        }
    }
    pcout << "Wrote: " << outPath.string() << "\n";
}

// Write all scalar density fields (both fluids + both chem species) in one file
template <typename T,
          template <typename U> class FluidDescriptor,
          template <typename U> class ChemDescriptor>
void writeDatAllFields(
    MultiBlockLattice2D<T, FluidDescriptor>& fluidA,
    MultiBlockLattice2D<T, FluidDescriptor>& fluidB,
    MultiBlockLattice2D<T, ChemDescriptor>& chemX,
    MultiBlockLattice2D<T, ChemDescriptor>& chemY,
    plint nx, plint ny,
    const string& fileName)
{
    std::filesystem::path outPath = std::filesystem::path(global::directories().getOutputDir()) / fileName;
    std::error_code ec;
    std::filesystem::create_directories(outPath.parent_path(), ec);
    ofstream out(outPath.string().c_str());
    if (!out.is_open()) {
        pcout << "Warning: could not open " << outPath.string() << " for writing\n";
        return;
    }
    out << "x y rhoA rhoB cX cY\n";
    out << std::setprecision(16);
    for (plint y = 0; y < ny; ++y) {
        for (plint x = 0; x < nx; ++x) {
            out << x << " " << y
                << " " << fluidA.get(x, y).computeDensity()
                << " " << fluidB.get(x, y).computeDensity()
                << " " << chemX.get(x, y).computeDensity()
                << " " << chemY.get(x, y).computeDensity() << "\n";
        }
    }
    pcout << "Wrote: " << outPath.string() << "\n";
}

// Write radial profile through droplet center (horizontal line y=ny/2)
template <typename T,
          template <typename U> class FluidDescriptor,
          template <typename U> class ChemDescriptor>
void writeRadialProfile(
    MultiBlockLattice2D<T, FluidDescriptor>& fluidA,
    MultiBlockLattice2D<T, FluidDescriptor>& fluidB,
    MultiBlockLattice2D<T, ChemDescriptor>& chemX,
    MultiBlockLattice2D<T, ChemDescriptor>& chemY,
    plint nx, plint ny,
    const string& fileName)
{
    std::filesystem::path outPath = std::filesystem::path(global::directories().getOutputDir()) / fileName;
    std::error_code ec;
    std::filesystem::create_directories(outPath.parent_path(), ec);
    ofstream out(outPath.string().c_str());
    if (!out.is_open()) {
        pcout << "Warning: could not open " << outPath.string() << " for writing\n";
        return;
    }
    plint cy = ny / 2;
    plint cx = nx / 2;
    out << "r rhoA rhoB cX cY\n";
    out << std::setprecision(16);
    for (plint x = 0; x < nx; ++x) {
        T r = (T)(x - cx);
        out << r
            << " " << fluidA.get(x, cy).computeDensity()
            << " " << fluidB.get(x, cy).computeDensity()
            << " " << chemX.get(x, cy).computeDensity()
            << " " << chemY.get(x, cy).computeDensity() << "\n";
    }
    pcout << "Wrote: " << outPath.string() << "\n";
}

// Write VTK file containing all fields for ParaView visualization
template <typename T,
          template <typename U> class FluidDescriptor,
          template <typename U> class ChemDescriptor>
void writeVTK(
    MultiBlockLattice2D<T, FluidDescriptor>& fluidA,
    MultiBlockLattice2D<T, FluidDescriptor>& fluidB,
    MultiBlockLattice2D<T, ChemDescriptor>& chemX,
    MultiBlockLattice2D<T, ChemDescriptor>& chemY,
    plint t)
{
    VtkImageOutput2D<T> vtkOut(createFileName("vtk", t, 8), 1.0);
    vtkOut.writeData<double>(*computeDensity(fluidA), "rhoA");
    vtkOut.writeData<double>(*computeDensity(fluidB), "rhoB");
    vtkOut.writeData<double>(*computeDensity(chemX),  "cX");
    vtkOut.writeData<double>(*computeDensity(chemY),  "cY");
    vtkOut.writeData<double>(*computeVelocityNorm(fluidA), "velNormA");
}

// Save checkpoint of all lattices
template <typename T,
          template <typename U> class FluidDescriptor,
          template <typename U> class ChemDescriptor>
void saveCheckpoint(
    MultiBlockLattice2D<T, FluidDescriptor>& fluidA,
    MultiBlockLattice2D<T, FluidDescriptor>& fluidB,
    MultiBlockLattice2D<T, ChemDescriptor>& chemX,
    MultiBlockLattice2D<T, ChemDescriptor>& chemY,
    plint t)
{
    string dir = global::directories().getOutputDir();
    saveBinaryBlock(fluidA, dir + "checkpoint_fluidA.dat");
    saveBinaryBlock(fluidB, dir + "checkpoint_fluidB.dat");
    saveBinaryBlock(chemX,  dir + "checkpoint_chemX.dat");
    saveBinaryBlock(chemY,  dir + "checkpoint_chemY.dat");
    // Save timestep
    ofstream tsFile((dir + "checkpoint_timestep.dat").c_str());
    tsFile << t << endl;
    tsFile.close();
    pcout << "Checkpoint saved at t=" << t << endl;
}

// ==========================================
// Main
// ==========================================

int main(int argc, char* argv[])
{
    plbInit(&argc, &argv);
    std::filesystem::create_directories("E:/Project_DATA");
    global::directories().setOutputDir("E:/Project_DATA/");

    plint nx = 256;
    plint ny = 256;

    T tauFluid = 1.0;
    T tauChemX = 1.0;
    T tauChemY = 1.0;

    T G = -1.2;  // negative G = attractive interaction for phase separation

    T a     = 0.001;
    T b     = 0.45;
    T eps   = 0.02;
    T dtRxn = 0.1;
    T rhoTh = 0.1;
    plint nSubSteps = 50;   // sub-steps per LBM step for reaction

    T omegaFluid = 1. / tauFluid;
    MultiBlockLattice2D<T, FLUID_DESCRIPTOR> fluidA(nx, ny,
        new ExternalMomentBGKdynamics<T, FLUID_DESCRIPTOR>(omegaFluid));
    MultiBlockLattice2D<T, FLUID_DESCRIPTOR> fluidB(nx, ny,
        new ExternalMomentBGKdynamics<T, FLUID_DESCRIPTOR>(omegaFluid));

    MultiBlockLattice2D<T, CHEM_DESCRIPTOR> chemX(nx, ny,
        new AdvectionDiffusionBGKdynamics<T, CHEM_DESCRIPTOR>(1. / tauChemX));
    MultiBlockLattice2D<T, CHEM_DESCRIPTOR> chemY(nx, ny,
        new AdvectionDiffusionBGKdynamics<T, CHEM_DESCRIPTOR>(1. / tauChemY));

    initializeDroplet<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
        fluidA, fluidB, chemX, chemY, nx, ny);

    // ---- Shan-Chen: integrate ONCE, runs automatically every collideAndStream ----
    //   Must be registered BEFORE initialize() so the processor bootstraps external fields.
    std::vector<MultiBlockLattice2D<T, FLUID_DESCRIPTOR>*> fluids{ &fluidA, &fluidB };
    std::vector<T> constOmegaValues{ omegaFluid, omegaFluid };
    plint processorLevel = 1;
    integrateProcessingFunctional(
        new ShanChenMultiComponentProcessor2D<T, FLUID_DESCRIPTOR>(G, constOmegaValues),
        fluidA.getBoundingBox(),
        fluids, processorLevel);

    // Communicate envelope cells before initialize() triggers the Shan-Chen processor,
    // which reads neighbor data including envelope cells on both lattices.
    fluidA.getBlockCommunicator().duplicateOverlaps(fluidA, modif::staticVariables);
    fluidB.getBlockCommunicator().duplicateOverlaps(fluidB, modif::staticVariables);

    fluidA.initialize();
    fluidB.initialize();
    chemX.initialize();
    chemY.initialize();

    // ---- Reaction processor (applied manually each step) ----
    std::vector<MultiBlock2D*> rxnBlocks;
    rxnBlocks.push_back(&chemX);
    rxnBlocks.push_back(&chemY);
    rxnBlocks.push_back(&fluidA);


    std::vector<MultiBlock2D*> marangoniBlocks;

    marangoniBlocks.push_back(&chemX);
    marangoniBlocks.push_back(&fluidA);
    marangoniBlocks.push_back(&fluidB);

   


    ImageWriter<T> imageWriter("leeloo");

    // Open persistent log file (append mode so restarts don't clobber)
    string logPath = global::directories().getOutputDir() + "log.csv";
    bool logExists = std::filesystem::exists(logPath);
    ofstream logFile(logPath.c_str(), ios::app);
    if (!logExists) {
        logFile << "t,rho_c,rho_e,cX_c,cX_e,M_A,M_B,M_cX,M_cY" << endl;
    }

    plint niter = 1e5;
    plint logInterval        = 100;
    plint imageInterval      = 5000;
    plint vtkInterval        = 10000;
    plint checkpointInterval = 20000;

    // ---- Main loop ----
    for (plint t = 0; t < niter+1; t++)
    {
        // fluidB first (no processor attached), then fluidA (Shan-Chen fires here)
        fluidB.collideAndStream();
        fluidA.collideAndStream();

        // Feed fluid velocity into chem external fields using Palabos processor
        latticeToPassiveAdvDiff(fluidA, chemX, fluidA.getBoundingBox());
        latticeToPassiveAdvDiff(fluidA, chemY, fluidA.getBoundingBox());

        // Apply reaction to both chem lattices simultaneously
        applyProcessingFunctional(
            new ReactionProcessor<T, CHEM_DESCRIPTOR, FLUID_DESCRIPTOR>(
                a, b, eps, dtRxn, rhoTh, nSubSteps),
            chemX.getBoundingBox(),
            rxnBlocks);

        applyProcessingFunctional(
            new ChemicalSurfaceTensionProcessor<
            T, CHEM_DESCRIPTOR, FLUID_DESCRIPTOR>(
                0.5, 0.5, omegaFluid),
            chemX.getBoundingBox(),
            marangoniBlocks
        );

        chemX.collideAndStream();
        chemY.collideAndStream();

        if (t % logInterval == 0) {
            T rhoC = fluidA.get(nx / 2, ny / 2).computeDensity();
            T rhoE = fluidA.get(5, 5).computeDensity();
            T cC   = chemX.get(nx / 2, ny / 2).computeDensity();
            T cE   = chemX.get(5, 5).computeDensity();

            // Global mass conservation check
            T massA  = computeAverageDensity(fluidA) * nx * ny;
            T massB  = computeAverageDensity(fluidB) * nx * ny;
            T massCX = computeAverageDensity(chemX)  * nx * ny;
            T massCY = computeAverageDensity(chemY)  * nx * ny;

            pcout << "t=" << t
                  << " rho_c=" << rhoC << " rho_e=" << rhoE
                  << " cX_c=" << cC   << " cX_e=" << cE
                  << " | M_A=" << massA << " M_B=" << massB
                  << " M_cX=" << massCX << " M_cY=" << massCY << endl;

            // Persist to CSV log
            logFile << t
                    << "," << rhoC << "," << rhoE
                    << "," << cC   << "," << cE
                    << "," << massA << "," << massB
                    << "," << massCX << "," << massCY << endl;
        }

        if (t % imageInterval == 0) {
            imageWriter.writeScaledPpm(
                createFileName("fluid", t, 8), *computeDensity(fluidA));
            imageWriter.writeScaledPpm(
                createFileName("fluidB", t, 8), *computeDensity(fluidB));
            imageWriter.writeScaledPpm(
                createFileName("chemX", t, 8), *computeDensity(chemX));
            imageWriter.writeScaledPpm(
                createFileName("chemY", t, 8), *computeDensity(chemY));

            writeRadialProfile<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
                fluidA, fluidB, chemX, chemY, nx, ny,
                createFileName("profile", t, 8) + ".dat");
        }

        if (t % vtkInterval == 0) {
            writeVTK<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
                fluidA, fluidB, chemX, chemY, t);
        }

        if (t % checkpointInterval == 0 && t > 0) {
            saveCheckpoint<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
                fluidA, fluidB, chemX, chemY, t);
        }

        if (t == niter) {
            writeDatVelocity<T, FLUID_DESCRIPTOR>(
                fluidA, fluidB, nx, ny,
                createFileName("velocity", t, 8) + ".dat");
            writeDatAllFields<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
                fluidA, fluidB, chemX, chemY, nx, ny,
                createFileName("fields", t, 8) + ".dat");
            saveCheckpoint<T, FLUID_DESCRIPTOR, CHEM_DESCRIPTOR>(
                fluidA, fluidB, chemX, chemY, t);
        }
    }

    logFile.close();
}   