/**
 * emScattering.cpp  –  FDTD EM scattering using Palabos D3Q7 lattices
 *
 * Paper: "Lattice Boltzmann method for electromagnetic scattering"
 *        (geometry / post-processing kept; dynamics replaced with Yee FDTD)
 *
 * Uses Palabos built-in D3Q7 (palabos3D.h) with:
 *   - MultiBlockLattice3D<T, D3Q7EMDescriptor>  (Nz=1 slab = 2D domain)
 *   - Three coupled lattices: eLat(Ez), hxLat(Hx), hyLat(Hy)
 *   - Field values stored in f[0]; BGK collision NOT used
 *   - Yee FDTD update via FDTDHUpdateProcessor / FDTDEUpdateProcessor
 *   - dt = 0.5 for Courant = 0.5 (well within 2D stability limit 1/sqrt(2))
 *
 * Build:  mkdir build && cd build && cmake .. && make -j$(nproc)
 * Run:    ./example
 */

#include "palabos3D.h"
#include "palabos3D.hh"

#include "emDescriptor.h"
#include "emDynamics.h"
#include "emProcessors.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <memory>
#include <filesystem>
#include <iomanip>

using namespace plb;
using namespace std;

/* ================================================================
 * Type aliases
 *
 * DESCRIPTOR is the uninstantiated template D3Q7EMDescriptor.
 * Palabos needs template<class U> class Descriptor as 2nd argument
 * to MultiBlockLattice3D, Dynamics, processors etc.
 * ================================================================ */
typedef double T;

template<typename U>
using DESCRIPTOR = descriptors::D3Q7EMDescriptor<U>;

static const T pi = T(4) * atan(T(1));

/* ================================================================
 * Simulation parameters
 * ================================================================ */
struct SimParams {
    bool  isPEC;
    T     eps_r, mu_r, E0;
    T     dt;              // FDTD time step (Courant = dt/dx, dx=1)
    T     a_over_lambda;
    plint aDeltax;
    T     L_over_a;
    string outDir;

    // derived
    plint Nx, Ny, Nz;
    T a, lambda, omega, cx, cy;
    plint maxSteps, outputInterval;

    void init() {
        a      = T(aDeltax);
        lambda = a / a_over_lambda;
        omega  = T(2)*pi / lambda;
        plint L = plint(L_over_a * T(aDeltax));
        Nx=L; Ny=L; Nz=1;          // Nz=1: 2D slab using 3D D3Q7
        cx = T(Nx)/T(2);
        cy = T(Ny)/T(2);
        // FDTD needs 1/dt more steps for same physical time
        maxSteps = plint(T(10)*lambda*L_over_a / dt);
        outputInterval = max(plint(1), plint(lambda / dt));
    }

    void print() const {
        pcout << "==============================\n"
              << "  FDTD EM Scattering (Yee)\n"
              << "==============================\n"
              << "Cylinder : " << (isPEC?"PEC":"Dielectric") << "\n"
              << "a/lambda : " << a_over_lambda << "\n"
              << "a   (LU) : " << a      << "\n"
              << "lam (LU) : " << lambda << "\n"
              << "omega    : " << omega  << "\n"
              << "dt (FDTD): " << dt     << "\n"
              << "Courant  : " << dt     << "\n"
              << "Grid     : " << Nx << "x" << Ny << "x" << Nz << "\n"
              << "maxSteps : " << maxSteps << "\n"
              << "==============================\n";
    }
};

/* ================================================================
 * Extract macroscopic field: FDTD stores value directly in f[0].
 * ================================================================ */
unique_ptr<MultiScalarField3D<T>>
getMacroscopic(MultiBlockLattice3D<T,DESCRIPTOR>& lat)
{
    plint Nx=lat.getNx(), Ny=lat.getNy(), Nz=lat.getNz();
    auto field = make_unique<MultiScalarField3D<T>>(Nx,Ny,Nz);
    for (plint x=0; x<Nx; ++x) {
        for (plint y=0; y<Ny; ++y) {
            for (plint z=0; z<Nz; ++z) {
                field->get(x,y,z) = lat.get(x,y,z)[0];
            }
        }
    }
    return field;
}

/* ================================================================
 * VTK output via Palabos VtkImageOutput3D
 * ================================================================ */
void writeVTK(MultiBlockLattice3D<T,DESCRIPTOR>& eLat,
              MultiBlockLattice3D<T,DESCRIPTOR>& hxLat,
              MultiBlockLattice3D<T,DESCRIPTOR>& hyLat,
              const SimParams& p, plint step)
{
    auto Ez = getMacroscopic(eLat);
    auto Hx = getMacroscopic(hxLat);
    auto Hy = getMacroscopic(hyLat);

    ostringstream fname;
    fname << p.outDir << "/field_" << step;
    VtkImageOutput3D<T> vtk(fname.str(), T(1));
    vtk.writeData<float>(*Ez, "Ez_scattered", T(1));
    vtk.writeData<float>(*Hx, "Hx",           T(1));
    vtk.writeData<float>(*Hy, "Hy",           T(1));
}

/* ================================================================
 * Plain-text output for Python (numpy/pandas): x y Ez Hx Hy
 * ================================================================ */
void writeDatSnapshot(MultiBlockLattice3D<T,DESCRIPTOR>& eLat,
                      MultiBlockLattice3D<T,DESCRIPTOR>& hxLat,
                      MultiBlockLattice3D<T,DESCRIPTOR>& hyLat,
                      const SimParams& p, plint step)
{
    auto Ez = getMacroscopic(eLat);
    auto Hx = getMacroscopic(hxLat);
    auto Hy = getMacroscopic(hyLat);

    std::filesystem::path outPath = std::filesystem::path(p.outDir) /
                                    (string("field_") + std::to_string(step) + ".dat");
    std::error_code ec;
    std::filesystem::create_directories(outPath.parent_path(), ec);
    ofstream out(outPath.string().c_str());
    if (!out.is_open()) {
        pcout << "Warning: could not open " << outPath.string() << " for writing\n";
        return;
    }
    out << "x y Ez Hx Hy\n";
    out << std::setprecision(16);
    for (plint y=0; y<p.Ny; ++y) {
        for (plint x=0; x<p.Nx; ++x) {
            out << x << " " << y << " "
                << Ez->get(x,y,0) << " "
                << Hx->get(x,y,0) << " "
                << Hy->get(x,y,0) << "\n";
        }
    }
    pcout << "Wrote: " << outPath.string() << "\n";
}

void writeDatScalar(MultiScalarField3D<T> const& f,
                    const SimParams& p,
                    const string& fileName,
                    const string& valueName)
{
    std::filesystem::path outPath = std::filesystem::path(p.outDir) / fileName;
    std::error_code ec;
    std::filesystem::create_directories(outPath.parent_path(), ec);
    ofstream out(outPath.string().c_str());
    if (!out.is_open()) {
        pcout << "Warning: could not open " << outPath.string() << " for writing\n";
        return;
    }
    out << "x y " << valueName << "\n";
    out << std::setprecision(16);
    for (plint y=0; y<p.Ny; ++y) {
        for (plint x=0; x<p.Nx; ++x) {
            out << x << " " << y << " " << f.get(x,y,0) << "\n";
        }
    }
    pcout << "Wrote: " << outPath.string() << "\n";
}

/* ================================================================
 * Scattering width σ/λ vs angle φ  (Fig. 5)
 * σ/λ = 2π r |Ez_s|² / (E0² λ)
 * ================================================================ */
void writeScatteringWidth(MultiBlockLattice3D<T,DESCRIPTOR>& eLat,
                          const SimParams& p, T r_over_a, plint step)
{
    auto Ez = getMacroscopic(eLat);
    T r = r_over_a * p.a;
    int nPhi = 360;

    ostringstream fname;
    fname << p.outDir << "/sigma_" << int(p.a_over_lambda*100)
          << "_step" << step << ".csv";
    ofstream out(fname.str());
    out << "phi_deg,sigma_over_lambda\n";
    for (int ip=0; ip<nPhi; ++ip) {
        T phi = T(ip)*pi/T(180);
        plint xi = plint(p.cx + r*cos(phi));
        plint yi = plint(p.cy + r*sin(phi));
        xi = max(plint(0), min(p.Nx-1, xi));
        yi = max(plint(0), min(p.Ny-1, yi));
        T es = Ez->get(xi, yi, 0);
        out << ip << "," << T(2)*pi*r*es*es/(p.E0*p.E0*p.lambda) << "\n";
    }
    pcout << "Wrote: " << fname.str() << "\n";
}

/* ================================================================
 * Radiation force via Maxwell stress tensor  (Fig. 6)
 * ================================================================ */
pair<T,T> radiationForce(MultiBlockLattice3D<T,DESCRIPTOR>& eLat,
                         MultiBlockLattice3D<T,DESCRIPTOR>& hxLat,
                         MultiBlockLattice3D<T,DESCRIPTOR>& hyLat,
                         const SimParams& p)
{
    auto Ez = getMacroscopic(eLat);
    auto Hx = getMacroscopic(hxLat);
    auto Hy = getMacroscopic(hyLat);

    int nPhi=3600;
    T dphi = T(2)*pi/T(nPhi);
    T r = p.a + T(2);
    T Fx=T(), Fy=T();
    for (int ip=0; ip<nPhi; ++ip) {
        T phi=T(ip)*dphi;
        T nx=cos(phi), ny=sin(phi);
        plint xi=plint(p.cx+r*nx), yi=plint(p.cy+r*ny);
        xi=max(plint(0),min(p.Nx-1,xi));
        yi=max(plint(0),min(p.Ny-1,yi));
        T ez=Ez->get(xi,yi,0), hx=Hx->get(xi,yi,0), hy=Hy->get(xi,yi,0);
        T Txx=T(0.5)*(hx*hx - hy*hy - ez*ez);
        T Txy=hx*hy;
        T Tyy=T(0.5)*(hy*hy - hx*hx - ez*ez);
        Fx += (Txx*nx + Txy*ny)*r*dphi;
        Fy += (Txy*nx + Tyy*ny)*r*dphi;
    }
    return {Fx, Fy};
}

/* ================================================================
 * MAIN
 * ================================================================ */
int main(int argc, char* argv[]) {

    plbInit(&argc, &argv);

    /* --- Parameters (Tables I-V in paper) --- */
    SimParams p;
    p.isPEC         = true;    // false = dielectric
    p.eps_r         = T(2);
    p.mu_r          = T(1);
    p.E0            = T(1);
    p.dt            = T(0.5);  // Courant=0.5, well within 2D stability limit
    p.a_over_lambda = T(1);    // try 0.05, 0.5, 1, 2, 4
    p.aDeltax       = 25;      // Table III, PEC, a/λ=1
    p.L_over_a      = T(15);   // domain = 15*a = 375 cells each side
    p.outDir        = "output";
    p.init();
    p.print();

    std::error_code ec;
    std::filesystem::create_directories(p.outDir, ec);
    if (ec) {
        pcout << "Warning: could not create output directory '" << p.outDir
              << "': " << ec.message() << "\n";
    }

    global::directories().setOutputDir(p.outDir + "/");

    /* --- Allocate three MultiBlockLattice3D (Nz=1).
     *  BGK collision is never invoked; dynamics object is just a placeholder.
     *  Field values are stored in f[0] and updated by FDTD processors. --- */
    MultiBlockLattice3D<T,DESCRIPTOR> eLat(
        p.Nx, p.Ny, p.Nz,
        new ElectricDynamics<T,DESCRIPTOR>(T(1), T(2)));

    MultiBlockLattice3D<T,DESCRIPTOR> hxLat(
        p.Nx, p.Ny, p.Nz,
        new MagneticXDynamics<T,DESCRIPTOR>(T(1), T(2)));

    MultiBlockLattice3D<T,DESCRIPTOR> hyLat(
        p.Nx, p.Ny, p.Nz,
        new MagneticYDynamics<T,DESCRIPTOR>(T(1), T(2)));

    // Initialize: all fields zero — set f[0]=0 at every cell
    for (plint x=0; x<p.Nx; ++x)
    for (plint y=0; y<p.Ny; ++y) {
        eLat.get(x,y,0)[0]  = T();
        hxLat.get(x,y,0)[0] = T();
        hyLat.get(x,y,0)[0] = T();
    }

    /* --- FDTD domains --- */
    vector<MultiBlockLattice3D<T,DESCRIPTOR>*> lattices;
    lattices.push_back(&eLat);
    lattices.push_back(&hxLat);
    lattices.push_back(&hyLat);

    Box3D fullDomain  = eLat.getBoundingBox();
    // H update: avoid accessing x+1 or y+1 out of range
    Box3D hDomain(0, p.Nx-2, 0, p.Ny-2, 0, 0);
    // E update: interior only; boundaries handled by BCs below
    Box3D eDomain(1, p.Nx-2, 1, p.Ny-2, 0, 0);
    Box3D leftWall  (0,      0,      0,      p.Ny-1, 0, 0);
    Box3D rightWall (p.Nx-1, p.Nx-1, 0,      p.Ny-1, 0, 0);
    Box3D topWall   (0,      p.Nx-1, p.Ny-1, p.Ny-1, 0, 0);
    Box3D bottomWall(0,      p.Nx-1, 0,      0,       0, 0);

    /* --- Time loop variables --- */
    plint currentStep = 0;

    // Time-averaged |Ez|² for scattering width
    MultiScalarField3D<T> Ez2acc(p.Nx, p.Ny, p.Nz);
    setToConstant(Ez2acc, Ez2acc.getBoundingBox(), T(0));
    plint avgCount=0;
    plint avgStart = p.maxSteps - plint(p.lambda / p.dt);

    pcout << "Starting FDTD time loop...\n";

    /* ================================================================
     * Main FDTD time loop  (Yee scheme)
     * Order per step:
     *   1. H update  (reads Ez at t=n, writes Hx/Hy at t=n+1/2)
     *   2. E update  (reads Hx/Hy at t=n+1/2, writes Ez at t=n+1)
     *   3. Hard source at x=0  (overwrite Ez[0,y] = E0*sin(omega*(n+1)*dt))
     *   4. Open ABCs at x=Nx-1, y=0, y=Ny-1  (copy Ez from adjacent)
     *   5. PEC zero inside cylinder (Ez=0 on PEC surface)
     * ================================================================ */
    for (plint step=0; step<=p.maxSteps; ++step) {
        currentStep = step;

        /* 1. H update: domain excludes last column/row so x+1,y+1 are valid */
        applyProcessingFunctional(
            new FDTDHUpdateProcessor<T,DESCRIPTOR>(p.dt),
            hDomain, lattices);

        /* 2. E update: interior only (boundaries handled below) */
        applyProcessingFunctional(
            new FDTDEUpdateProcessor<T,DESCRIPTOR>(
                p.dt,
                p.isPEC ? T(1) : p.eps_r,   // eps inside cylinder
                p.cx, p.cy, p.a),
            eDomain, lattices);

        /* 3. Hard source at left wall (AFTER E update so t=(n+1)*dt) */
        applyProcessingFunctional(
            new LeftBoundaryProcessor<T,DESCRIPTOR>(p.E0, p.omega, p.dt, &currentStep),
            leftWall, lattices);

        /* 4. Open ABCs on three non-source walls */
        applyProcessingFunctional(
            new OpenBoundaryProcessor<T,DESCRIPTOR>(0),
            rightWall, lattices);
        applyProcessingFunctional(
            new OpenBoundaryProcessor<T,DESCRIPTOR>(1),
            topWall, lattices);
        applyProcessingFunctional(
            new OpenBoundaryProcessor<T,DESCRIPTOR>(2),
            bottomWall, lattices);

        /* 5. Zero Ez (and H) inside PEC cylinder */
        if (p.isPEC) {
            applyProcessingFunctional(
                new PECZeroProcessor<T,DESCRIPTOR>(p.cx, p.cy, p.a),
                fullDomain, lattices);
        }

        /* Accumulate |Ez|² (last wave period) */
        if (step >= avgStart) {
            auto Ez = getMacroscopic(eLat);
            for (plint x=0; x<p.Nx; ++x) {
                for (plint y=0; y<p.Ny; ++y) {
                    T v = Ez->get(x,y,0);
                    Ez2acc.get(x,y,0) += v*v;
                }
            }
            ++avgCount;
        }

        /* VTK / DAT snapshot */
        if (step % p.outputInterval == 0) {
            pcout << "Step " << step << "/" << p.maxSteps << "\r" << flush;
            writeVTK(eLat, hxLat, hyLat, p, step);
            if (step % (p.outputInterval*10) == 0 || step == p.maxSteps) {
                writeDatSnapshot(eLat, hxLat, hyLat, p, step);
            }
        }

        /* Abort early on divergence */
        if (step % p.outputInterval == 0 && step > 0) {
            auto Ez = getMacroscopic(eLat);
            bool finite = true;
            for (plint x=0; x<p.Nx && finite; ++x)
                for (plint y=0; y<p.Ny && finite; ++y)
                    if (!std::isfinite(Ez->get(x,y,0))) finite = false;
            if (!finite) {
                pcout << "\nNumerical divergence at step " << step << "\n";
                break;
            }
        }
    }
    pcout << "\nTime loop done.\n";

    /* --- Post-processing --- */

    // RMS field → VTK
    if (avgCount > 0) {
        MultiScalarField3D<T> EzRms(p.Nx, p.Ny, p.Nz);
        for (plint x=0; x<p.Nx; ++x) {
            for (plint y=0; y<p.Ny; ++y) {
                EzRms.get(x,y,0) = sqrt(Ez2acc.get(x,y,0)/T(avgCount));
            }
        }
        VtkImageOutput3D<T> vtk(p.outDir+"/Ez_rms", T(1));
        vtk.writeData<float>(EzRms, "Ez_rms", T(1));
        writeDatScalar(EzRms, p, "Ez_rms.dat", "Ez_rms");
    }

    // Scattering width at r/a=3  (Fig. 5 inset)
    writeScatteringWidth(eLat, p, T(3), p.maxSteps);

    // Radiation force  (Fig. 6)
    auto [Fx, Fy] = radiationForce(eLat, hxLat, hyLat, p);
    T Fx_nd = Fx * p.lambda / (p.E0*p.E0*p.a);
    T Fy_nd = Fy * p.lambda / (p.E0*p.E0*p.a);
    pcout << "Radiation force (non-dim): Fx=" << Fx_nd
          << "  Fy=" << Fy_nd << "\n";
    {
        ofstream fout((p.outDir+"/force.txt").c_str());
        fout << "a_lambda\tFx_nd\tFy_nd\n"
             << p.a_over_lambda << "\t" << Fx_nd << "\t" << Fy_nd << "\n";
    }

    pcout << "Done. Results in: " << p.outDir << "/\n";
    return 0;
}
