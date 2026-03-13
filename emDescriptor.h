#ifndef EM_DESCRIPTOR_H
#define EM_DESCRIPTOR_H

/**
 * emDescriptor.h
 *
 * We use Palabos's BUILT-IN D3Q7 descriptor directly.
 * It lives in:
 *   palabos3D.h  →  plb::descriptors::D3Q7Descriptor<T>
 *
 * D3Q7 velocity set (from Palabos nearestNeighborLattices3D.h):
 *   i=0 : ( 0, 0, 0)  rest
 *   i=1 : (+1, 0, 0)
 *   i=2 : (-1, 0, 0)
 *   i=3 : ( 0,+1, 0)
 *   i=4 : ( 0,-1, 0)
 *   i=5 : ( 0, 0,+1)
 *   i=6 : ( 0, 0,-1)
 *
 * For TMz 2D EM (z-invariant), we run a 3D domain with Nz=1.
 * Fields: Ez (z-polarised E), Hx, Hy (in-plane H).
 * Three coupled MultiBlockLattice3D, one per field component.
 *
 * External scalars (2 slots per cell, for inter-lattice coupling):
 *   eLat  cell: [0]=Hx, [1]=Hy
 *   hxLat cell: [0]=Ez, [1]=0
 *   hyLat cell: [0]=Ez, [1]=0
 *
 * Palabos D3Q7Descriptor already has ExternalField support.
 * We need 2 external scalars → use D3Q7WithExternalScalarDescriptor
 * defined below, or wrap D3Q7 with a custom external field struct.
 *
 * SIMPLEST APPROACH: define our own descriptor wrapping D3Q7 base
 * with 2 external scalar slots.
 */

#include "palabos3D.h"
#include "palabos3D.hh"

namespace plb {
namespace descriptors {

/* ---------------------------------------------------------------
 * External field: 2 scalar slots for inter-lattice coupling
 * --------------------------------------------------------------- */
struct EMExternalField {
    static const int numScalars    = 2;
    static const int numSpecies    = 0;
    static const int forceBeginsAt = 0;
    static const int sizeOfForce   = 0;
};

/* ---------------------------------------------------------------
 * D3Q7EM descriptor
 * Inherits the D3Q7 velocity set / weights from the templated
 * D3Q7DescriptorBase<T> and adds 2 external scalar slots.
 * --------------------------------------------------------------- */
template <typename T>
struct D3Q7EMDescriptor : public D3Q7DescriptorBase<T> {
    typedef D3Q7DescriptorBase<T> BaseDescriptor;
    typedef EMExternalField ExternalField;
    static const char name[];
};

template <typename T>
const char D3Q7EMDescriptor<T>::name[] = "D3Q7EM";

} // namespace descriptors
} // namespace plb

#endif // EM_DESCRIPTOR_H
