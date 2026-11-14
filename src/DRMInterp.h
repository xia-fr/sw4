//-*-c++-*-
// [SW-14] Spatial interpolation of DRM node motions.
// [SW-22] CHANGED: generalized from 4 layers / 4-point cubic to a file with any
//         number of layers inside and outside the DRM box, and n-point stencils.
//
// Used by EW::readDRMHDF5_data when the grid spacing given on the DRM command
// line (h=) differs from the spacing of the nodes in the DRM node motion file.
//
// TWO SHELLS, NOT TO BE CONFUSED:
//
//  * The DRM shell of the SW4 run. Always 4 layers of grid points on the four
//    sides and the bottom of the DRM box, counted inwards from the box faces.
//    This is where SW4 prescribes the motions; it never changes.
//
//  * The shell of nodes in the file, on a lattice with spacing H. It has
//    'lin' layers inside the box (lin >= 4, counted from each face inwards,
//    the first one on the face) and 'lout' layers outside it. The layers
//    beyond the first 4, and all the outside ones, are only there to give the
//    interpolation more data ("auxiliary" layers).
//
// In file lattice indices (I,J,K), box face to box face is I = 0..NX,
// J = 0..NY, K = 0..NZ (K = 0 is the free surface). The lattice extends to
//
//     -lout <= I <= NX+lout,   -lout <= J <= NY+lout,   0 <= K <= NZ+lout
//
// (nothing above the free surface), and the file holds the points with
//
//     I <= lin-1  or  I >= NX-lin+1  or  J <= lin-1  or  J >= NY-lin+1
//                                    or  K >= NZ-lin+1
//
// A node of the SW4 run at fractional lattice index (cx,cy,cz) is interpolated
// with a tensor product of 1-D Lagrange polynomials through n points per
// direction, n = min(lin+lout, 8): 4 points (cubic) for the plain 4-layer file,
// 6 points (quintic) for 5 layers inside + 1 outside, 8 for 6 + 2. The error is
// O(H^n).
//
// Everything here is plain C++ without MPI, HDF5 or EW, so that it can be
// compiled and tested on its own.
#ifndef DRMINTERP_H
#define DRMINTERP_H

#include <cmath>
#include <cstdlib>

namespace drminterp {

const int MAXPTS = 8;   // most points per direction

// Layout of the nodes in the file.
struct Layout
{
  int NX, NY, NZ;   // cells of the DRM box on the file lattice
  int lin, lout;    // layers inside / outside the box
  int npts;         // stencil points per direction

  Layout( int a_NX, int a_NY, int a_NZ, int a_lin = 4, int a_lout = 0 ) :
    NX(a_NX), NY(a_NY), NZ(a_NZ), lin(a_lin), lout(a_lout)
  {
    npts = lin + lout;
    if( npts > MAXPTS ) npts = MAXPTS;
  }
  // first and last lattice index in direction d (0 = x, 1 = y, 2 = z)
  int lo( int d ) const { return d < 2 ? -lout : 0; }
  int hi( int d ) const { return (d == 0 ? NX : d == 1 ? NY : NZ) + lout; }
  int N( int d )  const { return d == 0 ? NX : d == 1 ? NY : NZ; }
  // Is lattice point (I,J,K) a node of the file?
  bool inFile( int I, int J, int K ) const
  {
    if( I < lo(0) || I > hi(0) || J < lo(1) || J > hi(1) || K < lo(2) || K > hi(2) )
      return false;
    return I <= lin-1 || I >= NX-lin+1 || J <= lin-1 || J >= NY-lin+1 || K >= NZ-lin+1;
  }
  // Is there room for the stencil in every direction?
  bool valid() const
  {
    if( lin < 4 || lout < 0 || npts < 2 )
      return false;
    for( int d = 0; d < 3; d++ )
      if( hi(d) - lo(d) + 1 < npts )
        return false;
    return true;
  }
};

// Is box node (a,b,c) one of the 4 layers of the DRM shell? NX, NY, NZ are the
// cells of the box on the lattice the node is given on. This is the test for the
// "main" layers, both for the grid points of the SW4 run and for picking the
// main layers out of a file that also has auxiliary ones.
inline bool inDRMShell( int a, int b, int c, int NX, int NY, int NZ )
{
  if( a < 0 || a > NX || b < 0 || b > NY || c < 0 || c > NZ )
    return false;
  return a <= 3 || a >= NX-3 || b <= 3 || b >= NY-3 || c >= NZ-3;
}

// Points used in one direction: lattice indices start .. start+n-1, weights w[0..n-1].
// n = 1 (the node is on a lattice plane; w[0] = 1) or n = Layout::npts.
struct Stencil1D
{
  int    start;
  int    n;
  double w[MAXPTS];
};

// A node counts as "on the lattice" in one direction when its fractional index
// is within tol of a whole number (same test as convert_sw4drm.py, [PY-6]).
inline bool onLattice( double c, double tol )
{
  return std::fabs( c - std::floor(c + 0.5) ) <= tol;
}

// Lagrange weights for the n points start..start+n-1, evaluated at index c.
inline void lagrangeWeights( double c, int start, int n, double* w )
{
  for( int p = 0; p < n; p++ )
  {
    double v = 1.0;
    for( int q = 0; q < n; q++ )
      if( q != p )
        v *= ( c - (start+q) ) / static_cast<double>( p - q );
    w[p] = v;
  }
}

// First point of the centered n-point stencil. For even n the node lies in the
// middle interval (n/2 points on either side).
inline int centeredStart( double c, int n )
{
  if( n % 2 == 0 )
    return static_cast<int>( std::floor(c) ) - (n/2 - 1);
  return static_cast<int>( std::floor(c + 0.5) ) - (n-1)/2;
}

inline int clampInt( int v, int lo, int hi ) { return v < lo ? lo : ( v > hi ? hi : v ); }

// Builds the stencil for a node at fractional lattice index (cx,cy,cz).
//
// The product stencil sx x sy x sz may only use nodes of the file. It is certain
// to do so when, in at least one direction, all of its points lie inside one
// slab of the file's shell (the 'lin' inside layers plus the 'lout' outside
// layers of one face); the other two directions can then use any points of the
// lattice. So:
//
//   1. Each direction gets the centered stencil, shifted where needed to stay
//      on the lattice (at the free surface, and at the outer edge of the
//      outside layers).
//   2. If that does not put the product inside the file's shell, one direction
//      in which the node itself lies within a slab is moved into that slab
//      (the one that needs the smallest shift).
//
// When npts = lin+lout, a stencil inside a slab is all of its layers: one
// polynomial across the whole slab, which is the best the data allows there.
//
// Returns false when the node cannot be interpolated from the file's nodes: it
// is off the lattice's extent, or deeper inside the box than the file's layers.
inline bool buildStencil( double cx, double cy, double cz, const Layout& L, double tol,
                          Stencil1D& sx, Stencil1D& sy, Stencil1D& sz )
{
  const double c[3] = { cx, cy, cz };
  Stencil1D*   s[3] = { &sx, &sy, &sz };
  const int    n    = L.npts;

  for( int d = 0; d < 3; d++ )
  {
    if( c[d] < L.lo(d) - tol || c[d] > L.hi(d) + tol )
      return false;
    if( onLattice( c[d], tol ) )
    {
      s[d]->start = static_cast<int>( std::floor(c[d] + 0.5) );
      s[d]->n     = 1;
      s[d]->w[0]  = 1.0;
    }
    else
    {
      s[d]->start = clampInt( centeredStart( c[d], n ), L.lo(d), L.hi(d) - n + 1 );
      s[d]->n     = n;
      lagrangeWeights( c[d], s[d]->start, n, s[d]->w );
    }
  }

  // Slabs of direction d: low = lo(d) .. lin-1 (x and y only: K = 0 is the free
  // surface, not a face of the shell), high = N(d)-lin+1 .. hi(d).
  bool inside = false;
  for( int d = 0; d < 3 && !inside; d++ )
  {
    const int first = s[d]->start, last = s[d]->start + s[d]->n - 1;
    if( d < 2 && last <= L.lin-1 )        inside = true;
    if( first >= L.N(d) - L.lin + 1 )     inside = true;
  }
  if( inside )
    return true;

  // Move one direction into a slab. Only directions that are off the lattice can
  // be moved, and only when the node itself lies within that slab.
  int bestDir = -1, bestStart = 0, bestShift = 0;
  for( int d = 0; d < 3; d++ )
  {
    if( s[d]->n == 1 )
      continue;
    int cand[2], ncand = 0;
    if( d < 2 && c[d] <= L.lin - 1 + tol )           // low slab
      cand[ncand++] = clampInt( s[d]->start, L.lo(d), L.lin - n );
    if( c[d] >= L.N(d) - L.lin + 1 - tol )           // high slab
      cand[ncand++] = clampInt( s[d]->start, L.N(d) - L.lin + 1, L.hi(d) - n + 1 );
    for( int q = 0; q < ncand; q++ )
    {
      int shift = std::abs( cand[q] - s[d]->start );
      if( bestDir < 0 || shift < bestShift )
      {
        bestDir = d;  bestStart = cand[q];  bestShift = shift;
      }
    }
  }
  if( bestDir < 0 )
    return false;
  s[bestDir]->start = bestStart;
  lagrangeWeights( c[bestDir], bestStart, n, s[bestDir]->w );
  return true;
}

} // namespace drminterp

#endif
