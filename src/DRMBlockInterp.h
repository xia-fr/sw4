//-*-c++-*-
// DRM node motions on several grids (mesh refinement): layout of the nodes of one
// block of a multi-block DRM file, and the stencil that interpolates a node of
// the run from them.
//
// A "block" is one Cartesian grid of the run that wrote the file (block 0 = the
// top grid). Its nodes sit on a lattice of spacing H_b that starts at the DRM
// origin in x and y and at the first row of the block in z:
//
//   I = -lout .. NX+lout,  J = -lout .. NY+lout,  K = 0 .. Kend
//
//   * a block above the bottom block holds side-wall nodes on all of its rows,
//     K = 0 .. Kmax (Kmax = its last row, on the refinement interface below it);
//   * the bottom block holds rows K = 0 .. KZ+lout (KZ = the row of the box
//     bottom) and, besides the side walls, all nodes with K >= KZ-lin+1;
//   * side wall of row K:  I <= c-1 or I >= NX-c+1 or J <= c-1 or J >= NY-c+1,
//     with c = lin, except next to a refinement interface, where the file holds
//     more columns:
//       c = max(lin, Cc) in the Rc rows below the interface at the block's top,
//       c = max(lin, Cf) in the Rf rows above the interface at the block's bottom.
//
// This is the node rule of convert_sw4drm.py. The stencils are built like those
// of DRMInterp.h (n = lin+lout points per direction, at most 8; a direction in
// which the node lies on a lattice plane uses that plane alone), and a stencil
// is only accepted when every node it uses is in the file. Interpolation never
// crosses a refinement interface: each block is interpolated on its own.
//
// Plain C++ without MPI, HDF5 or EW.
#ifndef DRMBLOCKINTERP_H
#define DRMBLOCKINTERP_H

#include "DRMInterp.h"

namespace drminterp {

struct BlockLayout
{
  int NX, NY;       // cells of the DRM box on this block's lattice
  int Kmax;         // last row of the block that can hold nodes (interface row, or KZ+lout)
  int KZ;           // row of the box bottom (bottom block only)
  bool bottom;      // this block holds the box bottom
  bool top;         // this block is the top block (K = 0 is the free surface)
  int lin, lout;    // layers inside / outside the box
  int Cc, Rc;       // columns / rows of the zone below the interface at the block's top
  int Cf, Rf;       // columns / rows of the zone above the interface at the block's bottom
  int npts;

  BlockLayout() : NX(0), NY(0), Kmax(0), KZ(0), bottom(true), top(true), lin(4), lout(0),
                  Cc(0), Rc(0), Cf(0), Rf(0), npts(4) {}

  void setNpts()
  {
    npts = lin + lout;
    if( npts > MAXPTS ) npts = MAXPTS;
  }
  // number of side-wall columns in row K
  int cols( int K ) const
  {
    int c = lin;
    if( !top    && K <= Rc-1      && Cc > c ) c = Cc;
    if( !bottom && K >= Kmax-Rf+1 && Cf > c ) c = Cf;
    return c;
  }
  bool inBottomSlab( int K ) const { return bottom && K >= KZ-lin+1; }
  bool inFile( int I, int J, int K ) const
  {
    if( I < -lout || I > NX+lout || J < -lout || J > NY+lout || K < 0 || K > Kmax )
      return false;
    if( inBottomSlab(K) )
      return true;
    const int c = cols(K);
    return I <= c-1 || I >= NX-c+1 || J <= c-1 || J >= NY-c+1;
  }
  bool valid() const
  {
    return lin >= 4 && lout >= 0 && npts >= 2 && NX+2*lout+1 >= npts && NY+2*lout+1 >= npts &&
           Kmax+1 >= npts;
  }
};

// Are all points first..last of one horizontal direction (N cells) inside the
// side walls of width c?
inline bool allInWalls( int first, int last, int N, int c )
{
  if( c-1 >= N-c )          // the two walls meet
    return true;
  return last <= c-1 || first >= N-c+1;
}

// Is every node of the product stencil in the file?
inline bool stencilInFile( const Stencil1D& sx, const Stencil1D& sy, const Stencil1D& sz,
                           const BlockLayout& L )
{
  const int x0 = sx.start, x1 = sx.start+sx.n-1, y0 = sy.start, y1 = sy.start+sy.n-1;
  if( x0 < -L.lout || x1 > L.NX+L.lout || y0 < -L.lout || y1 > L.NY+L.lout ||
      sz.start < 0 || sz.start+sz.n-1 > L.Kmax )
    return false;
  for( int K = sz.start; K < sz.start+sz.n; K++ )
  {
    if( L.inBottomSlab(K) )
      continue;
    const int c = L.cols(K);
    if( !allInWalls( x0, x1, L.NX, c ) && !allInWalls( y0, y1, L.NY, c ) )
      return false;
  }
  return true;
}

inline void addCandidate( int* cand, int& ncand, int v )
{
  for( int q = 0; q < ncand; q++ )
    if( cand[q] == v ) return;
  cand[ncand++] = v;
}

// Builds the stencil for a node at fractional lattice index (cx,cy,cz) of the block.
//
// Each direction starts from the centered stencil (kept on the lattice). When the
// product is not made of file nodes only, the directions are moved: x and y into a
// side wall (of each width the block has), z into the bottom slab or into the rows
// of a near-interface zone. Of all combinations whose nodes are all in the file
// and that do not extrapolate (the node lies inside the stencil in every
// direction), the one with the smallest total shift is taken.
//
// Returns false when the node cannot be interpolated from the file's nodes.
inline bool buildBlockStencil( double cx, double cy, double cz, const BlockLayout& L, double tol,
                               Stencil1D& sx, Stencil1D& sy, Stencil1D& sz )
{
  const double c[3] = { cx, cy, cz };
  Stencil1D*   s[3] = { &sx, &sy, &sz };
  const int    n    = L.npts;
  const int    lo[3] = { -L.lout, -L.lout, 0 };
  const int    hi[3] = { L.NX+L.lout, L.NY+L.lout, L.Kmax };
  const int    N[2]  = { L.NX, L.NY };

  int cand[3][12], ncand[3] = {0, 0, 0}, center[3];
  for( int d = 0; d < 3; d++ )
  {
    if( c[d] < lo[d] - tol || c[d] > hi[d] + tol )
      return false;
    if( onLattice( c[d], tol ) )
    {
      s[d]->n = 1;
      s[d]->w[0] = 1.0;
      center[d] = static_cast<int>( std::floor(c[d] + 0.5) );
      addCandidate( cand[d], ncand[d], center[d] );
      continue;
    }
    s[d]->n = n;
    center[d] = clampInt( centeredStart( c[d], n ), lo[d], hi[d]-n+1 );
    addCandidate( cand[d], ncand[d], center[d] );
    if( d < 2 )
    {
      const int widths[3] = { L.lin, L.top ? L.lin : ( L.Cc > L.lin ? L.Cc : L.lin ),
                              L.bottom ? L.lin : ( L.Cf > L.lin ? L.Cf : L.lin ) };
      for( int q = 0; q < 3; q++ )
      {
        const int w = widths[q];
        if( w - n >= lo[d] )                 // low wall: points lo .. w-1
          addCandidate( cand[d], ncand[d], clampInt( center[d], lo[d], w-n ) );
        if( N[d]-w+1 <= hi[d]-n+1 )          // high wall: points N-w+1 .. hi
          addCandidate( cand[d], ncand[d], clampInt( center[d], N[d]-w+1, hi[d]-n+1 ) );
      }
    }
    else
    {
      if( L.bottom && L.KZ-L.lin+1 <= hi[2]-n+1 )
        addCandidate( cand[d], ncand[d], clampInt( center[d], L.KZ-L.lin+1, hi[2]-n+1 ) );
      if( !L.top && L.Rc >= n )
        addCandidate( cand[d], ncand[d], clampInt( center[d], 0, L.Rc-n ) );
      if( !L.bottom && L.Rf >= n )
        addCandidate( cand[d], ncand[d], clampInt( center[d], L.Kmax-L.Rf+1, L.Kmax-n+1 ) );
    }
  }

  int best[3] = {0, 0, 0}, bestShift = -1;
  for( int p = 0; p < ncand[0]; p++ )
  for( int q = 0; q < ncand[1]; q++ )
  for( int r = 0; r < ncand[2]; r++ )
  {
    const int shift = std::abs(cand[0][p]-center[0]) + std::abs(cand[1][q]-center[1]) +
                      std::abs(cand[2][r]-center[2]);
    if( bestShift >= 0 && shift >= bestShift )
      continue;
    sx.start = cand[0][p];  sy.start = cand[1][q];  sz.start = cand[2][r];
    // never extrapolate: the node must lie between the first and last point of every direction
    bool spans = true;
    for( int d = 0; d < 3; d++ )
      if( s[d]->n > 1 && ( s[d]->start > c[d] + tol || s[d]->start + s[d]->n - 1 < c[d] - tol ) )
        spans = false;
    if( spans && stencilInFile( sx, sy, sz, L ) )
    {
      best[0] = cand[0][p];  best[1] = cand[1][q];  best[2] = cand[2][r];
      bestShift = shift;
    }
  }
  if( bestShift < 0 )
    return false;
  for( int d = 0; d < 3; d++ )
  {
    s[d]->start = best[d];
    if( s[d]->n > 1 )
      lagrangeWeights( c[d], best[d], s[d]->n, s[d]->w );
  }
  return true;
}

} // namespace drminterp

#endif
