//  SW4 LICENSE
// # ----------------------------------------------------------------------
// # SW4 - Seismic Waves, 4th order
// # ----------------------------------------------------------------------
// # Copyright (c) 2013, Lawrence Livermore National Security, LLC.
// # Produced at the Lawrence Livermore National Laboratory.
// #
// # Written by:
// # N. Anders Petersson (petersson1@llnl.gov)
// # Bjorn Sjogreen      (sjogreen2@llnl.gov)
// #
// # LLNL-CODE-643337
// #
// # All rights reserved.
// #
// # This file is part of SW4, Version: 1.0
// #
// # Please also read LICENCE.txt, which contains "Our Notice and GNU General
// Public License"
// #
// # This program is free software; you can redistribute it and/or modify
// # it under the terms of the GNU General Public License (as published by
// # the Free Software Foundation) version 2, dated June 1991.
// #
// # This program is distributed in the hope that it will be useful, but
// # WITHOUT ANY WARRANTY; without even the IMPLIED WARRANTY OF
// # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the terms and
// # conditions of the GNU General Public License for more details.
// #
// # You should have received a copy of the GNU General Public License
// # along with this program; if not, write to the Free Software
// # Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307, USA
#include <fcntl.h>
#include <unistd.h>

#include <cstring>
#include <ctime>

#include "ESSI3D.h"
#include "ESSI3DHDF5.h"
#include "EW.h"
#include "Require.h"
#include "mpi.h"

int ESSI3D::mPreceedZeros = 0;
int ESSI3D::mNumberOfTimeSteps = -1;

ESSI3D* ESSI3D::nil = static_cast<ESSI3D*>(0);

//-----------------------------------------------------------------------
ESSI3D::ESSI3D(EW* a_ew, const std::string& filePrefix, int dumpInterval,
               int bufferInterval, float_sw4 coordBox[6], float_sw4 depth,
               int precision, int compressionMode, double compressionPar)
    : mEW(a_ew),
      mFilePrefix(filePrefix),
      mFileName(""),
      m_isDefinedMPIWriters(false),
      m_memallocated(false),
      m_fileOpen(false),
      m_hdf5_time(0),
      m_cycle(-1),
      m_dumpInterval(-1),
      m_bufferInterval(1),
      m_nbufstep(0),
      mDepth(depth),
      m_precision(precision),
      m_compressionMode(compressionMode),
      m_compressionPar(compressionPar),
      m_nblocks(0) {
  // volimage subdomain x,y corner coordinates
  for (int d = 0; d < 2 * 2; d++) mCoordBox[d] = coordBox[d];

  set_dump_interval(dumpInterval);
  set_buffer_interval(bufferInterval);

  MPI_Comm_rank(a_ew->m_cartesian_communicator, &m_rank);
}

//-----------------------------------------------------------------------
ESSI3D::~ESSI3D() {
  if (m_memallocated) {
    for (int m = 0; m < m_nblocks; m++) {  // [ESSI-6] per block
      if (m_precision == 4) {
        for (int i = 0; i < 3; i++) delete[] m_floatField[m][i];
        delete[] m_floatField[m];
      } else if (m_precision == 8) {
        for (int i = 0; i < 3; i++) delete[] m_doubleField[m][i];
        delete[] m_doubleField[m];
      }
    }
  }

  for (size_t m = 0; m < m_hdf5helper.size(); m++) delete m_hdf5helper[m];
}

//-----------------------------------------------------------------------
void ESSI3D::set_ntimestep(int ntimestep) {
  m_ntimestep = ntimestep;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_restart(bool is_restart) {
  m_isRestart = is_restart;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_dump_interval(int a_dumpInterval) {
  if (a_dumpInterval > 0) m_dumpInterval = a_dumpInterval;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::set_buffer_interval(int a_bufferInterval) {
  if (a_bufferInterval > 0) m_bufferInterval = a_bufferInterval;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::setup() {
  bool debug = false;
  /* debug = true; */

  const int gtop = mEW->mNumberOfGrids - 1;  // top grid, always block 0

  // [ESSI-6] Blocks: the top grid, then each grid below it whose first row
  //   (the refinement interface) lies above 'depth' by more than 1e-6*h.
  //   With topography only the top grid is written, as before.
  m_blockGrid.assign(1, gtop);
  if (!mEW->topographyExists()) {
    for (int g = gtop - 1; g >= 0; g--) {
      if (mDepth > mEW->m_zmin[g] + 1e-6 * mEW->mGridSize[g])
        m_blockGrid.push_back(g);
      else
        break;
    }
  } else if (gtop > 0 && m_rank == 0 &&
             (int)ceil(mDepth / mEW->mGridSize[gtop]) + 1 >
                 mEW->m_kEndInt[gtop]) {
    cout << "Note: ssioutput with topography writes the top grid only; depth="
         << mDepth << " is clipped to its last row" << endl;
  }
  m_nblocks = m_blockGrid.size();
  mWindow.resize(m_nblocks);
  mGlobalDims.resize(m_nblocks);
  m_ihavearray.assign(m_nblocks, true);  // gets negated if we don't, below
  m_floatField.assign(m_nblocks, (float**)NULL);
  m_doubleField.assign(m_nblocks, (double**)NULL);

  // [ESSI-6] Horizontal window: snapped outward on the COARSEST written grid
  //   and mapped to finer grids by i_fine = 2*(i_coarse-1)+1 per level, so all
  //   blocks cover the same x,y extent. Top grid only: same as before.
  const int gc = m_blockGrid[m_nblocks - 1];
  int cWin[4];
  for (int dim = 0; dim < 2; dim++)  // i,j dims only
  {
    int boxStart = (int)floor(mCoordBox[2 * dim] / mEW->mGridSize[gc]) + 1;
    int boxEnd = (int)ceil(mCoordBox[2 * dim + 1] / mEW->mGridSize[gc]) + 1;
    // Bound it into valid indices
    int indexMax = (dim == 0) ? mEW->m_global_nx[gc] : mEW->m_global_ny[gc];
    cWin[2 * dim] = max(1, min(boxStart, indexMax));
    cWin[2 * dim + 1] = max(1, min(boxEnd, indexMax));
  }

  for (int m = 0; m < m_nblocks; m++) {
    const int g = m_blockGrid[m];
    const int nlev = m_nblocks - 1 - m;  // refinement levels above coarsest
    for (int dim = 0; dim < 2; dim++)    // i,j dims only
    {
      int lo = cWin[2 * dim], hi = cWin[2 * dim + 1];
      for (int l = 0; l < nlev; l++) {
        lo = 2 * (lo - 1) + 1;
        hi = 2 * (hi - 1) + 1;
      }
      mGlobalDims[m][2 * dim] = lo;
      mGlobalDims[m][2 * dim + 1] = hi;
      int ixStart = (dim == 0) ? mEW->m_iStartInt[g] : mEW->m_jStartInt[g];
      int ixEnd = (dim == 0) ? mEW->m_iEndInt[g] : mEW->m_jEndInt[g];
      // Check if the output box indices intersect with this proc's
      if (m_ihavearray[m] && (lo <= ixEnd) && (hi >= ixStart)) {
        mWindow[m][2 * dim] = max(ixStart, min(lo, ixEnd));
        mWindow[m][2 * dim + 1] = max(ixStart, min(hi, ixEnd));
      } else {
        m_ihavearray[m] = false;
      }
    }

    // [ESSI-6] k range: all rows except in the last block, where the last row
    //   is the first one at or below depth (same rounding as before; ztop = 0
    //   for the top grid, the interface depth for the blocks below).
    mGlobalDims[m][4] = mEW->m_kStartInt[g];
    if (m < m_nblocks - 1)
      mGlobalDims[m][5] = mEW->m_kEndInt[g];
    else {
      double ztop = (m == 0) ? 0.0 : mEW->m_zmin[g];
      int kmax = (int)ceil((mDepth - ztop) / mEW->mGridSize[g]) + 1;
      mGlobalDims[m][5] = min(kmax, mEW->m_kEndInt[g]);
    }
    if (m_ihavearray[m]) {
      mWindow[m][4] = mGlobalDims[m][4];
      mWindow[m][5] = mGlobalDims[m][5];
    } else {
      for (int dim = 0; dim < 3; dim++) {
        mWindow[m][2 * dim] = 0;
        mWindow[m][2 * dim + 1] = -1;
      }
    }

    // [ESSI-6] one line per written block
    if (m_rank == 0) {
      const double h = mEW->mGridSize[g];
      const double z0 = (m == 0) ? 0.0 : mEW->m_zmin[g];
      printf(
          "ssioutput %s block %d: sw4 grid %d, h=%g, i=[%d,%d] j=[%d,%d] "
          "k=[%d,%d], x=[%g,%g] y=[%g,%g] z=[%g,%g]%s\n",
          mFilePrefix.c_str(), m, g, h, mGlobalDims[m][0], mGlobalDims[m][1],
          mGlobalDims[m][2], mGlobalDims[m][3], mGlobalDims[m][4],
          mGlobalDims[m][5], (mGlobalDims[m][0] - 1) * h,
          (mGlobalDims[m][1] - 1) * h, (mGlobalDims[m][2] - 1) * h,
          (mGlobalDims[m][3] - 1) * h, z0 + (mGlobalDims[m][4] - 1) * h,
          z0 + (mGlobalDims[m][5] - 1) * h,
          mEW->topographyExists() ? " (curvilinear, nominal z)" : "");
      fflush(stdout);
    }

    if (debug)
      cout << "ESSI3D rank: " << m_rank << ", block " << m
           << ", local index range: i=(" << mWindow[m][0] << " , "
           << mWindow[m][1] << "), j=(" << mWindow[m][2] << " , "
           << mWindow[m][3] << "), k=(" << mWindow[m][4] << " , "
           << mWindow[m][5] << ")" << endl;

    size_t npts = 1;
    if (m_ihavearray[m]) {
      npts = ((size_t)(mWindow[m][1] - mWindow[m][0]) + 1) *
             ((mWindow[m][3] - mWindow[m][2]) + 1) *
             ((mWindow[m][5] - mWindow[m][4]) + 1);
      npts *= m_bufferInterval;
    }
    if (m_precision == 4) {
      m_floatField[m] = new float*[3];
      for (int i = 0; i < 3; i++) m_floatField[m][i] = new float[npts];
    } else if (m_precision == 8) {
      m_doubleField[m] = new double*[3];
      for (int i = 0; i < 3; i++) m_doubleField[m][i] = new double[npts];
    }
  }
  m_memallocated = true;
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::define_pio() { return; }

//-----------------------------------------------------------------------
void ESSI3D::setSteps(int a_steps) {
  mNumberOfTimeSteps = a_steps;
  char buffer[50];
  mPreceedZeros = snprintf(buffer, 50, "%d", a_steps);
  return;
}

//-----------------------------------------------------------------------
double ESSI3D::getHDF5Timings() {
  return m_hdf5_time;  // Note just for this rank & file instance
}

//-----------------------------------------------------------------------
void ESSI3D::update_image(int a_cycle, float_sw4 a_time, float_sw4 a_dt,
                          vector<Sarray>& a_U, std::string& a_path,
                          Sarray& a_Z) {
#ifdef USE_HDF5
  int o_cycle = a_cycle;
  double hdf5_time = MPI_Wtime();
  if (!m_fileOpen)  // must be first call, open file and write
    open_vel_file(a_cycle, a_path, a_time, a_Z);

  if (m_dumpInterval != -1) {
    // [ESSI-3] BUG FIX: the last time step used to be written even when it was
    //   not a multiple of the dump interval. a_cycle/m_dumpInterval then gave the
    //   index of the previous stored sample, which was overwritten with the
    //   solution at a later time. Now only multiples of the interval are stored;
    //   the last step still closes the file.
    if (a_cycle % m_dumpInterval != 0) {
      if (o_cycle == mNumberOfTimeSteps)  // last time step
        close_vel_file();
      return;
    }
    a_cycle /= m_dumpInterval;
  }

  write_image_hdf5(a_cycle, a_path, a_time, a_U);

  if (o_cycle == mNumberOfTimeSteps)  // last time step
    close_vel_file();

  m_hdf5_time += (MPI_Wtime() - hdf5_time);
#else
  if (m_rank == 0)
    std::cout << "Using SSI output but SW4 is not compiled with HDF5"
              << std::endl;
#endif
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::force_write_image(float_sw4 a_time, int a_cycle,
                               vector<Sarray>& a_U, std::string& a_path,
                               Sarray& a_Z) {
#ifdef USE_HDF5
  double hdf5_time = MPI_Wtime();
  open_vel_file(a_cycle, a_path, a_time, a_Z);
  write_image_hdf5(a_cycle, a_path, a_time, a_U);
  close_vel_file();
  m_hdf5_time += (MPI_Wtime() - hdf5_time);
#else
  if (m_rank == 0)
    std::cout << "Using SSI output but SW4 is not compiled with HDF5"
              << std::endl;
#endif
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::compute_image(Sarray& a_A, int a_comp, int cycle, int a_block) {
  const int m = a_block;  // [ESSI-6] output block, grid m_blockGrid[m]
  int g = m_blockGrid[m];
  const std::array<int, 6>& mWindow = this->mWindow[m];  // alias: loop unchanged

  int il = mEW->m_iStart[g];
  int iu = mEW->m_iEnd[g];
  int jl = mEW->m_jStart[g];
  int ju = mEW->m_jEnd[g];
  int kl = mEW->m_kStart[g];
  int ku = mEW->m_kEnd[g];

  // int niw = (mWindow[1]-mWindow[0])+1;
  // int nijw=niw*((mWindow[3]-mWindow[2])+1);
  size_t nkw = (mWindow[5] - mWindow[4]) + 1;
  size_t njkw = nkw * ((mWindow[3] - mWindow[2]) + 1);
  size_t nijkw = njkw * ((mWindow[1] - mWindow[0]) + 1);
  const int c = a_comp + 1;  // a_A array is 1-based
#pragma omp parallel for
  for (int k = mWindow[4]; k <= mWindow[5]; k++)
    for (int j = mWindow[2]; j <= mWindow[3]; j++)
      for (int i = mWindow[0]; i <= mWindow[1]; i++) {
        // HDF5 expects k major, then j, i
        // size_t ind = (i-mWindow[0])+niw*(j-mWindow[2])+nijw*(k-mWindow[4]);
        size_t ind =
            njkw * (i - mWindow[0]) + nkw * (j - mWindow[2]) + (k - mWindow[4]);
        ind += m_nbufstep * nijkw;
        if (m_precision == 4)
          m_floatField[m][a_comp][ind] = (float)a_A(c, i, j, k);
        else if (m_precision == 8)
          m_doubleField[m][a_comp][ind] = (double)a_A(c, i, j, k);
      }

  return;
}

//-----------------------------------------------------------------------
void ESSI3D::compute_file_suffix(int cycle, std::stringstream& fileSuffix) {
  fileSuffix << mFilePrefix << "."
             << "ssi";
  return;
}

//-----------------------------------------------------------------------
void ESSI3D::write_image(int cycle, std::string& path, float_sw4 t,
                         Sarray& a_Z) {
  return;
}

#ifdef USE_HDF5
void ESSI3D::open_vel_file(int a_cycle, std::string& a_path, float_sw4 a_time,
                           Sarray& a_Z) {
  bool debug = false;
  /* debug = true; */
  MPI_Comm comm = mEW->m_cartesian_communicator;

  bool is_root = true;
  int g = mEW->mNumberOfGrids - 1;

  std::stringstream s, fileSuffix;
  compute_file_suffix(a_cycle, fileSuffix);
  if (a_path != ".") s << a_path;
  s << fileSuffix.str();  // string 's' is the file name including path

  // [ESSI-6] one helper per block; block m > 0 writes into group grid_<m>
  for (size_t m = 0; m < m_hdf5helper.size(); m++) delete m_hdf5helper[m];
  m_hdf5helper.assign(m_nblocks, (ESSI3DHDF5*)NULL);
  for (int m = 0; m < m_nblocks; m++) {
    int window[6], global[3];
    for (int d = 0; d < 3; d++) {
      window[2 * d] =
          (m_ihavearray[m]) ? (mWindow[m][2 * d] - mGlobalDims[m][2 * d]) : 0;
      window[2 * d + 1] = (m_ihavearray[m])
                              ? (mWindow[m][2 * d + 1] - mGlobalDims[m][2 * d])
                              : -1;
      global[d] = mGlobalDims[m][2 * d + 1] - mGlobalDims[m][2 * d] + 1;
    }
    std::stringstream group;
    if (m > 0) group << "grid_" << m;
    m_hdf5helper[m] = new ESSI3DHDF5(s.str(), global, window, m_ihavearray[m],
                                     m_precision, group.str());
    m_hdf5helper[m]->set_ihavearray(m_ihavearray[m]);
  }

  if (debug && (m_rank == 0))
    cout << "Create/open hdf5 file: " << m_hdf5helper[0]->filename() << endl;

  double hdf5_time = MPI_Wtime();

  if (m_rank == 0) {
    m_hdf5helper[0]->create_file(m_isRestart, is_root);
    for (int m = 1; m < m_nblocks; m++)
      m_hdf5helper[m]->share_file(*m_hdf5helper[0]);  // [ESSI-6]

    // Write header metadata
    double h = mEW->mGridSize[g];
    double lonlat_origin[2] = {mEW->getLonOrigin(), mEW->getLatOrigin()};
    double origin[3];
    for (int d = 0; d < 3; d++)
      origin[d] = (mGlobalDims[0][2 * d] - 1) * h;  // low end of each range
    double az = mEW->getGridAzimuth();

    // [ESSI-1] BUG FIX: 'timestep' is the spacing of the STORED samples. It was
    //   always the solver dt, so with dumpInterval=k the file claimed samples k
    //   times closer together than they are. m_dumpInterval is -1 when unset,
    //   which means every step (k = 1), so files without dumpInterval or with
    //   dumpInterval=1 are unchanged.
    const int k = (m_dumpInterval > 0) ? m_dumpInterval : 1;
    double dt = mEW->getTimeStep() * k;

    // [ESSI-2] BUG FIX: 'time start' is the time of the first STORED sample.
    //   The file is opened on the first call (cycle a_cycle, time a_time), but
    //   with dumpInterval=k the first sample stored is the first cycle that is a
    //   multiple of k. For k = 1 this is a_time, as before.
    const int first_cycle = ((a_cycle + k - 1) / k) * k;
    double t_first = a_time + (first_cycle - a_cycle) * mEW->getTimeStep();

    if (!m_isRestart) {
      m_hdf5helper[0]->write_header(h, lonlat_origin, az, origin, a_cycle,
                                    t_first, dt, k);  // [ESSI-1,2,4]

      // [ESSI-7] format version 2: block count, all interface depths
      //   (m_zmin[g] for g below the top grid, shallowest first), and for
      //   each deeper block its spacing, origin (z = interface) and grid g.
      std::vector<double> refzmax;
      for (int gg = mEW->mNumberOfGrids - 2; gg >= 0; gg--)
        refzmax.push_back(mEW->m_zmin[gg]);
      m_hdf5helper[0]->write_multigrid_header(m_nblocks, refzmax);
      for (int m = 1; m < m_nblocks; m++) {
        const int gm = m_blockGrid[m];
        const double hm = mEW->mGridSize[gm];
        double origin_m[3] = {(mGlobalDims[m][0] - 1) * hm,
                              (mGlobalDims[m][2] - 1) * hm,
                              mEW->m_zmin[gm] + (mGlobalDims[m][4] - 1) * hm};
        m_hdf5helper[m]->write_block_header(hm, origin_m, gm);
      }
    }
    if (debug)
      cout << "Creating hdf5 velocity fields..." << endl;
  }

  MPI_Barrier(comm);

  // [ESSI-6] create (or reopen) the datasets of every block with the same
  //   settings; rank 0 closes the file after the last block.
  for (int m = 0; m < m_nblocks; m++) {
    const bool last = (m == m_nblocks - 1);
    if (m_dumpInterval > 0) {
      int nstep = (int)ceil(m_ntimestep / m_dumpInterval);
      if (m_compressionMode > 0)
        m_hdf5helper[m]->init_write_vel(m_isRestart, nstep, m_compressionMode,
                                        m_compressionPar, m_bufferInterval,
                                        last);
      else
        m_hdf5helper[m]->init_write_vel(m_isRestart, nstep, 0, 0.0,
                                        m_bufferInterval, last);
    } else {
      if (m_compressionMode > 0)
        m_hdf5helper[m]->init_write_vel(m_isRestart, m_ntimestep,
                                        m_compressionMode, m_compressionPar,
                                        m_bufferInterval, last);
      else
        m_hdf5helper[m]->init_write_vel(m_isRestart, m_ntimestep, 0, 0.0,
                                        m_bufferInterval, last);
    }
  }

  MPI_Barrier(comm);

  is_root = false;
  m_hdf5helper[0]->create_file(true, is_root);
  for (int m = 1; m < m_nblocks; m++)
    m_hdf5helper[m]->share_file(*m_hdf5helper[0]);  // [ESSI-6]

  m_nbufstep = 0;
  m_fileOpen = true;

  if (!m_isRestart) {
    // Write z coodinates if has topo
    if (mEW->topographyExists()) {
      compute_image(a_Z, 0, 0, 0);  // top grid (block 0) only
      if (m_precision == 4)
        m_hdf5helper[0]->write_topo(m_floatField[0][0]);
      else if (m_precision == 8)
        m_hdf5helper[0]->write_topo(m_doubleField[0][0]);
    }
  }

  m_hdf5_time += (MPI_Wtime() - hdf5_time);

  return;
}

void ESSI3D::finalize_hdf5() {
  if (!m_hdf5helper.empty()) m_hdf5helper[0]->finalize_hdf5();
  return;
}

void ESSI3D::close_vel_file() {
  if (m_fileOpen) {
    m_hdf5helper[0]->close_file();  // [ESSI-6] block 0 owns the shared file
    m_fileOpen = false;
  }
  return;
}

void ESSI3D::write_image_hdf5(int cycle, std::string& path, float_sw4 t,
                              vector<Sarray>& a_U) {
  // [ESSI-6] every block, all with the same buffer position m_nbufstep, so
  //   they are flushed together and the [ESSI-5] last-buffer flush covers all.
  int doWrite = 0;
  bool debug = false;
  /* debug = true; */

  for (int m = 0; m < m_nblocks; m++)
  for (int i = 0; i < 3; i++) {
    const int g = m_blockGrid[m];
    // [ESSI-5] BUG FIX: with dumpInterval unset, m_dumpInterval is -1, so this
    //   was -m_ntimestep and 'cycle == nstep' never held: a partly filled buffer
    //   (bufferInterval > 1, which compression turns on with a default of 100)
    //   was never written at the end of the run, and the last
    //   m_ntimestep % bufferInterval samples stayed at the fill value (0).
    //   Use the effective interval (1 when unset) so the last buffer is flushed.
    const int k = (m_dumpInterval > 0) ? m_dumpInterval : 1;
    int nstep = m_ntimestep / k;   // number of stored samples (integer division)
    compute_image(a_U[g], i, cycle, m);
    if (cycle > 0 &&
        (m_nbufstep == m_bufferInterval - 1 || cycle == nstep)) {
      if (m_precision == 4)
        m_hdf5helper[m]->write_vel((void*)m_floatField[m][i], i, cycle,
                                   m_nbufstep + 1);
      else if (m_precision == 8)
        m_hdf5helper[m]->write_vel((void*)m_doubleField[m][i], i, cycle,
                                   m_nbufstep + 1);

      doWrite++;
    }
  }

  m_nbufstep++;
  m_nbufstep %= m_bufferInterval;

  if (!(doWrite == 3 * m_nblocks || doWrite == 0))
    fprintf(stderr,
            "Error with essioutput write_image_hdf5, not all variables are "
            "written correctly!\n");

  if (doWrite == 3 * m_nblocks) {
    if (debug)
      fprintf(stderr, "Rank %d: write_image_hdf5 cycle=%d/%d, m_nbufstep=%d\n",
              m_rank, cycle, m_ntimestep, m_nbufstep);
    m_nbufstep = 0;
  }
  return;
}
#endif  // ifdef USE_HDF5
