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
// # Please also read LICENCE.txt, which contains "Our Notice and GNU General Public License"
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

#include "mpi.h"
#include "EW.h"
#include "Require.h"
#include "nearlyEqual.h"
#include "DRMInterp.h"
#include "DRMBlockInterp.h"   // [SW-14] interpolation of the node motions in space

#ifdef USE_HDF5
  #include "hdf5.h"
#endif

#include <cstring>
#include <iostream>
#include <fstream>
// [DRM-9] added for std::vector / std::min used in readDRMHDF5_data
#include <vector>
#include <algorithm>

#define SQR(x) ((x)*(x))

int computeEndGP( float_sw4 maxval, float_sw4 dh )
{
  // We round up one, so that the end point
  // specified by the user is always included
  // in the domain.  i.e. if z was specified
  // as 15.0, and dh was computed to be 3.33,
  // the number of grid points would be 15.0/3.33 + 1
  // or 5, giving us a new max z = 16.64.
  int pts = 0;
  float_sw4 x = 0.0;
  while (x < maxval && !dbc::nearlyEqual(x, maxval) ){
    x += dh;
    pts++;
  }
  // 1 based indexing
  pts++;
  return pts;
}

// ======================================================================
// [1] DRM loading and setup functions
// ======================================================================

// Processes the DRM command from an input file
//-----------------------------------------------------------------------
void EW::processDRM(char* buffer)
{
#ifdef USE_HDF5
  m_use_DRM = true;
  char dfile[1000];
  bool dfile_set = false;
  bool lon_p_set = false, lat_p_set = false, datum_set = false;
  bool proj_set = false, ellps_set = false;
  bool use_geoprojection = false;
  stringstream proj0;

  double stime, etime;
  stime = MPI_Wtime();

  char* token = strtok(buffer, " \t");
  REQUIRE2(strcmp("DRM", token) == 0, "ERROR: not a DRM...: " << token);
  token = strtok(NULL, " \t");

  if (proc_zero_evzero() )
    cout << endl << "* Processing the DRM command..." << endl;

  // Assume supergrid command has already been processed.
  if( m_sg_damping_order == 6 )
  {
     m_ghost_points = 3;
     m_ppadding = 3;
  }

  while (token != NULL)
  {
    // while there are tokens in the string still
    if (startswith("#", token) || startswith(" ", buffer))
      // Ignore comments
      break;
    if (startswith("file=",token)){
      token += 5;
      strncpy(dfile, token, 1000);
      dfile_set = true;
    } 
    else if( startswith("proj=",token))
    {
      token += 5;
      // accumulate new style string
      proj0 << "+proj=" << token;
      use_geoprojection = true;
      proj_set = true;
    }
    else if( startswith("datum=",token))
    {
      token += 6;
      proj0 << " +datum=" << token;
      use_geoprojection = true;
      datum_set = true;
    }
    else if( startswith("ellps=",token))
    {
      token +=6;
      // accumulate new style string
      proj0 << " +ellps=" << token;
      use_geoprojection = true;
      ellps_set = true;
    }
    else if( startswith("lon_p=",token))
    {
      token += 6;
      proj0 << " +lon_0=" << atof(token);
      use_geoprojection = true;
      lon_p_set=true;
    }
    else if( startswith("lat_p=",token))
    {
      token += 6;
      proj0 << " +lat_0=" << atof(token);
      use_geoprojection = true;
      lat_p_set=true;
    }
    else if( startswith("scale=",token))
    {
      token += 6;
      proj0 << " +scale=" << atof(token);
      use_geoprojection = true;
    }
    // [SW-4] NEW DRM options: sliding time window for the node motions.
    //   window=N  : number of time intervals kept in memory per source (0 = whole series)
    //   overlap=M : extra samples fitted on each side of a window
    else if( startswith("window=",token))
    {
      token += 7;
      m_DRM_window = atoi(token);
      CHECK_INPUT( m_DRM_window == 0 || m_DRM_window >= 8,
                   "ERROR: DRM window must be 0 (whole series) or >= 8, not " << m_DRM_window );
    }
    else if( startswith("overlap=",token))
    {
      token += 8;
      m_DRM_overlap = atoi(token);
      CHECK_INPUT( m_DRM_overlap >= 0, "ERROR: DRM overlap must be >= 0, not " << m_DRM_overlap );
    }
    // [SW-16] NEW DRM option: grid spacing of this run.
    //   h=value : grid spacing of the DRM run. Not given: the node spacing of the
    //             file. When it differs from the node spacing of the file, SW4
    //             generates the DRM nodes of its own grid and interpolates the
    //             node motions onto them, see setupDRMInterp().
    else if( startswith("h=",token))
    {
      token += 2;
      m_DRM_h = atof(token);
      CHECK_INPUT( m_DRM_h > 0, "ERROR: DRM h must be > 0, not " << token );
    }
    // [SW-25] NEW DRM option: frame of the Cartesian positions in this input file.
    //   usebaseframe=true  : x and y on block, image, rec, source, ssioutput, ... lines are
    //                        in the coordinates of the original (base) run and are
    //                        converted when the lines are read
    //   usebaseframe=false : they are in this run's coordinates (default, as before)
    // [SW-26] NEW DRM options: metres per degree of the lat/lon mapping, as on the grid
    //   command. The grid command is ignored in a DRM run, so the values of the original
    //   run's grid line have to be repeated here. They are only used without a projection.
    //   mlat=value : metres per degree of latitude (default 111319.5, as for grid)
    //   mlon=value : metres per degree of longitude, constant over the grid (default: not
    //                constant, mlat*cos(latitude), as for grid)
    else if( startswith("mlat=",token))
    {
      token += 5;
      mMetersPerDegree = atof(token);
      CHECK_INPUT( mMetersPerDegree > 0.0, "ERROR: DRM mlat must be greater than 0, not " << token );
    }
    else if( startswith("mlon=",token))
    {
      token += 5;
      mMetersPerLongitude = atof(token);
      CHECK_INPUT( mMetersPerLongitude > 0.0, "ERROR: DRM mlon must be greater than 0, not " << token );
      mConstMetersPerLongitude = true;
    }
    else if( startswith("usebaseframe=",token))
    {
      token += 13;
      bool on  = strcmp(token,"true")  == 0 || strcmp(token,"1") == 0;
      bool off = strcmp(token,"false") == 0 || strcmp(token,"0") == 0;
      CHECK_INPUT( on || off, "ERROR: DRM usebaseframe must be true or false (or 1 or 0), not " << token );
      m_DRM_useBaseFrame = on;
    }
    else
    {
      badOption("DRM", token);
    }
    token = strtok(NULL, " \t");
  }

  // From the hdf5 file containing the DRM info, we read in:
  // - grid size
  // - original SW4 simulation azimuth
  // - original SW4 simulation origin lon/lat
  // - size of the DRM domain
  // This information in combination with the supergrid is used
  // to construct a grid model around the DRM domain.
  // Grid's (x, y, z, h, lat, lon, az) all read/computed from DRM file.
  float_sw4 x = 0.0, y = 0.0, z = 0.0, h = 0.0;
  float_sw4 x0 = 0.0, y0 = 0.0;
  double lat = 37.0, lon = -118.0; // Default is NTS
  mGeoAz = 0; // default azimuth
  m_DRM_dt = 1.0; // default dt
  if ( dfile_set ){
    // Read in the grid information from the hdf5 file
    readDRMHDF5_grid( dfile, x, y, z, h, x0, y0, lat, lon );
    if ( m_DRM_multi ){   // [SW-31] mesh refinement needs 3 ghost points
      m_ghost_points = 3;
      m_ppadding = 3;
    }

    // [SW-24] NEW: origin of this run's grid in the coordinates of the original run.
    //   The DRM box origin (x0, y0) sits 6h + (supergrid width) inside this run's grid
    //   (see m_DRM_xMin, m_DRM_yMin), so this run's (0, 0) is at (x0-6h-W, y0-6h-W) of
    //   the original run. Kept for material that is given in the original run's
    //   Cartesian coordinates (MaterialPfile, style=cartesian).
    m_DRM_xOffset = x0 - 6*h - m_supergrid_width;
    m_DRM_yOffset = y0 - 6*h - m_supergrid_width;
    if (proc_zero())
      printf("> DRM grid origin in the original run's coordinates: x = %.8g, y = %.8g\n",
             m_DRM_xOffset, m_DRM_yOffset);
    // [SW-25]
    if (proc_zero()){
      if ( m_DRM_useBaseFrame )
        printf("> DRM usebaseframe=true: Cartesian x, y on input lines are read in the original run's\n"
               ">   coordinates; this run's x = x - %.8g, y = y - %.8g. Each converted value is listed\n"
               ">   below. All output and all later messages use this run's coordinates.\n",
               m_DRM_xOffset, m_DRM_yOffset);
      else
        printf("> DRM usebaseframe=false: Cartesian x, y on input lines are in this run's coordinates\n"
               ">   (original run's x - %.8g, y - %.8g)\n", m_DRM_xOffset, m_DRM_yOffset);
    }

    // Compute the correct latitude and longitude of the DRM simulation origin based on
    // the lat/lon of the original SW4 simulation origin,the location of the DRM boundary origin,
    // and the size of the supergrid
    if (use_geoprojection) { // default arguments for proj4 projection
      if (!proj_set){ // Default projection: Universal Transverse Mercator (UTM)
        proj0 << " +proj=utm";
      }
      if (!ellps_set && !datum_set){ // default ellipse
        proj0 << " +ellps=WGS84";
      }
      if (!lon_p_set){ // if lon_p not given, use lon
        proj0 << " +lon_0=" << lon;
      }
      if (!lat_p_set){ // if lat_p not given, use lat
        proj0 << " +lat_0=" << lat;
      }
      // hard code units to be in meters
      proj0 << " +units=m";
    }
    #if !defined(ENABLE_PROJ)
      CHECK_INPUT( !use_geoprojection, "ERROR: need to configure SW4 with proj=yes to use projections "
                  "from the PROJ library (version 6 or later)");
    #endif
    if( use_geoprojection ){
      // 1. Create temporary GeographicProjection using latp and lonp of original full grid
      GeographicProjection* temp_geoproj = new GeographicProjection( lon, lat, proj0.str(), mGeoAz );

      // 2. Compute the DRM simulation grid origin lat and lon using the temporary geoproj object
      //    and set the computed values to mLonOrigin and mLatOrigin.
      //    - The origin of the DRM simulation grid origin is: (x0-6h-(Nsg-1)h, y0-6h-(Nsg-1)h, 0)
      float_sw4 x0_drm, y0_drm;
      x0_drm = m_DRM_xOffset;   // [SW-24] same values as before, now computed once above
      y0_drm = m_DRM_yOffset;
      if ( x0_drm < 0.0 || y0_drm < 0.0){
        cerr << "Warning: x0_drm=" << x0_drm << ", y0_drm=" << y0_drm << endl;
        MPI_Abort( MPI_COMM_WORLD, 1 );
      }
      temp_geoproj->computeGeographicCoord(x0_drm, y0_drm, mLonOrigin, mLatOrigin);

      // 3. Create the global geoprojection object for this simulation
      m_geoproj = new GeographicProjection( mLonOrigin, mLatOrigin, proj0.str(), mGeoAz );
    } else {
      m_geoproj = static_cast<GeographicProjection*>(0);
      mLatOrigin = lat;
      mLonOrigin = lon;
      // [SW-26] CHANGED: without a projection the lon/lat origin is now moved to this run's
      //   grid origin as well, with the same mapping SW4 uses for a grid without a
      //   projection (computeGeographicCoord, with the original origin still set above).
      //   Replaces the Cartesian-only warning of [SW-25].
      //   * With mlon= (constant metres per degree of longitude) the mapping is linear, so
      //     every lat/lon lands exactly where it did in the original run.
      //   * Without mlon= the longitude scale is mlat*cos(latitude of the point), which is
      //     not linear: moving the origin is then only exact along the new origin's
      //     latitude, and the note below says so.
      double lonDRM, latDRM;
      computeGeographicCoord( m_DRM_xOffset, m_DRM_yOffset, lonDRM, latDRM );
      mLatOrigin = latDRM;
      mLonOrigin = lonDRM;
      if (proc_zero()){
        printf("> No projection on the DRM line: lon/lat origin moved from (lat %.8f, lon %.8f) to this\n"
               ">   run's grid origin with mlat = %.8g", lat, lon, mMetersPerDegree);
        if ( mConstMetersPerLongitude )
          printf(", mlon = %.8g.\n", mMetersPerLongitude);
        else
          printf(", mlon = mlat*cos(latitude) (not constant).\n");
        printf(">   mlat and mlon must be those of the original run's grid command (DRM mlat= mlon=).\n");
        if ( !mConstMetersPerLongitude )
          printf("NOTE: without mlon= the lat/lon mapping is not linear, so positions given by lat/lon\n"
                 "   agree with the original run only approximately (exactly along this run's origin\n"
                 "   latitude). If the original grid command had mlon=, give the same value here.\n");
      }
    }
    if (proc_zero())
        printf("> Computed DRM grid origin lat = %.8f, lon = %.8f\n", mLatOrigin, mLonOrigin);
    if (proc_zero())  // [SW-4]
        printf("> DRM time window = %d intervals (0 = whole series), overlap = %d samples\n",
               m_DRM_window, m_DRM_overlap);

    if( mVerbose >= 1 && proc_zero() )
    {
      cout << "\n=== Setup DRM domain boundaries: ===" << endl;
      cout << "x: " << m_DRM_xMin << " to " << m_DRM_xMax << endl;
      cout << "i: " << m_DRM_iMin << " to " << m_DRM_iMax << endl;
      cout << "====================================" << endl;
      cout << "y: " << m_DRM_yMin << " to " << m_DRM_yMax << endl;
      cout << "j: " << m_DRM_jMin << " to " << m_DRM_jMax << endl;
      cout << "====================================" << endl;
      cout << "z: Surface to " << m_DRM_zMax << endl;
      cout << "k: 0 to " << m_DRM_kMax << endl;
      cout << "====================================\n" << endl;
    }

    // Now we do the other parts of constructing the simulation grid
    constructDRMgrid( x, y, z, h, lat, lon );

    // // From the hdf5 file containing the DRM info, we read in:
    // // - 3 component time series for each grid point on the DRM boundary
    // // - the corresponding xyz coordinate of each g.p. on the DRM boundary,
    // //   relative to the DRM boundary origin
    // // Notes:
    // // - relative to this DRM simulation's grid origin, the DRM boundary origin 
    // //   will have the xyz coordinates: ((Nsg-1)*h + 5*h, (Nsg-1)*h + 5*h, 0.0)
    // readDRMHDF5_data( drm_filename );
  } else {
    cerr << "Error: DRM data filepath not set." << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }

  etime = MPI_Wtime();
  if (proc_zero())
    cout << "* Processed DRM command, took " << etime-stime << "seconds.\n" << endl;
  fflush(stdout);
  // end processing DRM input command
#else // if SW4 is not compiled with HDF5
  if (proc_zero())
    cout << "Loading DRM data which requires HDF5, but sw4 is not compiled with HDF5!"<< endl;
#endif
}

// 
//-----------------------------------------------------------------------
void EW::readDRMHDF5_grid(
  char *fname,
  float_sw4 &x, float_sw4 &y, float_sw4 &z, float_sw4 &h,
  float_sw4 &x0, float_sw4 &y0,
  double &lat, double &lon )
{
#ifdef USE_HDF5
  int ret;

  // Setup for parallel n readers
  int world_rank, world_size;
  MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &world_size);
  int nreader = m_nwriters;
  if (nreader <= 0) 
      nreader = 1;
  if (nreader > world_size)
      nreader = world_size;
  
  if ( world_size % nreader != 0){
    printf("Warning: %i processes not evenly divided by %i readers, may run into issues", 
      world_size, nreader);
  }
  if ( world_rank == 0 )
      printf("> Using %i readers to access data\n", nreader);

  int read_color = world_rank % (world_size / nreader) == 0 ? 0 : 1;
  int node_color = world_rank / (world_size / nreader);
  int read_rank, read_size;
  MPI_Comm read_comm, node_comm;
  MPI_Comm_split(MPI_COMM_WORLD, read_color, world_rank, &read_comm);
  MPI_Comm_split(MPI_COMM_WORLD, node_color, world_rank, &node_comm);
  MPI_Comm_rank(MPI_COMM_WORLD, &read_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &read_size);
  // end setup for parallel n readers

  // hid_t := HDF5 library signed integer handle for HDF5 objects
  hid_t fid, fapl, dset;
  string gname;
  double temp_shape[3];

  // Only color 0 reads data, then broadcast to all other processes
  if (read_color == 0) {
    // Open file 'fname'
    fapl = H5Pcreate(H5P_FILE_ACCESS);
    H5Pset_fapl_mpio(fapl, read_comm, MPI_INFO_NULL);
    fid = H5Fopen(fname, H5F_ACC_RDONLY, fapl);

    // Printing diagnostics
    if (fid <= 0) {
      cerr << "DRM HDF5 file " << fname << " not found" << endl;
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
    if ( world_rank == 0 )
      printf("> Opened DRM file '%s'\n", fname);

    // Open groups and read data
    string groupArray[] = {"h", "dt", "grid_az"};
    readDRMHDF5_double( fid, groupArray[0].c_str(), h );
    if ( world_rank == 0 ) 
      printf("> Read %s = %.2f\n", groupArray[0].c_str(), h);

    // [SW-17] NEW: 'h' in the file is the spacing of the nodes in the file. Keep
    //   it, and from here on let h be the grid spacing of this run: the value of
    //   'DRM h=' when given. Everything below that depends on h (supergrid width,
    //   domain size, DRM box indices) then follows the grid of this run.
    m_DRM_hFile = h;
    if ( m_DRM_h > 0 )
      h = m_DRM_h;

    // [SW-23] NEW: how many layers of nodes the file holds inside and outside the
    //   DRM box. Optional datasets: files written before this change have neither,
    //   and hold exactly the 4 layers of the DRM shell (4 inside, 0 outside).
    //   These numbers describe the DATA only. The DRM box (drm_origin, drm_shape),
    //   and with it the grid of this run and its 4-layer DRM shell, do not depend
    //   on them.
    {
      const char* lname[2] = { "layers_in", "layers_out" };
      int* ldst[2] = { &m_DRM_layersIn, &m_DRM_layersOut };
      m_DRM_layersIn = 4;
      m_DRM_layersOut = 0;
      for ( int q = 0; q < 2; q++ )
        if ( H5Lexists( fid, lname[q], H5P_DEFAULT ) > 0 ){
          int v = 0;
          hid_t ld = H5Dopen( fid, lname[q], H5P_DEFAULT );
          ret = H5Dread( ld, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v );
          ASSERT(ret >= 0);
          H5Dclose(ld);
          *ldst[q] = v;
        }
      if ( world_rank == 0 )
        printf("> File holds %d layers of nodes inside the DRM box and %d outside "
               "(the DRM shell of the run is the first 4 inside)\n", m_DRM_layersIn, m_DRM_layersOut);
    }

    // [SW-31] NEW: blocks of the file. A file written from a run with mesh
    //   refinement holds one block of nodes per grid the DRM box reaches (block 0
    //   = the top grid). Optional datasets: a file without 'n_blocks' has one block.
    //   With more than one block, 'h' is the node spacing of the block that holds
    //   the box bottom, which becomes grid 0 (the coarsest grid) of this run.
    m_DRM_nBlocks = 1;
    if ( H5Lexists( fid, "n_blocks", H5P_DEFAULT ) > 0 ){
      hid_t ld = H5Dopen( fid, "n_blocks", H5P_DEFAULT );
      hid_t ls = H5Dget_space( ld );
      if ( H5Sget_simple_extent_npoints( ls ) != 1 ){
        printf("Error: DRM file dataset 'n_blocks' must have one entry\n");
        MPI_Abort( MPI_COMM_WORLD, 1 );
      }
      H5Sclose( ls );
      ret = H5Dread( ld, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &m_DRM_nBlocks );
      ASSERT(ret >= 0);
      H5Dclose(ld);
    }
    if ( m_DRM_nBlocks < 1 || m_DRM_nBlocks > 16 ){
      printf("Error: DRM file has n_blocks = %d\n", m_DRM_nBlocks);
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
    m_DRM_blockH.assign( m_DRM_nBlocks, m_DRM_hFile );
    m_DRM_blockZtop.assign( m_DRM_nBlocks, 0.0 );
    m_DRM_blockLin.assign( m_DRM_nBlocks, m_DRM_layersIn );
    m_DRM_blockLout.assign( m_DRM_nBlocks, m_DRM_layersOut );
    m_DRM_nearFine[0] = m_DRM_nearFine[1] = 0;
    m_DRM_nearCoarse[0] = m_DRM_nearCoarse[1] = 0;
    if ( m_DRM_nBlocks > 1 ){
      const char* dn[2] = { "block_h", "block_ztop" };
      double* dd[2] = { &m_DRM_blockH[0], &m_DRM_blockZtop[0] };
      const char* in[4] = { "block_layers_in", "block_layers_out", "near_fine", "near_coarse" };
      int* id[4] = { &m_DRM_blockLin[0], &m_DRM_blockLout[0], m_DRM_nearFine, m_DRM_nearCoarse };
      const hsize_t ilen[4] = { (hsize_t)m_DRM_nBlocks, (hsize_t)m_DRM_nBlocks, 2, 2 };
      for ( int q = 0; q < 6; q++ ){
        const char* name = q < 2 ? dn[q] : in[q-2];
        const hsize_t want = q < 2 ? (hsize_t)m_DRM_nBlocks : ilen[q-2];
        if ( H5Lexists( fid, name, H5P_DEFAULT ) <= 0 ){
          printf("Error: DRM file has %d blocks but no '%s' dataset\n", m_DRM_nBlocks, name);
          MPI_Abort( MPI_COMM_WORLD, 1 );
        }
        hid_t ld = H5Dopen( fid, name, H5P_DEFAULT );
        hid_t ls = H5Dget_space( ld );
        if ( H5Sget_simple_extent_npoints( ls ) != (hssize_t)want ){
          printf("Error: DRM file dataset '%s' must have %llu entries\n", name, (unsigned long long)want);
          MPI_Abort( MPI_COMM_WORLD, 1 );
        }
        H5Sclose( ls );
        if ( q < 2 )
          ret = H5Dread( ld, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, dd[q] );
        else
          ret = H5Dread( ld, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, id[q-2] );
        ASSERT(ret >= 0);
        H5Dclose(ld);
      }
      // 'h' of the file is the spacing of the block that holds the box bottom
      if ( fabs( m_DRM_blockH[m_DRM_nBlocks-1] - m_DRM_hFile ) > 1e-9*m_DRM_hFile ){
        printf("Error: DRM file has h = %g but its bottom block has node spacing %g\n",
               m_DRM_hFile, m_DRM_blockH[m_DRM_nBlocks-1]);
        MPI_Abort( MPI_COMM_WORLD, 1 );
      }
      if ( world_rank == 0 ){
        printf("> File holds %d blocks of nodes (mesh refinement):\n", m_DRM_nBlocks);
        for ( int bb = 0; bb < m_DRM_nBlocks; bb++ )
          printf(">   block %d: node spacing %g, first row at z = %g, %d layers inside and %d outside\n",
                 bb, m_DRM_blockH[bb], m_DRM_blockZtop[bb], m_DRM_blockLin[bb], m_DRM_blockLout[bb]);
        printf(">   next to a refinement interface: %d columns in the %d rows above it, "
               "%d columns in the %d rows below it\n", m_DRM_nearFine[0], m_DRM_nearFine[1],
               m_DRM_nearCoarse[0], m_DRM_nearCoarse[1]);
      }
    }

    readDRMHDF5_double( fid, groupArray[1].c_str(), m_DRM_dt );
    if ( world_rank == 0 ) 
      printf("> Read %s = %.8f\n", groupArray[1].c_str(), m_DRM_dt);

    readDRMHDF5_double( fid, groupArray[2].c_str(), mGeoAz );
    if ( world_rank == 0 ) 
      printf("> Read %s = %.8f\n", groupArray[2].c_str(), mGeoAz);

    // Read original SW4 simulation grid origin lon/lat
    double templl[2];
    gname = "grid_lon_lat";
    dset = H5Dopen(fid, gname.c_str(), H5P_DEFAULT);
    if (dset < 0) {
      printf("Error with DRM HDF5 file, no '%s' dataset found!\n", gname.c_str()); // [SW-9] BUG FIX: was passing std::string to %s
      MPI_Abort( MPI_COMM_WORLD, 1 );
    } else {
      ret = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &templl);
      ASSERT(ret >= 0);
      H5Dclose(dset);
    }
    lon = templl[0];
    lat = templl[1];
    if ( world_rank == 0 )
        printf("> Read original grid lat = %.8f, lon = %.8f\n", lat, lon);

    // Read DRM boundary origin relative to original SW4 simulation grid
    double temp_orig[3];
    gname = "drm_origin";
    dset = H5Dopen(fid, gname.c_str(), H5P_DEFAULT);
    if (dset < 0) {
      printf("Error with DRM HDF5 file, no '%s' dataset found!\n", gname.c_str()); // [SW-9] BUG FIX: was passing std::string to %s
      MPI_Abort( MPI_COMM_WORLD, 1 );
    } else {
      ret = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &temp_orig);
      ASSERT(ret >= 0);
      H5Dclose(dset);
    }
    x0 = temp_orig[0];
    y0 = temp_orig[1];
    if ( world_rank == 0 )
        printf("> Read DRM origin (x,y,z) = %.2f %.2f %.2f\n", x0, y0, temp_orig[2]);

    // Read DRM boundary shape (ostensibly, in meters with grid spacing h)
    gname = "drm_shape";
    dset = H5Dopen(fid, gname.c_str(), H5P_DEFAULT);
    if (dset < 0) {
      printf("Error with DRM HDF5 file, no '%s' dataset found!\n", gname.c_str()); // [SW-9] BUG FIX: was passing std::string to %s
      MPI_Abort( MPI_COMM_WORLD, 1 );
    } else {
      ret = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &temp_shape);
      ASSERT(ret >= 0);
      H5Dclose(dset);
    }
    if ( world_rank == 0 )
        printf("> Read DRM domain shape (x,y,z) = %.2f %.2f %.2f\n", temp_shape[0], temp_shape[1], temp_shape[2]);

    // Compute x,y,z for DRM simulation grid based on DRM boundary shape and supergrid size
    if ( !m_use_sg_width ){
      m_supergrid_width = (m_sg_gp_thickness-1)*h;
      m_use_sg_width = true;
    }
    x = temp_shape[0] + 2*m_supergrid_width + 12*h;
    y = temp_shape[1] + 2*m_supergrid_width + 12*h;
    z = temp_shape[2] + m_supergrid_width + 6*h;
    if ( world_rank == 0 ) 
        printf("> Computed total simulation grid shape (x,y,z) = %.2f %.2f %.2f\n", x, y, z);
    
    H5Fclose(fid);
  }
  // Broadcast to other processors
  MPI_Bcast(&m_DRM_dt, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&mGeoAz, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_supergrid_width, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_sg_gp_thickness, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_use_sg_width, 1, MPI_CXX_BOOL, 0, node_comm);

  MPI_Bcast(&h, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&lat, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&lon, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&x0, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&y0, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&x, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&y, 1, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&z, 1, MPI_DOUBLE, 0, node_comm);

  MPI_Bcast(&temp_shape, 3, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_DRM_hFile, 1, MPI_DOUBLE, 0, node_comm);   // [SW-17]
  MPI_Bcast(&m_DRM_layersIn, 1, MPI_INT, 0, node_comm);   // [SW-23]
  MPI_Bcast(&m_DRM_layersOut, 1, MPI_INT, 0, node_comm);
  // [SW-31] blocks
  MPI_Bcast(&m_DRM_nBlocks, 1, MPI_INT, 0, node_comm);
  m_DRM_blockH.resize( m_DRM_nBlocks );
  m_DRM_blockZtop.resize( m_DRM_nBlocks );
  m_DRM_blockLin.resize( m_DRM_nBlocks );
  m_DRM_blockLout.resize( m_DRM_nBlocks );
  MPI_Bcast(&m_DRM_blockH[0], m_DRM_nBlocks, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_DRM_blockZtop[0], m_DRM_nBlocks, MPI_DOUBLE, 0, node_comm);
  MPI_Bcast(&m_DRM_blockLin[0], m_DRM_nBlocks, MPI_INT, 0, node_comm);
  MPI_Bcast(&m_DRM_blockLout[0], m_DRM_nBlocks, MPI_INT, 0, node_comm);
  MPI_Bcast(m_DRM_nearFine, 2, MPI_INT, 0, node_comm);
  MPI_Bcast(m_DRM_nearCoarse, 2, MPI_INT, 0, node_comm);
  m_DRM_multi = m_DRM_nBlocks > 1;
  // z of the first row of the grid that holds the box bottom (0 with one block)
  const double ztopBottom = m_DRM_blockZtop[m_DRM_nBlocks-1];

  MPI_Comm_free(&node_comm);
  MPI_Comm_free(&read_comm);

  // ----------------------------------------------------------------------
  // [SW-18] NEW: compare the grid spacing of this run with the node spacing of
  //   the file, and check the DRM box against both. These are the checks
  //   convert_sw4drm.py makes before it interpolates ([PY-10]):
  //   * same relative tolerance (1e-9) to decide whether the spacings differ;
  //   * every box length must be a whole number of h (within 1e-6 cells),
  //     because the box edges are placed on grid points.
  //   Two more are needed here because SW4 only has the 4-layer shell of nodes
  //   in the file, not the whole ESSI volume the script interpolates from:
  //   * the box must also be a whole number of file spacings (its nodes then lie
  //     on a lattice that starts at the box origin);
  //   * the 4 layers of the run's DRM shell reach 3h into the box, so the file's
  //     layers must reach at least that far: 3h <= (layers_in - 1)*h_file. With
  //     the plain 4-layer file this is h <= h_file [SW-23].
  // ----------------------------------------------------------------------
  for ( int d = 0; d < 3; d++ )
    m_DRM_shape[d] = temp_shape[d];
  m_DRM_interp = fabs(h - m_DRM_hFile) > 1e-9*m_DRM_hFile;
  if ( world_rank == 0 ){
    if ( m_DRM_interp )
      printf("> DRM grid spacing h = %g differs from the node spacing of the file, h = %g "
             "(ratio %g); node motions are interpolated in space\n",
             h, m_DRM_hFile, m_DRM_hFile/h);
    else
      printf("> DRM grid spacing h = %g (same as the node spacing of the file%s); "
             "no interpolation in space\n", h, m_DRM_multi ? "'s bottom block" : "");
  }
  {
    const char* dname[3] = {"x", "y", "z"};
    bool bad = false;
    for ( int d = 0; d < 3; d++ ){
      // [SW-31] in z, the rows of grid 0 are counted from its first row (z = ztopBottom)
      const double len = ( d == 2 ) ? temp_shape[d] - ztopBottom : temp_shape[d];
      double n = len/h;
      if ( fabs(n - floor(n + 0.5)) > 1e-6 ){
        if ( world_rank == 0 )
          printf("%s: DRM %s length %g is not a multiple of the grid spacing h = %g (%g cells)\n",
                 ( m_DRM_interp || m_DRM_multi ) ? "Error" : "Warning", dname[d], len, h, n);
        bad = true;
      }
      if ( m_DRM_interp ){
        double nf = len/m_DRM_hFile;
        if ( fabs(nf - floor(nf + 0.5)) > 1e-6 ){
          if ( world_rank == 0 )
            printf("Error: DRM %s length %g must be a multiple of the node spacing of "
                   "the file, h = %g, to interpolate (%g cells)\n",
                   dname[d], len, m_DRM_hFile, nf);
          bad = true;
        }
      }
    }
    // [SW-31] With several blocks: every grid of the run keeps its place and is
    //   refined by the same factor, so h may only be the file's spacing or finer;
    //   every refinement interface must lie on a row of the grid below it; and the
    //   box bottom must be at least 11 spacings below the interface above it.
    if ( m_DRM_multi ){
      if ( h > m_DRM_hFile*(1 + 1e-9) ){
        if ( world_rank == 0 )
          printf("Error: DRM h = %g is larger than the node spacing of the file's bottom block, "
                 "h = %g. With mesh refinement the grids can only be refined (h <= %g).\n",
                 h, m_DRM_hFile, m_DRM_hFile);
        bad = true;
      }
      for ( int bb = 0; bb < m_DRM_nBlocks; bb++ ){
        const double hb = h*m_DRM_blockH[bb]/m_DRM_hFile;   // spacing of this block's grid in the run
        if ( bb > 0 ){
          const double r = m_DRM_blockH[bb]/m_DRM_blockH[bb-1];
          // rows of the grid of block bb-1 (spacing hb/2) between its first row and the interface
          const double n = ( m_DRM_blockZtop[bb] - m_DRM_blockZtop[bb-1] )/(0.5*hb);
          if ( fabs(r - 2) > 1e-9 || fabs(n - floor(n + 0.5)) > 1e-6 || n < 11 - 1e-6 ){
            if ( world_rank == 0 )
              printf("Error: DRM file block %d (spacing %g, first row at z = %g) does not fit under "
                     "block %d (spacing %g, first row at z = %g) on a grid with h = %g\n",
                     bb, m_DRM_blockH[bb], m_DRM_blockZtop[bb], bb-1, m_DRM_blockH[bb-1],
                     m_DRM_blockZtop[bb-1], 0.5*hb);
            bad = true;
          }
        }
        if ( m_DRM_blockLin[bb] < 4 || m_DRM_blockLout[bb] < 0 ){
          if ( world_rank == 0 )
            printf("Error: DRM file block %d has layers_in = %d, layers_out = %d\n", bb,
                   m_DRM_blockLin[bb], m_DRM_blockLout[bb]);
          bad = true;
        }
      }
      if ( temp_shape[2] - ztopBottom < 11*m_DRM_hFile*(1 - 1e-9) ){
        if ( world_rank == 0 )
          printf("Error: the DRM box bottom (z = %g) must be at least 11 node spacings (%g) below "
                 "the refinement interface at z = %g\n", temp_shape[2], 11*m_DRM_hFile, ztopBottom);
        bad = true;
      }
      if ( bad ){
        fflush(stdout);
        MPI_Abort( MPI_COMM_WORLD, 1 );
      }
    }
    const double hmax = (m_DRM_layersIn - 1)*m_DRM_hFile/3.0;
    if ( m_DRM_interp && !m_DRM_multi && h > hmax*(1 + 1e-9) ){
      if ( world_rank == 0 )
        printf("Error: DRM h = %g is too large for this file. The file holds %d layers of nodes "
               "inside the box, %d x %g deep, but the 4 layers of a grid with h = %g reach 3 x %g "
               "deep. Give an h <= %g, or extract the node motions at a larger spacing.\n",
               h, m_DRM_layersIn, m_DRM_layersIn-1, m_DRM_hFile, h, h, hmax);
      bad = true;
    }
    // [SW-23] the layer counts must make sense, and the file lattice must have
    //   room for the interpolation stencil in every direction
    bool badLayers = m_DRM_layersIn < 4 || m_DRM_layersOut < 0;
    if ( badLayers && world_rank == 0 )
      printf("Error: DRM file has layers_in = %d, layers_out = %d; need layers_in >= 4 (the DRM "
             "shell itself) and layers_out >= 0\n", m_DRM_layersIn, m_DRM_layersOut);
    if ( m_DRM_interp && !m_DRM_multi && !bad && !badLayers ){
      drminterp::Layout lay( static_cast<int>( floor( temp_shape[0]/m_DRM_hFile + 0.5 ) ),
                             static_cast<int>( floor( temp_shape[1]/m_DRM_hFile + 0.5 ) ),
                             static_cast<int>( floor( temp_shape[2]/m_DRM_hFile + 0.5 ) ),
                             m_DRM_layersIn, m_DRM_layersOut );
      if ( !lay.valid() ){
        if ( world_rank == 0 )
          printf("Error: the DRM box is too small to interpolate with %d points per direction "
                 "(%d x %d x %d cells of the file spacing)\n", lay.npts, lay.NX, lay.NY, lay.NZ);
        bad = true;
      }
    }
    // Without interpolation the old behaviour is kept (a warning only).
    if ( ( bad && m_DRM_interp ) || badLayers ){
      fflush(stdout);
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
  }

  // Save DRM min/max values
  m_DRM_xMin = m_supergrid_width + 6*h;
  m_DRM_yMin = m_supergrid_width + 6*h;
  m_DRM_xMax = m_DRM_xMin + temp_shape[0];
  m_DRM_yMax = m_DRM_yMin + temp_shape[1];
  m_DRM_zMax = temp_shape[2];

  // Compute corresponding index values
  m_DRM_iMin = static_cast<int>( floor( m_DRM_xMin/h+1) );
  m_DRM_iMax = static_cast<int>( floor( m_DRM_xMax/h+1) );
  m_DRM_jMin = static_cast<int>( floor( m_DRM_yMin/h+1) );
  m_DRM_jMax = static_cast<int>( floor( m_DRM_yMax/h+1) );
  m_DRM_kMax = static_cast<int>( floor( m_DRM_zMax/h+1) );

  // [SW-18] When interpolating, SW4 generates the DRM nodes itself, from grid
  //   indices, and node (a,b,c) of the box is grid point (iMin+a, jMin+b, 1+c).
  //   The upper indices must then be exactly iMin + (number of cells); floor()
  //   of a quotient that should be a whole number can fall one short, so they
  //   are set from the cell counts checked above.
  if ( m_DRM_interp ){
    m_DRM_iMax = m_DRM_iMin + static_cast<int>( floor( temp_shape[0]/h + 0.5 ) );
    m_DRM_jMax = m_DRM_jMin + static_cast<int>( floor( temp_shape[1]/h + 0.5 ) );
    m_DRM_kMax = 1          + static_cast<int>( floor( temp_shape[2]/h + 0.5 ) );
  }

  // [SW-31] NEW: several blocks. The run gets one grid per block: the refinement
  //   interfaces of the file (the first row of every block below the top one) are
  //   entered as if they had been given on 'refinement zmax=' lines. Grid 0 then
  //   starts at z = ztopBottom, so the row of the box bottom is counted from there.
  //   The node motions are always taken through the table of file nodes and
  //   weights (setupDRMMulti), also when the spacings are equal and every weight
  //   is 1, so m_DRM_interp is set.
  if ( m_DRM_multi ){
    for ( int bb = 1; bb < m_DRM_nBlocks; bb++ )
      m_refinementBoundaries.push_back( m_DRM_blockZtop[bb] );
    m_mesh_refinements = true;
    m_DRM_iMax = m_DRM_iMin + static_cast<int>( floor( temp_shape[0]/h + 0.5 ) );
    m_DRM_jMax = m_DRM_jMin + static_cast<int>( floor( temp_shape[1]/h + 0.5 ) );
    m_DRM_kMax = 1 + static_cast<int>( floor( ( temp_shape[2] - ztopBottom )/h + 0.5 ) );
    m_DRM_interp = true;
    if ( world_rank == 0 )
      printf("> DRM with mesh refinement: %d grids, coarsest h = %g, box bottom on row %d of grid 0\n",
             m_DRM_nBlocks, h, m_DRM_kMax);
  }
  
#endif // USE_HDF5
}

// By default, float_sw4 is of the type 'double', which is what we want
// to be using for the DRM data...
//-----------------------------------------------------------------------
void EW::readDRMHDF5_double( hid_t fid, const char *dname, float_sw4 &data )
{
#ifdef USE_HDF5
  hid_t dset;
  int ret;
  // Open group and read data
  dset = H5Dopen(fid, dname, H5P_DEFAULT);
  if (dset < 0) {
    printf("Error with DRM HDF5 file, no '%s' dataset found!\n", dname);
    MPI_Abort( MPI_COMM_WORLD, 1 );
  } else {
    ret = H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &data);
    ASSERT(ret >= 0);
    H5Dclose(dset);
  }
#endif // USE_HDF5
}

// Carries out the grid setup in EW::processGrid(char* buffer) using grid
// parameters loaded previously from DRM hdf5 file.
// By construction, the information we have for specifying the grid are:
// - grid spacing h
// - the total width of the grid in 3 axes, x, y, z
//-----------------------------------------------------------------------
// [SW-25] NEW: one base-run coordinate -> this DRM run's coordinate, with a log line.
//   Only called when DRM is on and usebaseframe=true (see drmX, drmY in EW.h).
//-----------------------------------------------------------------------
float_sw4 EW::drmToRunFrame( float_sw4 v, bool isX, const char* cmd, const char* opt )
{
  float_sw4 vRun = v - ( isX ? m_DRM_xOffset : m_DRM_yOffset );
  if ( proc_zero() )
    printf("DRM usebaseframe: %s %s=%.8g (original run) -> %.8g (this run)\n", cmd, opt, v, vRun);
  return vRun;
}

// [SW-25] NEW: text for error and warning messages: the base-run value that belongs to a
//   value in this run's coordinates. Empty unless DRM is on with usebaseframe=true.
//-----------------------------------------------------------------------
std::string EW::drmBaseNote( float_sw4 vRun, bool isX )
{
  if ( !drmBaseFrame() )
    return "";
  std::stringstream note;
  note << " (this DRM run's coordinate; " << vRun + ( isX ? m_DRM_xOffset : m_DRM_yOffset )
       << " in the original run's coordinates, usebaseframe=true)";
  return note.str();
}

// [SW-27] NEW: can a point source at (x,y,z), in this run's coordinates, be left out?
//
//   maskForce() keeps source forces only on grid nodes that are at least two nodes inside
//   the DRM box (from its four sides and its bottom); on the two outermost node layers of
//   the box and everywhere outside it they are set to zero. A point source is spread over
//   the six nodes ic-2..ic+3 in each direction, where node ic is the last one at or before
//   the source (Source::set_grid_point_sources4), so it reaches less than three grid
//   spacings from its position. A source can therefore still put force on a kept node as
//   long as it is less than one grid spacing outside a box face (2 nodes in + 3 reach):
//
//       needed if  xMin - h <= x <= xMax + h,  yMin - h <= y <= yMax + h,  z <= zMax + h
//
//   h is the spacing of the coarsest grid of the run (m_h_base). On a finer grid both the
//   two-node rule and the reach are smaller, so this margin is on the safe side there:
//   it may keep a source that ends up fully masked, it never drops one that is needed.
//   Sources that are kept are still masked by maskForce() exactly as before.
//-----------------------------------------------------------------------
bool EW::drmSourceBeyondBox( float_sw4 x, float_sw4 y, float_sw4 z )
{
  if ( !m_use_DRM )
    return false;
  const float_sw4 m = m_h_base;
  return x < m_DRM_xMin - m || x > m_DRM_xMax + m ||
         y < m_DRM_yMin - m || y > m_DRM_yMax + m ||
         z > m_DRM_zMax + m;
}

void EW::constructDRMgrid( float_sw4 &x, float_sw4 &y, float_sw4 &z,
  float_sw4 &h, float_sw4 &lat, float_sw4 &lon )
{
  int nx = 0, ny = 0, nz = 0;
  int nxprime, nyprime, nzprime;
  float_sw4 xprime, yprime, zprime;
  nxprime = computeEndGP(x, h);
  nyprime = computeEndGP(y, h);
  nzprime = computeEndGP(z, h);

  if (proc_zero_evzero() && mVerbose >=3)
      printf("**** Setting up the grid for a non-periodic problem\n");
  if (nxprime != nx && proc_zero_evzero())
    cout << "> Setting nx to " << nxprime << " to be consistent with h=" << h << endl;
  if (nyprime != ny && proc_zero_evzero())
    cout << "> Setting ny to " << nyprime << " to be consistent with h=" << h << endl;
  if (nzprime != nz && proc_zero_evzero())
    cout << "> Setting nz to " << nzprime << " to be consistent with h=" << h << endl;

  // -------------------------------------------------------------
  // Now we adjust the geometry bounds based on the actual 
  // number of grid points used in each dimension.
  // -------------------------------------------------------------
  xprime = (nxprime-1)*h;
  zprime = (nzprime-1)*h;
  yprime = (nyprime-1)*h;

  float_sw4 eps = 1.e-9*sqrt(SQR(xprime)+SQR(yprime)+SQR(zprime));
  if( sizeof(float_sw4)==4)
      eps=eps*1e4;

  if (fabs(xprime-x) > eps && proc_zero_evzero())
    cout << "* Changing x from " << x << " to " << xprime << " to be consistent with h=" << h << endl;
  if (fabs(zprime-z) > eps && proc_zero_evzero())
    cout << "* Changing z from " << z << " to " << zprime << " to be consistent with h=" << h << endl;
  if (fabs(yprime-y) > eps && proc_zero_evzero())
    cout << "* Changing y from " << y << " to " << yprime << " to be consistent with h=" << h << endl;

  // Finally we save these values
  m_nx_base = nxprime;
  m_ny_base = nyprime;
  m_nz_base = nzprime;
  m_h_base = h;
  m_global_xmax = xprime;
  m_global_ymax = yprime;
  m_global_zmax = zprime;
}

// Reads in the displacement DRM data and creates the corresponding
// DRMSource objects.
// Note: all XYZ coordinates in this will be offset, because the coordinates
//       in the hdf5 file are relative to the DRM boundary origin
//-----------------------------------------------------------------------
void EW::readDRMHDF5_data( char* buffer )
{
  // We grab the name of the hdf5 file again
  char dfile[1000];
  bool dfile_set = false;
  double stime, etime1, etime2;

  char* token = strtok(buffer, " \t");
  REQUIRE2(strcmp("DRM", token) == 0, "ERROR: not a DRM...: " << token);
  token = strtok(NULL, " \t");

  while (token != NULL)
  {
    // while there are tokens in the string still
    if (startswith("#", token) || startswith(" ", buffer))
      // Ignore comments
      break;
    if (startswith("file=",token)){
      token += 5;
      strncpy(dfile, token, 1000);
      dfile_set = true;
    }
    token = strtok(NULL, " \t");
  }

  if ( !dfile_set ){
    cerr << "Error: DRM data filepath not set." << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  if ( proc_zero_evzero() )
    cout << endl << "* Loading DRM node motions..." << endl;
  stime = MPI_Wtime();

#ifdef USE_HDF5
  // ======================================================================
  // [DRM-1] REWRITTEN: per-rank, batched reading of node_motion_data.
  //   OLD: reader ranks malloc'd the ENTIRE node_motion_data dataset
  //        (3929724 x 19403 doubles = ~610 GB), read it all, MPI_Bcast it to
  //        the other ranks (non-reader ranks also malloc'd the full size),
  //        and EVERY rank then constructed a DRMSource for EVERY node and
  //        threw away the ones it did not own.
  //   NEW: every rank
  //        (a) reads only the small xyz table (~31 MB),
  //        (b) works out which DRM nodes lie in its own patch   [DRM-4],
  //        (c) builds DRMSource objects only for those nodes [SW-5],
  //        (d) loads their time series one window at a time [SW-6]
  //            (the earlier full-series batched read [DRM-6] is replaced).
  //   There is no broadcast and no reader/node communicator any more.
  //   REQUIRES [DRMS-1] in DRMSource.C (removal of the per-source
  //   MPI_Allreduce); otherwise ranks would no longer make matching
  //   collective calls and the run would hang.
  // ======================================================================
  const int ndims = 2;
  int status;
  hid_t fid, fapl;
  hid_t xyz_set, xyz_space;
  hid_t node_set, node_space;
  hsize_t xyz_shape[2], node_shape[2];
  float_sw4 *xyz_data;

  // [DRM-2] float_sw4 is normally double; pick the matching HDF5 memory type
  // instead of hard-coding NATIVE_DOUBLE (HDF5 converts from the on-disk type).
  const hid_t h5type = (sizeof(float_sw4) == 8) ? H5T_NATIVE_DOUBLE : H5T_NATIVE_FLOAT;

  // [DRM-2] Every rank opens the file (collective open over MPI_COMM_WORLD)
  // and then does its own independent reads (default transfer property).
  // The access property list is now closed (it was leaked before).
  fapl = H5Pcreate(H5P_FILE_ACCESS);
  H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL);
  fid = H5Fopen(dfile, H5F_ACC_RDONLY, fapl);
  H5Pclose(fapl);
  if (fid < 0) {
    cerr << "DRM HDF5 file " << dfile << " not found" << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  if ( proc_zero() )
    printf("> Opened DRM file '%s'\n", dfile);

  // [DRM-3] Dataset-open and shape checks (the old code did not check
  // H5Dopen for either dataset).
  node_set = H5Dopen(fid, "node_motion_data", H5P_DEFAULT);
  xyz_set  = H5Dopen(fid, "xyz", H5P_DEFAULT);
  if (node_set < 0 || xyz_set < 0) {
    cerr << "Error: DRM HDF5 file is missing 'node_motion_data' and/or 'xyz'" << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  node_space = H5Dget_space(node_set);
  xyz_space  = H5Dget_space(xyz_set);
  status = H5Sget_simple_extent_dims(node_space, node_shape, NULL);
  ASSERT(status == ndims);
  status = H5Sget_simple_extent_dims(xyz_space, xyz_shape, NULL);
  ASSERT(status == ndims);
  if ( proc_zero() ) {
    // [DRM-8] hsize_t printed with %llu (was %d)
    printf("> Group 'node_motion_data': dimensions %llu x %llu \n",
           (unsigned long long)node_shape[0], (unsigned long long)node_shape[1]);
    printf("> Group 'xyz': dimensions %llu x %llu \n",
           (unsigned long long)xyz_shape[0], (unsigned long long)xyz_shape[1]);
    fflush(stdout);
  }
  if (xyz_shape[1] != 3 || node_shape[0] != 3*xyz_shape[0]) {
    cerr << "Error: DRM HDF5 shape mismatch: expected xyz = N x 3 and "
         << "node_motion_data = 3N x nt" << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  const hsize_t nnodes = xyz_shape[0];   // number of DRM nodes
  const hsize_t nt     = node_shape[1];  // number of time steps

  // Every rank reads the whole xyz table (small).
  xyz_data = (float_sw4 *)malloc(nnodes*xyz_shape[1]*sizeof(float_sw4));
  status = H5Dread(xyz_set, h5type, H5S_ALL, H5S_ALL, H5P_DEFAULT, xyz_data);
  ASSERT(status >= 0);
  H5Dclose(xyz_set);
  H5Sclose(xyz_space);

  // The xyz coordinates of the drm nodes are saved with respect to the DRM
  // boundary origin, so we offset them into this simulation's coordinate frame
  // (same offset as the original code applied to x and y).
  const float_sw4 xyoff = m_supergrid_width + 6*mGridSize[0];

  // ----------------------------------------------------------------------
  // [DRM-4] Ownership scan: which DRM nodes lie in this rank's patch?
  //   Uses only positions (no time series). The test is the same one
  //   DRMSource::compute_grid_point uses to set myPoint().
  //   ASSUMPTION: computeNearestGridPoint2 is purely local (no MPI calls),
  //   which matches how DRMSource::compute_grid_point uses it.
  // ----------------------------------------------------------------------
  // [SW-19] CHANGED: two ways of finding this rank's DRM nodes.
  //   * Same spacing as the file (as before): the nodes are the file's nodes,
  //     located through their coordinates.
  //   * 'DRM h=' differs from the file: the nodes are the grid points of this
  //     run in the 4-layer shell of the DRM box. setupDRMInterp() generates the
  //     ones in this rank's patch (grid indices in ijk, 3 per node) and builds
  //     the table of file nodes and weights each one is interpolated from.
  std::vector<hsize_t> mine;
  std::vector<int> ijk;
  std::vector<int> gridOf;                 // [SW-32] grid of each generated node (several blocks only)
  unsigned long long nexpected = nnodes;   // number of DRM nodes all ranks should own together
  if ( m_DRM_multi ){
    // [SW-32] several blocks (mesh refinement): the nodes of every grid of this run
    //   are generated here, each with the file nodes of its own block it is taken from
    setupDRMMulti( xyz_data, nnodes, fid, ijk, gridOf, nexpected );
  }
  else if ( m_DRM_interp ){
    setupDRMInterp( xyz_data, nnodes, ijk, nexpected );
  }
  else {
    // [SW-24] NEW: a file may hold auxiliary layers (more than 4 inside the box,
    //   or any outside) that exist only for the interpolation. Without
    //   interpolation the run must use the 4 main layers and nothing else, so
    //   nodes that are not in the 4-layer DRM shell of the box are skipped here:
    //   no DRMSource is built for them and their series are never read. The
    //   main layers are identified from the node coordinates (relative to the
    //   DRM origin) and the box size, both of which the file carries; the grid
    //   itself was already built from drm_origin and drm_shape alone.
    //   Plain 4-layer files (no auxiliary layers) take the old path unchanged.
    const bool hasAux = ( m_DRM_layersIn != 4 || m_DRM_layersOut != 0 );
    int NB[3] = {0, 0, 0};
    for ( int d = 0; d < 3; d++ )
      NB[d] = static_cast<int>( floor( m_DRM_shape[d]/m_DRM_hFile + 0.5 ) );
    unsigned long long nmain = 0;
    for ( hsize_t ix = 0; ix < nnodes; ix++ ){
      if ( hasAux ){
        const int Ia = static_cast<int>( floor( xyz_data[ix*xyz_shape[1] + 0]/m_DRM_hFile + 0.5 ) );
        const int Ja = static_cast<int>( floor( xyz_data[ix*xyz_shape[1] + 1]/m_DRM_hFile + 0.5 ) );
        const int Ka = static_cast<int>( floor( xyz_data[ix*xyz_shape[1] + 2]/m_DRM_hFile + 0.5 ) );
        if ( !drminterp::inDRMShell( Ia, Ja, Ka, NB[0], NB[1], NB[2] ) )
          continue;   // auxiliary node
        nmain++;
      }
      float_sw4 xs = xyz_data[ix*xyz_shape[1] + 0] + xyoff;
      float_sw4 ys = xyz_data[ix*xyz_shape[1] + 1] + xyoff;
      float_sw4 zs = xyz_data[ix*xyz_shape[1] + 2];
      int ii, jj, kk, gg;
      int success = computeNearestGridPoint2( ii, jj, kk, gg, xs, ys, zs );
      if ( success && interior_point_in_proc(ii, jj, gg) )
        mine.push_back(ix);
    }
    if ( hasAux ){
      nexpected = nmain;
      if ( proc_zero() )
        printf("> Using the %llu nodes of the 4-layer DRM shell; the other %llu nodes in the file "
               "are auxiliary layers (for interpolation only) and are ignored\n",
               nmain, (unsigned long long)nnodes - nmain);
    }
  }
  const size_t nloc = m_DRM_interp ? ijk.size()/3 : mine.size();

  // [DRM-5] Diagnostics: ownership sanity check and memory estimate.
  //   Each DRMSource stores 6*nt+1 spline coefficients per component, i.e.
  //   about 6x the raw time series, which is the dominant memory cost.
  {
    unsigned long long nloc_ull = nloc, nsum = 0, nmax = 0;
    MPI_Allreduce(&nloc_ull, &nsum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&nloc_ull, &nmax, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
    if ( proc_zero() ){
      // [SW-5] estimate uses the window length, not the whole series
      double nint_kept = (m_DRM_window > 0 && (hsize_t)m_DRM_window < nt) ? m_DRM_window : (double)nt;
      double bytes_per_node_src = 3.0*(6.0*nint_kept)*sizeof(float_sw4);
      // [SW-19] with interpolation the total is the number of shell nodes of this
      //   run's grid (nexpected), not the number of nodes in the file
      printf("> DRM nodes owned: %llu of %llu total; busiest rank owns %llu\n",
             nsum, nexpected, nmax);
      printf("> Estimated DRM source storage: %.1f GB total, %.1f GB on the busiest rank\n",
             nsum*bytes_per_node_src/1.0e9, nmax*bytes_per_node_src/1.0e9);
      if ( nsum != nexpected )
        printf("Warning: %lld DRM nodes are owned by no rank (outside the domain?) "
               "or by more than one rank\n", (long long)nexpected - (long long)nsum);
      fflush(stdout);
    }
  }
  etime1 = MPI_Wtime();
  if ( proc_zero() ){
    printf("* Located DRM nodes, took %.8f seconds.\n", etime1-stime);
    printf("> Now generating DRM source objects and loading the first time window...\n");
    fflush(stdout);
  }

  // [SW-11] CHANGED: no longer forces mNumberOfTimeSteps = nt. The solver dt now
  //   comes from the CFL condition in setupRun() [SW-12], so one step per sample
  //   no longer holds. Record the time the samples cover instead: with the leading
  //   g[0] = 0, the global samples sit at t = 0, dt, ..., nt*dt.
  m_DRM_tmax = static_cast<float_sw4>(nt)*m_DRM_dt;
  if ( proc_zero() )
    printf("> DRM node motions: %llu samples, dt = %.8g s, covering t = 0 to %.8g s\n",
           (unsigned long long)nt, m_DRM_dt, m_DRM_tmax);

  // ----------------------------------------------------------------------
  // [SW-5] REPLACES the [DRM-6] full-series batched read.
  //   Sources are created here WITHOUT data; this rank only records which file
  //   nodes it owns. The time series are then loaded one window at a time by
  //   refreshDRMWindow(), starting with the window that contains t = 0.
  //   Node ix occupies rows 3*ix .. 3*ix+2 of node_motion_data, and the sources
  //   are pushed in the same order (3 per node), which refreshDRMWindow relies on.
  // ----------------------------------------------------------------------
  if ( nt < 6 ){
    cerr << "Error: DRM node_motion_data has only " << nt << " samples (need >= 6)" << endl;
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  m_DRM_nt   = (int)nt;
  m_DRM_file = dfile;
  m_DRM_myNodes.assign(mine.begin(), mine.end());
  m_DRM_winStart = m_DRM_winEnd = 0;   // nothing loaded yet

  m_DRMSources.reserve(m_DRMSources.size() + 3*nloc);
  // [SW-19] NEW: nodes generated by setupDRMInterp(). Their grid point is known,
  //   so the sources are built with the index constructor [SW-15]. The order is
  //   the order of the interpolation table (3 sources per node), which
  //   refreshDRMWindow relies on.
  if ( m_DRM_interp ){
    for ( size_t n = 0; n < nloc; n++ ){
      const int i = ijk[3*n], j = ijk[3*n+1], k = ijk[3*n+2];
      const int gg = m_DRM_multi ? gridOf[n] : 0;   // [SW-32]
      const float_sw4 hg = mGridSize[gg];
      for ( int comp = 0; comp < 3; comp++ )
        m_DRMSources.push_back( new DRMSource( (i-1)*hg, (j-1)*hg, m_zmin[gg] + (k-1)*hg, comp+1,
                                               (int)nt, m_DRM_dt, i, j, k, gg ) );
    }
  }
  for ( size_t kk2 = 0; kk2 < mine.size(); kk2++ ){   // (empty when interpolating)
    hsize_t ix = mine[kk2];
    float_sw4 x = xyz_data[ix*xyz_shape[1] + 0] + xyoff;
    float_sw4 y = xyz_data[ix*xyz_shape[1] + 1] + xyoff;
    float_sw4 z = xyz_data[ix*xyz_shape[1] + 2];
    for ( int comp = 0; comp < 3; comp++ ){
      DRMSource* drmsrcPtr = new DRMSource(this, x, y, z, comp+1, (int)nt, m_DRM_dt);
      if (!drmsrcPtr->myPoint()){
        // cannot happen after [DRM-4]; abort rather than break the 3-per-node ordering
        cerr << "Error: DRM node " << (unsigned long long)ix << " selected but not owned" << endl;
        MPI_Abort( MPI_COMM_WORLD, 1 );
      }
      m_DRMSources.push_back(drmsrcPtr);
    }
  }

  // [DRM-7] The old code's MPI_Bcast calls are gone. They had three problems:
  //   * node_shape/xyz_shape (hsize_t) were broadcast as MPI_DOUBLE;
  //   * the node_motion_data broadcast count node_shape[0]*node_shape[1]
  //     (~7.6e10) does not fit in the int count argument of MPI_Bcast;
  //   * MPI_Comm_rank/size for read_rank/read_size were called on
  //     MPI_COMM_WORLD instead of read_comm (and the values were unused).
  //   Buffers are now released with free() to match malloc() (the old code
  //   used delete[] on malloc'd memory).
  free(xyz_data);
  H5Sclose(node_space);
  H5Dclose(node_set);
  H5Fclose(fid);   // collective (mpio) handle used for setup only

  // [SW-5] load the first window (independent, per-rank reads; no collectives)
  refreshDRMWindow(0);

  MPI_Barrier(MPI_COMM_WORLD);
  etime2 = MPI_Wtime();
  if ( proc_zero() ){
    // [DRM-8] removed stray extra printf arguments (xyz_shape[0] was passed
    // with no matching format specifier)
    printf("* Generated DRM source objects, took %.8f seconds.\n", etime2-etime1);
    printf("* Total time to process DRM node motions: %.8f seconds.\n\n", etime2-stime);
    fflush(stdout);
  }
#endif // USE_HDF5
}

// ======================================================================
// [SW-21] NEW: spatial interpolation of the DRM node motions
// ======================================================================

// Called when the grid spacing h of this run differs from the node spacing H of
// the DRM file ('DRM h='). It does what convert_sw4drm.py does when the DRM h of
// its CSV differed from the ESSI spacing (before that was removed from the
// script), with higher-order instead of trilinear interpolation:
//
//   1. generates the DRM nodes of this run: the grid points in the 4-layer shell
//      of the DRM box that lie in this rank's patch;
//   2. gives each one the file nodes and weights it is interpolated from
//      (drminterp::buildStencil: n points per direction, n = layers in the file,
//      so 4 x 4 x 4 for a plain 4-layer file, 6 x 6 x 6 for 5 inside + 1 outside);
//   3. looks those file nodes up in the file's 'xyz' table.
//
// Checks, with the same tolerances as the script:
//   * every node must be covered by the nodes of the file (the script: every
//     node must lie inside the ESSI volume);
//   * a node counts as on a file lattice plane when its index is within 1e-6 of
//     a whole number; it then takes that plane's value without interpolating in
//     that direction, and when all nodes are on the lattice no interpolation is
//     done at all;
//   * stencils never leave the box (the script clamps at the upper faces).
// And two that the script does not need: the file's nodes must lie on the
// lattice of spacing H, and every file node a stencil uses must be in the file.
//
// Output:
//   a_ijk    : grid indices (i,j,k) of the nodes this rank owns, 3 ints per node
//   a_nShell : number of DRM nodes of the whole grid (all ranks)
//   m_DRM_srcNodes, m_DRM_wPtr, m_DRM_wIdx, m_DRM_wVal : the interpolation
//              table used by refreshDRMWindow (described in EW.h)
//
// Collective: every rank must call it (it ends with MPI_Allreduce calls).
//-----------------------------------------------------------------------
void EW::setupDRMInterp( const float_sw4* a_xyz, hsize_t a_nnodes,
                         std::vector<int>& a_ijk, unsigned long long& a_nShell )
{
#ifdef USE_HDF5
  const int g = 0;   // DRM runs have a single Cartesian grid (refinement and topography are ignored with DRM)
  const double h = mGridSize[g];   // grid spacing of this run
  const double H = m_DRM_hFile;    // node spacing of the file
  const double tol = 1e-6;         // on-lattice tolerance, in cells ([PY-6])

  // Cells of the box on the file lattice (C) and on this run's grid (F).
  // Both were checked to be whole numbers in readDRMHDF5_grid [SW-18].
  int NC[3], NF[3];
  for ( int d = 0; d < 3; d++ ){
    NC[d] = static_cast<int>( floor( m_DRM_shape[d]/H + 0.5 ) );
    NF[d] = static_cast<int>( floor( m_DRM_shape[d]/h + 0.5 ) );
  }
  // [SW-23] layout of the file's nodes: its layers inside/outside the box decide
  //   which lattice points exist and how many points the stencils use. The run's
  //   own DRM shell (below) stays the 4 layers inside the box, whatever the file has.
  const drminterp::Layout lay( NC[0], NC[1], NC[2], m_DRM_layersIn, m_DRM_layersOut );
  const int lo = m_DRM_layersOut;
  a_nShell = (unsigned long long)(NF[0]+1)*(NF[1]+1)*(NF[2]+1);
  if ( NF[0] > 7 && NF[1] > 7 && NF[2] > 3 )   // minus the nodes inside the shell
    a_nShell -= (unsigned long long)(NF[0]-7)*(NF[1]-7)*(NF[2]-3);

  // File lattice point (I,J,K) -> one number
  //   (indices start at -lo in x and y when the file has layers outside the box)
  const unsigned long long sJ = NC[1]+2*lo+1, sK = NC[2]+lo+1;
  #define DRM_KEY(I,J,K) ( ((unsigned long long)((I)+lo)*sJ + (unsigned long long)((J)+lo))*sK + (unsigned long long)(K) )

  // ----------------------------------------------------------------------
  // 1 + 2: this rank's nodes and their stencils.
  //   Grid point (i,j,k) is box node (a,b,c) = (i-iMin, j-jMin, k-1), at
  //   fractional file-lattice index (a,b,c)*h/H. Ownership is the same test as
  //   for file nodes: an interior point of this rank (SW4 only splits the grid
  //   in i and j, so a rank owns whole columns in k).
  // ----------------------------------------------------------------------
  const int ilo = std::max( m_DRM_iMin, m_iStartInt[g] ), ihi = std::min( m_DRM_iMax, m_iEndInt[g] );
  const int jlo = std::max( m_DRM_jMin, m_jStartInt[g] ), jhi = std::min( m_DRM_jMax, m_jEndInt[g] );

  a_ijk.clear();
  m_DRM_wPtr.assign(1, 0);
  m_DRM_wVal.clear();
  std::vector<unsigned long long> wKey;   // file lattice point of every weight
  unsigned long long nOff = 0, nUncovered = 0;
  double badNode[3] = {0, 0, 0};
  for ( int i = ilo; i <= ihi; i++ )
  for ( int j = jlo; j <= jhi; j++ )
  for ( int k = 1; k <= m_DRM_kMax; k++ ){
    const int a = i - m_DRM_iMin, b = j - m_DRM_jMin, c = k - 1;
    if ( !drminterp::inDRMShell( a, b, c, NF[0], NF[1], NF[2] ) )   // the 4 main layers
      continue;
    drminterp::Stencil1D sx, sy, sz;
    if ( !drminterp::buildStencil( a*h/H, b*h/H, c*h/H, lay, tol, sx, sy, sz ) ){
      if ( nUncovered == 0 ){ badNode[0] = a*h; badNode[1] = b*h; badNode[2] = c*h; }
      nUncovered++;
      continue;
    }
    if ( sx.n*sy.n*sz.n > 1 )
      nOff++;
    for ( int p = 0; p < sx.n; p++ )
    for ( int q = 0; q < sy.n; q++ )
    for ( int r = 0; r < sz.n; r++ ){
      wKey.push_back( DRM_KEY( sx.start+p, sy.start+q, sz.start+r ) );
      m_DRM_wVal.push_back( static_cast<float_sw4>( sx.w[p]*sy.w[q]*sz.w[r] ) );
    }
    m_DRM_wPtr.push_back( wKey.size() );
    a_ijk.push_back(i);  a_ijk.push_back(j);  a_ijk.push_back(k);
  }

  // The file lattice points this rank needs, each once, in ascending order
  std::vector<unsigned long long> need( wKey );
  std::sort( need.begin(), need.end() );
  need.erase( std::unique( need.begin(), need.end() ), need.end() );

  // ----------------------------------------------------------------------
  // 3: find them in the file. The rows of 'xyz' are in no particular order
  //   (convert_sw4drm.py writes them rank by rank), so the table is scanned
  //   once and each row is looked up among the points this rank needs. Memory
  //   stays proportional to this rank's nodes, not to the size of the box.
  //   'xyz' is stored in single precision, hence the looser lattice tolerance.
  // ----------------------------------------------------------------------
  const double ftol = 1e-3;
  const hsize_t NOROW = (hsize_t)(-1);
  std::vector<hsize_t> rowOf( need.size(), NOROW );
  unsigned long long nOffLattice = 0, nDuplicate = 0;
  for ( hsize_t ix = 0; ix < a_nnodes; ix++ ){
    long IJK[3];
    bool ok = true;
    for ( int d = 0; d < 3; d++ ){
      const double cc = a_xyz[3*ix + d]/H;
      IJK[d] = static_cast<long>( floor(cc + 0.5) );
      if ( fabs(cc - IJK[d]) > ftol || IJK[d] < lay.lo(d) || IJK[d] > lay.hi(d) )
        ok = false;
    }
    if ( !ok ){ nOffLattice++; continue; }
    const unsigned long long key = DRM_KEY( IJK[0], IJK[1], IJK[2] );
    std::vector<unsigned long long>::const_iterator it = std::lower_bound( need.begin(), need.end(), key );
    if ( it == need.end() || *it != key )
      continue;
    hsize_t& row = rowOf[ it - need.begin() ];
    if ( row != NOROW ) nDuplicate++;
    row = ix;
  }
  #undef DRM_KEY
  unsigned long long nMissing = 0;
  for ( size_t m = 0; m < need.size(); m++ )
    if ( rowOf[m] == NOROW ) nMissing++;

  // ----------------------------------------------------------------------
  // Checks (all ranks see the same 'xyz', so rank 0 reports the file's problems)
  // ----------------------------------------------------------------------
  unsigned long long loc[4] = { nUncovered, nMissing, nOff, (unsigned long long)(a_ijk.size()/3) };
  unsigned long long glob[4];
  MPI_Allreduce( loc, glob, 4, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD );
  if ( nUncovered > 0 )
    printf("Error: rank %d: %llu DRM nodes are not covered by the nodes of the file, e.g. the "
           "node at (%g, %g, %g) from the DRM origin\n", m_myRank, nUncovered,
           badNode[0], badNode[1], badNode[2]);
  if ( nMissing > 0 )
    printf("Error: rank %d: %llu nodes needed for the interpolation are not in the DRM file\n",
           m_myRank, nMissing);
  if ( proc_zero() ){
    if ( nOffLattice > 0 )
      printf("Error: %llu of the %llu nodes in the DRM file are beyond the file's %d outside "
             "layers or not on the lattice of spacing h = %g that starts at the DRM origin\n",
             nOffLattice, (unsigned long long)a_nnodes, lo, H);
    if ( glob[1] > 0 )
      printf("Error: the DRM file must hold %d layers of nodes inside and %d outside, of spacing "
             "h = %g, on the four sides and the bottom of the DRM box (%g x %g x %g) to be "
             "interpolated from\n", m_DRM_layersIn, lo,
             H, (double)m_DRM_shape[0], (double)m_DRM_shape[1], (double)m_DRM_shape[2]);
  }
  if ( nDuplicate > 0 && proc_zero() )
    printf("Warning: the DRM file has nodes with the same coordinates; the last one is used\n");
  if ( glob[0] > 0 || glob[1] > 0 || nOffLattice > 0 ){
    fflush(stdout);
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }

  // ----------------------------------------------------------------------
  // The table. File nodes are sorted by row so that refreshDRMWindow reads
  // neighbouring rows in one piece; weights point at positions in that list.
  // ----------------------------------------------------------------------
  std::vector< std::pair<hsize_t, size_t> > byRow( need.size() );
  for ( size_t m = 0; m < need.size(); m++ )
    byRow[m] = std::make_pair( rowOf[m], m );
  std::sort( byRow.begin(), byRow.end() );
  std::vector<int> slotOf( need.size() );
  m_DRM_srcNodes.resize( need.size() );
  for ( size_t r = 0; r < byRow.size(); r++ ){
    m_DRM_srcNodes[r] = byRow[r].first;
    slotOf[ byRow[r].second ] = static_cast<int>(r);
  }
  m_DRM_wIdx.resize( wKey.size() );
  for ( size_t q = 0; q < wKey.size(); q++ )
    m_DRM_wIdx[q] = slotOf[ std::lower_bound( need.begin(), need.end(), wKey[q] ) - need.begin() ];

  // Report (as the script does: how many nodes need interpolating)
  unsigned long long nsrc = need.size(), nsrcMax = 0, nw = wKey.size(), nwSum = 0;
  MPI_Allreduce( &nsrc, &nsrcMax, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, MPI_COMM_WORLD );
  MPI_Allreduce( &nw,   &nwSum,   1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD );
  if ( proc_zero() ){
    if ( glob[2] > 0 )
      printf("> Use %d-point (degree %d) interpolation per direction (%llu of %llu DRM nodes are "
             "off the grid of the file; %.1f file nodes per DRM node on average)\n",
             lay.npts, lay.npts-1, glob[2], glob[3], glob[3] > 0 ? (double)nwSum/glob[3] : 0.0);
    else
      printf("> No interpolation is needed (all DRM nodes are on the grid of the file).\n");
    const double ncolEst = ( m_DRM_window > 0 ? m_DRM_window : 0 ) + 2.0*m_DRM_overlap + 5.0;
    if ( m_DRM_window > 0 )
      printf("> Busiest rank reads %llu file nodes per time window, about %.2f GB while a window loads\n",
             nsrcMax, nsrcMax*3.0*ncolEst*sizeof(float_sw4)/1.0e9);
    else
      printf("> Busiest rank reads %llu file nodes (window=0: their whole series is held "
             "while the splines are fitted)\n", nsrcMax);
    fflush(stdout);
  }
#endif // USE_HDF5
}

// ======================================================================
// [SW-6] NEW: sliding time window for the DRM node motions
// ======================================================================

// Loads, for every DRM source on this rank, the spline coefficients of the
// window that contains global interval a_kNeed.
//
// Windows are aligned to multiples of W = m_DRM_window intervals (so that a
// time-chunked file is read chunk by chunk) and extended by 2 intervals on each
// side, so that intervals a_kNeed-1 .. a_kNeed+1 are always inside the window
// that is loaded. The spline is fitted on the window's samples plus
// m_DRM_overlap extra samples on each side.
//
// Global sample convention (unchanged from the original DRMSource): g[0] = 0
// at t = 0, and g[m] = node_motion_data column m-1 for m = 1..nt; interval i
// lies between samples i and i+1, so there are nt intervals.
//
// Purely local: no MPI collectives, so it is safe for each rank to call it
// whenever it needs to. Ranks without DRM sources never open the file.
//-----------------------------------------------------------------------
void EW::refreshDRMWindow( int a_kNeed )
{
#ifdef USE_HDF5
  if ( m_DRMSources.empty() )
    return;

  const int nInt = m_DRM_nt;            // global number of intervals
  const int W = ( m_DRM_window > 0 && m_DRM_window < nInt ) ? m_DRM_window : nInt;
  if ( a_kNeed < 0 )      a_kNeed = 0;
  if ( a_kNeed > nInt-1 ) a_kNeed = nInt-1;

  const int block    = (a_kNeed / W) * W;
  const int intStart = std::max(0,    block - 2);
  const int intEnd   = std::min(nInt, block + W + 2);

  // global samples to fit: [s0, s1]
  int s0 = std::max(0,        intStart - m_DRM_overlap);
  int s1 = std::min(m_DRM_nt, intEnd   + m_DRM_overlap);
  while ( s1 - s0 + 1 < 7 ){             // Qspline needs >= 7 points
    if ( s0 > 0 ) s0--; else if ( s1 < m_DRM_nt ) s1++; else break;
  }
  const int nsamp = s1 - s0 + 1;
  const int m0    = std::max(s0, 1);     // first sample that comes from the file
  const int lead  = m0 - s0;             // 1 if the synthetic g[0] = 0 is included
  const hsize_t c0   = (hsize_t)(m0 - 1);
  const hsize_t ncol = (hsize_t)(s1 - m0 + 1);

  // open lazily (per-rank, read-only, default driver: independent I/O)
  if ( m_DRM_fid < 0 ){
    m_DRM_fid = H5Fopen(m_DRM_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if ( m_DRM_fid < 0 ){
      cerr << "Error: rank " << m_myRank << " could not reopen DRM file " << m_DRM_file << endl;
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
    m_DRM_dset = H5Dopen(m_DRM_fid, "node_motion_data", H5P_DEFAULT);
    if ( m_DRM_dset < 0 ){
      cerr << "Error: no 'node_motion_data' in DRM file " << m_DRM_file << endl;
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
  }
  const hid_t h5type = (sizeof(float_sw4) == 8) ? H5T_NATIVE_DOUBLE : H5T_NATIVE_FLOAT;
  hid_t fspace = H5Dget_space(m_DRM_dset);

  // [SW-20] CHANGED: which rows of the file this rank reads.
  //   Without interpolation: the rows of its own nodes, in batches (as before).
  //   With interpolation in space: the rows of the file nodes its own nodes are
  //   interpolated from (m_DRM_srcNodes). A node's stencil can point anywhere in
  //   that list, so the window of all of them is held at once, in one batch.
  //   That is at most about 1/6 of what the spline coefficients of the same
  //   window already take (see the estimate printed by setupDRMInterp).
  const std::vector<hsize_t>& rows = m_DRM_interp ? m_DRM_srcNodes : m_DRM_myNodes;

  // read in batches of nodes (<= ~256 MB), merging consecutive node indices
  const size_t nloc = rows.size();
  const size_t bytes_per_node = 3*(size_t)ncol*sizeof(float_sw4);
  size_t batch_nodes = (256ULL*1024ULL*1024ULL) / bytes_per_node;
  if ( batch_nodes < 1 )    batch_nodes = 1;
  if ( batch_nodes > nloc || m_DRM_interp ) batch_nodes = nloc;

  std::vector<float_sw4> buf(batch_nodes*3*(size_t)ncol);
  std::vector<float_sw4> samples(nsamp, 0.0);

  for ( size_t b0 = 0; b0 < nloc; b0 += batch_nodes ){
    size_t b1 = std::min(nloc, b0 + batch_nodes);
    size_t k = b0;
    while ( k < b1 ){
      size_t run = 1;
      while ( k+run < b1 && rows[k+run] == rows[k] + run )
        run++;
      hsize_t start[2] = { 3*rows[k], c0 };
      hsize_t count[2] = { 3*(hsize_t)run, ncol };
      herr_t status = H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, NULL, count, NULL);
      ASSERT(status >= 0);
      hid_t mspace = H5Screate_simple(2, count, NULL);
      status = H5Dread(m_DRM_dset, h5type, mspace, fspace, H5P_DEFAULT,
                       &buf[(k-b0)*3*(size_t)ncol]);
      ASSERT(status >= 0);
      H5Sclose(mspace);
      k += run;
    }
    // [SW-20] NEW: interpolation in space. The samples of owned node n are the
    //   weighted sum of the samples of its file nodes, column by column; the
    //   spline in time is then fitted to the interpolated samples exactly as it
    //   is for a node read straight from the file. (Interpolating the samples
    //   and then fitting gives the same spline as fitting every file node and
    //   interpolating the splines, because the fit is linear in the samples.)
    //   The synthetic leading sample g[0] = 0 stays 0: every file node has it.
    if ( m_DRM_interp ){
      const size_t nown = m_DRM_wPtr.size() - 1;
      for ( size_t n = 0; n < nown; n++ )
        for ( int comp = 0; comp < 3; comp++ ){
          for ( int s = 0; s < nsamp; s++ ) samples[s] = 0.0;
          for ( size_t q = m_DRM_wPtr[n]; q < m_DRM_wPtr[n+1]; q++ ){
            const float_sw4 w = m_DRM_wVal[q];
            const float_sw4* row = &buf[((size_t)m_DRM_wIdx[q]*3 + comp)*(size_t)ncol];
            float_sw4* dst = &samples[lead];
            for ( hsize_t c = 0; c < ncol; c++ ) dst[c] += w*row[c];
          }
          m_DRMSources[3*n + comp]->setWindow( &samples[0], nsamp, s0, intStart, intEnd );
        }
      continue;   // the single batch is done
    }
    // fit each source's window; sources 3*k..3*k+2 belong to owned node k
    for ( size_t kk = b0; kk < b1; kk++ )
      for ( int comp = 0; comp < 3; comp++ ){
        const float_sw4* row = &buf[((kk-b0)*3 + comp)*(size_t)ncol];
        for ( int s = 0; s < lead; s++ ) samples[s] = 0.0;   // g[0] = 0
        for ( hsize_t c = 0; c < ncol; c++ ) samples[lead + c] = row[c];
        m_DRMSources[3*kk + comp]->setWindow( &samples[0], nsamp, s0, intStart, intEnd );
      }
  }
  H5Sclose(fspace);

  m_DRM_winStart = intStart;
  m_DRM_winEnd   = intEnd;
  if ( mVerbose >= 3 )
    printf("> rank %d: DRM window intervals [%d,%d) loaded (samples %d..%d)\n",
           m_myRank, intStart, intEnd, s0, s1);
#endif // USE_HDF5
}

// Closes this rank's handle on the DRM file. refreshDRMWindow reopens it if a
// later solve (e.g. another EQL iteration) needs a different window.
//-----------------------------------------------------------------------
void EW::closeDRMWindowFile()
{
#ifdef USE_HDF5
  if ( m_DRM_dset >= 0 ) { H5Dclose(m_DRM_dset); m_DRM_dset = -1; }
  if ( m_DRM_fid  >= 0 ) { H5Fclose(m_DRM_fid);  m_DRM_fid  = -1; }
#endif
}

// ======================================================================
// [2] DRM computation functions
// ======================================================================

// Loads all of the DRM sources from the vector into displacement field U
// TODO: optimize?
// also TODO: remove the "inner/outer" differentiation for this
//-----------------------------------------------------------------------
void EW::DRMSourcesToUField( vector<Sarray>& a_U, float_sw4 t, bool inner )
{
  // One grid, unless the DRM file has several blocks [SW-33]
  int g = 0;

  // [SW-7] NEW: make sure the loaded time window covers t. getU(t) uses interval
  //   k = floor(t/dt); we require k-1..k+1 to be loaded (slack for rounding), and
  //   otherwise load the window containing k. This also handles jumps backwards
  //   in time (a restart, or the next EQL iteration starting again at t = 0).
  //   [SW-13] NOTE: k is a SAMPLE interval (t/m_DRM_dt), not a solver step, so this
  //   is independent of the CFL solver dt [SW-12]; it reloads every W sample
  //   intervals whatever mDt is. No code change needed.
  if ( !m_DRMSources.empty() ){
    int kNeed = static_cast<int>( floor( t/m_DRM_dt ) );
    if ( kNeed < 0 )            kNeed = 0;
    if ( kNeed > m_DRM_nt-1 )   kNeed = m_DRM_nt-1;
    int kLo = std::max(0, kNeed-1);
    int kHi = std::min(m_DRM_nt-1, kNeed+1);
    if ( kLo < m_DRM_winStart || kHi >= m_DRM_winEnd )
      refreshDRMWindow( kNeed );
  }

  // We iterate over all the source objects in m_DRMSources
  for (size_t i = 0; i < m_DRMSources.size(); i++){
    // If this source belongs to the processor
    if (m_DRMSources[i] -> myPoint()){
      // Save into corresponding location in displacement array
      int comp = m_DRMSources[i]->getComp();
      int i0 = m_DRMSources[i]->m_i0;
      int j0 = m_DRMSources[i]->m_j0;
      int k0 = m_DRMSources[i]->m_k0;
      // [SW-33] with several blocks every source carries its grid, and all of them
      //   are nodes inside the box (setupDRMMulti)
      if ( m_DRM_multi ){
        if ( inner )
          a_U[m_DRMSources[i]->m_grid](comp, i0, j0, k0) = m_DRMSources[i] -> getU(t, mDt);
        continue;
      }

      // If we're loading displacements that are on or inside of boundary
      if (inner && point_inside_DRM_boundary(i0, j0, k0, g)){
        // Compute the source value for time t
        a_U[g](comp, i0, j0, k0) = m_DRMSources[i] -> getU(t, mDt);
      }
      // If we're loading displacements on the outside of boundary
      else if (!inner && point_outside_DRM_boundary(i0, j0, k0, g))
        a_U[g](comp, i0, j0, k0) = 0.0; 
      // NOTE: SARRAY COMPONENTS INDEX FROM ONE !!!!!!!!!!!!!
      // 1: X, 2: Y, 3: Z !!!!!

      // // DEBUG:
      // cout << "Processor " << m_myRank << ": ";
      // cout << "Loaded value " << srcVal << " into ";
      // cout << "x" << m_DRMSources[i]->getX0() << " y" << m_DRMSources[i]->getY0() 
      //      << " z" << m_DRMSources[i]->getZ0() << " at time " << t;
      // cout << " for component=" << comp << " i0=" << i0 << " j0=" << j0 << " k0=" << k0 << endl;
    }
  }
  if ( m_DRM_multi ){
    // [SW-33] all grids; then the fine row on every refinement interface is the
    //   interpolation of the coarse row on it
    for ( int gg = 0; gg < mNumberOfGrids; gg++ )
      communicate_array( a_U[gg], gg );
    DRMProlongate( a_U );
    return;
  }
  communicate_array( a_U[g], g );
}

// Computes the force for DRM given displacement fields
// TODO: optimize?
//---------------------------------------------------------------------------
void EW::evalForce(vector<Sarray> & a_Up, vector<Sarray> & a_U, vector<Sarray> & a_Um,
  vector<Sarray> & a_Rho, vector<Sarray> & a_Lu, vector<Sarray> & a_F, bool inner )
{
  // [SW-34] CHANGED: all grids of the run (one, unless the DRM file has several blocks)
  for ( int g = 0; g < ( m_DRM_multi ? mNumberOfGrids : 1 ); g++ ){
  int ifirst, ilast, jfirst, jlast, kfirst, klast;
  ifirst = m_iStart[g];
  ilast  = m_iEnd[g];
  jfirst = m_jStart[g];
  jlast  = m_jEnd[g];
  kfirst = m_kStart[g];
  klast  = m_kEnd[g];
  float_sw4 dt2 = mDt*mDt;

  a_F[g].set_to_zero();

  for (int ii = ifirst; ii <= ilast; ii++)
  for (int jj = jfirst; jj <= jlast; jj++)
  for (int kk = kfirst; kk <= klast; kk++)
  for (int cc = 1; cc <= 3; cc++){
    if ( interior_point_in_proc(ii, jj, g) ){
      float_sw4 rhodt2 = a_Rho[g](ii, jj, kk)/dt2;
      a_F[g](cc, ii,jj,kk) = rhodt2*(a_Up[g](cc,ii,jj,kk) - 2*a_U[g](cc,ii,jj,kk) + a_Um[g](cc,ii,jj,kk)) 
                           - a_Lu[g](cc,ii,jj,kk);
    }
  }
  communicate_array( a_F[g], g );
  }
}

// Modifies force array to remove forcing terms outside the DRM boundary
// TODO: optimize this by instead removing the relevant GridPointSource objects
//       instead of zero-ing out the force array
//---------------------------------------------------------------------------
void EW::maskForce( vector<Sarray> & a_F )
{
  if ( m_DRM_multi ){
    // [SW-34] several grids: the same rule on each (on the two outermost layers of
    //   the box, or outside it)
    for ( int gg = 0; gg < mNumberOfGrids; gg++ )
      for (int ii = m_iStart[gg]; ii <= m_iEnd[gg]; ii++)
      for (int jj = m_jStart[gg]; jj <= m_jEnd[gg]; jj++)
      for (int kk = m_kStart[gg]; kk <= m_kEnd[gg]; kk++)
        if ( interior_point_in_proc(ii, jj, gg) && DRMBoxDist(gg,ii,jj,kk) <= 1 )
          for (int cc = 1; cc <= 3; cc++)
            a_F[gg](cc,ii,jj,kk) = 0.0;
    return;
  }
  int g = 0;
  for (int ii = m_iStart[0]; ii <= m_iEnd[0]; ii++)
  for (int jj = m_jStart[0]; jj <= m_jEnd[0]; jj++)
  for (int kk = m_kStart[0]; kk <= m_kEnd[0]; kk++)
    if ( interior_point_in_proc(ii, jj, g) ){
      if ( point_on_DRM_boundary(ii,jj,kk,0,true) || point_outside_DRM_boundary(ii,jj,kk,0) )
        for (int cc = 1; cc <= 3; cc++){
          a_F[g](cc,ii,jj,kk) = 0.0;
        }
    }
}

// Checks if the point (i,j,k) lies on a DRM boundary that we want to
// compute forces for (aka the defined boundary in DRMinfo)
//-----------------------------------------------------------------------
bool EW::point_on_DRM_boundary(int a_i, int a_j, int a_k, int a_g, bool inner)
{
  bool retval = true;
  if (inner){ // Checks if the point is on the inner boundary
    // It's easier to check if the point ISNT on the DRM boundary
    if (a_i < m_DRM_iMin || a_i > m_DRM_iMax ||
        a_j < m_DRM_jMin || a_j > m_DRM_jMax ||
        a_k > m_DRM_kMax)
          retval = false;
    if (a_i > m_DRM_iMin+1 && a_i < m_DRM_iMax-1 &&
        a_j > m_DRM_jMin+1 && a_j < m_DRM_jMax-1 &&
        a_k < m_DRM_kMax-1)
          retval = false;
  } else { // Checks if the point is on the outer boundary
    if (a_i < m_DRM_iMin-2 || a_i > m_DRM_iMax+2 ||
        a_j < m_DRM_jMin-2 || a_j > m_DRM_jMax+2 ||
        a_k > m_DRM_kMax+2)
          retval = false;
    if (a_i > m_DRM_iMin-1 && a_i < m_DRM_iMax+1 &&
        a_j > m_DRM_jMin-1 && a_j < m_DRM_jMax+1 &&
        a_k < m_DRM_kMax+1)
          retval = false;
  }
  return retval;
}

// Checks if the point (i,j,k) lies inside the DRM boundary (inclusive)
//-----------------------------------------------------------------------
bool EW::point_inside_DRM_boundary(int a_i, int a_j, int a_k, int a_g)
{
  bool retval = false;
  if (a_i >= m_DRM_iMin && a_i <= m_DRM_iMax &&
      a_j >= m_DRM_jMin && a_j <= m_DRM_jMax &&
      a_k <= m_DRM_kMax)
    retval = true;
  return retval;
}

// Checks if the point (i,j,k) lies outside the DRM boundary (exclusive)
//-----------------------------------------------------------------------
bool EW::point_outside_DRM_boundary(int a_i, int a_j, int a_k, int a_g)
{
  bool retval = false;
  if (a_i < m_DRM_iMin || a_i > m_DRM_iMax ||
      a_j < m_DRM_jMin || a_j > m_DRM_jMax ||
      a_k > m_DRM_kMax)
    retval = true;
  return retval;
}

//------------------------------------------------------------------------
void EW::debugPrinter_drm( Sarray & a_Var )
{
  int i_dbg = 47;
  int j_dbg = 52;
  int k_dbg = 21;
  cout << a_Var(1,i_dbg,j_dbg,k_dbg-4) << " ";
  cout << a_Var(1,i_dbg,j_dbg,k_dbg-3) << " ";
  cout << a_Var(1,i_dbg,j_dbg,k_dbg-2) << " ";
  cout << a_Var(1,i_dbg,j_dbg,k_dbg-1) << " ";
  cout << a_Var(1,i_dbg,j_dbg,k_dbg-0) << " ";
  cout << a_Var(1,i_dbg,j_dbg,k_dbg+1) << endl;
}
// ======================================================================
// [SW-35] NEW: DRM across mesh refinement (node files with several blocks)
// ======================================================================
//
// The run has one Cartesian grid per block of the file, at the same depths as in
// the run that wrote it, each refined by the same factor h_file/h (1 by default).
// The DRM box is stored on grid 0; it covers rows 1..m_DRM_kMax of grid 0 and
// all rows of the grids above.
//
// The DRM field (the base motion inside the box, zero outside) needs, at every
// refinement interface, the same three things the solver gives its own solution:
//   * fine row on the interface  = interpolation of the coarse row (DRMProlongate);
//   * fine ghost row below it    = cubic extrapolation of the fine rows above;
//   * coarse ghost row above it  = the value that makes the normal stress of the
//     coarse grid equal to the restricted normal stress of the fine grid
//     (both in DRMInterfaceGhost).
// Next to an interface the forces are applied on a wider strip, and the node
// motions are needed on more columns, than the 4 layers used elsewhere. The
// widths below are in points of the grid they are on; they were found by
// replaying recorded two- and three-grid runs (DRMInData, DRMInStrip).

// DRM box columns on grid g
//-----------------------------------------------------------------------
void EW::DRMBoxOnGrid( int g, int& ia, int& ib, int& ja, int& jb )
{
  const int s = 1 << g;
  ia = s*(m_DRM_iMin-1)+1;  ib = s*(m_DRM_iMax-1)+1;
  ja = s*(m_DRM_jMin-1)+1;  jb = s*(m_DRM_jMax-1)+1;
}

// Distance of point (i,j,k) of grid g into the box, in points of that grid:
// 0 on the wall, positive inside, negative outside.
//-----------------------------------------------------------------------
int EW::DRMBoxDist( int g, int i, int j, int k )
{
  int ia, ib, ja, jb;
  DRMBoxOnGrid( g, ia, ib, ja, jb );
  int d = std::min( std::min(i-ia, ib-i), std::min(j-ja, jb-j) );
  if ( g == 0 )
    d = std::min( d, m_DRM_kMax-k );
  return d;
}

// Node motions are held on the 4 layers d = 0..3 of the side walls and of the
// bottom; in the 8 rows of a grid below the interface at its top the side walls
// hold them on d = 0..7; in the 8 rows above the interface at its bottom on
// d = 0..9. (The box bottom is at least 11 rows below an interface, so its 4
// layers are never next to one.)
//-----------------------------------------------------------------------
bool EW::DRMInData( int g, int i, int j, int k )
{
  int ia, ib, ja, jb;
  DRMBoxOnGrid( g, ia, ib, ja, jb );
  const int dh = std::min( std::min(i-ia, ib-i), std::min(j-ja, jb-j) );   // into the side walls
  const int db = ( g == 0 ) ? m_DRM_kMax-k : 1000000;                     // above the bottom
  if ( dh < 0 || db < 0 )
    return false;
  int lim = 3;
  if ( g < mNumberOfGrids-1 && k-1 < 8 )           lim = std::max( lim, 7 );
  if ( g > 0 && m_global_nz[g]-k < 8 )             lim = std::max( lim, 9 );
  return dh <= lim || db <= 3;
}

// Forces are applied on d = -2..1 of the side walls and of the bottom; in the 6
// rows of a grid below the interface at its top on d = -4..3 of the side walls;
// in the 6 rows above the interface at its bottom on d = -5..3.
//-----------------------------------------------------------------------
bool EW::DRMInStrip( int g, int i, int j, int k )
{
  if ( k < 1 || k > m_global_nz[g] )
    return false;
  int ia, ib, ja, jb;
  DRMBoxOnGrid( g, ia, ib, ja, jb );
  const int dh = std::min( std::min(i-ia, ib-i), std::min(j-ja, jb-j) );
  const int db = ( g == 0 ) ? m_DRM_kMax-k : 1000000;
  int lo = 2, hi = 1;
  if ( g < mNumberOfGrids-1 && k-1 < 6 )           { lo = std::max(lo,4); hi = std::max(hi,3); }
  if ( g > 0 && m_global_nz[g]-k < 6 )             { lo = std::max(lo,5); hi = std::max(hi,3); }
  return dh >= -lo && db >= -2 && ( dh <= hi || db <= 1 );
}

// Adds a_sign*a_Fdrm to the force array on the points where DRM forces act.
//-----------------------------------------------------------------------
void EW::addDRMForce( vector<Sarray>& a_F, vector<Sarray>& a_Fdrm, float_sw4 a_sign )
{
  if ( !m_DRM_multi ){
    // one grid: the two layers on either side of the wall (as before)
    for (int ii = m_iStart[0]; ii <= m_iEnd[0]; ii++)
    for (int jj = m_jStart[0]; jj <= m_jEnd[0]; jj++)
    for (int kk = m_kStart[0]; kk <= m_kEnd[0]; kk++)
    for (int cc = 1; cc <= 3; cc++) {
      if ( point_on_DRM_boundary(ii,jj,kk,0,true) || point_on_DRM_boundary(ii,jj,kk,0,false) )
        a_F[0](cc,ii,jj,kk) = a_F[0](cc,ii,jj,kk) + a_sign*a_Fdrm[0](cc,ii,jj,kk);
    }
    return;
  }
  for ( int g = 0; g < mNumberOfGrids; g++ )
    for (int kk = 1; kk <= m_global_nz[g]; kk++)
    for (int jj = m_jStart[g]; jj <= m_jEnd[g]; jj++)
    for (int ii = m_iStart[g]; ii <= m_iEnd[g]; ii++)
      if ( DRMInStrip(g,ii,jj,kk) )
        for (int cc = 1; cc <= 3; cc++)
          a_F[g](cc,ii,jj,kk) += a_sign*a_Fdrm[g](cc,ii,jj,kk);
}

// Fine row on every refinement interface = 4th order interpolation of the coarse
// row on it (the stencil the solver uses, weights (-1,9,9,-1)/16 per direction).
// The coarse rows must have been communicated.
//-----------------------------------------------------------------------
void EW::DRMProlongate( vector<Sarray>& a_U )
{
  const float_sw4 i16 = 1.0/16, i256 = 1.0/256;
  for ( int gc = 0; gc < mNumberOfGrids-1; gc++ ){
    const int gf = gc+1, nkf = m_global_nz[gf];
    Sarray& Uc = a_U[gc];
    Sarray& Uf = a_U[gf];
    const int i0 = std::max( m_iStartInt[gf], 3 ), i1 = std::min( m_iEndInt[gf], m_global_nx[gf]-2 );
    const int j0 = std::max( m_jStartInt[gf], 3 ), j1 = std::min( m_jEndInt[gf], m_global_ny[gf]-2 );
    for ( int j = j0; j <= j1; j++ )
    for ( int i = i0; i <= i1; i++ ){
      const bool io = ( i%2 == 1 ), jo = ( j%2 == 1 );
      const int ic = io ? (i+1)/2 : i/2, jc = jo ? (j+1)/2 : j/2;
      // coarse points used: ic-1..ic+2 (ic alone when i is odd), same in j
      const bool ok = ( io ? ( ic >= m_iStart[gc] && ic <= m_iEnd[gc] )
                           : ( ic-1 >= m_iStart[gc] && ic+2 <= m_iEnd[gc] ) ) &&
                      ( jo ? ( jc >= m_jStart[gc] && jc <= m_jEnd[gc] )
                           : ( jc-1 >= m_jStart[gc] && jc+2 <= m_jEnd[gc] ) );
      VERIFY2( ok, "DRMProlongate: rank " << m_myRank << " does not hold the coarse points for fine point ("
               << i << "," << j << ") of grid " << gf );
      for ( int c = 1; c <= 3; c++ ){
        float_sw4 v;
        if ( io && jo )
          v = Uc(c,ic,jc,1);
        else if ( io )
          v = i16*( -Uc(c,ic,jc-1,1) + 9*( Uc(c,ic,jc,1) + Uc(c,ic,jc+1,1) ) - Uc(c,ic,jc+2,1) );
        else if ( jo )
          v = i16*( -Uc(c,ic-1,jc,1) + 9*( Uc(c,ic,jc,1) + Uc(c,ic+1,jc,1) ) - Uc(c,ic+2,jc,1) );
        else
          v = i256*( Uc(c,ic-1,jc-1,1) - 9*( Uc(c,ic,jc-1,1) + Uc(c,ic+1,jc-1,1) ) + Uc(c,ic+2,jc-1,1)
              + 9*( -Uc(c,ic-1,jc,  1) + 9*( Uc(c,ic,jc,  1) + Uc(c,ic+1,jc,  1) ) - Uc(c,ic+2,jc,  1)
                    -Uc(c,ic-1,jc+1,1) + 9*( Uc(c,ic,jc+1,1) + Uc(c,ic+1,jc+1,1) ) - Uc(c,ic+2,jc+1,1) )
              + Uc(c,ic-1,jc+2,1) - 9*( Uc(c,ic,jc+2,1) + Uc(c,ic+1,jc+2,1) ) + Uc(c,ic+2,jc+2,1) );
        Uf(c,i,j,nkf) = v;
      }
    }
    communicate_array( Uf, gf );
  }
}

// Ghost rows of the DRM field at every refinement interface. Call after
// enforceBC (which sets the ghost points of the free surface and of the outer
// boundaries, and leaves these rows alone).
//   Fine grid, row nz+1 : cubic extrapolation of rows nz-3..nz.
//   Coarse grid, row 0  : from continuity of the normal stress,
//       u_c(0) = ( R(B_f) - B_c0 ) / ( M*sbop[0]/h_c ),
//     where B_f is the normal stress of the fine grid on the interface, R the
//     solver's restriction (weights (-1,9,16,9,-1)/32 at fine offsets -3,-1,0,1,3
//     in each direction), B_c0 the normal stress of the coarse grid computed with
//     its ghost row set to zero, and M = mu for the horizontal components and
//     2*mu+lambda for the vertical one (m_Mucs, m_Mlcs). With attenuation the
//     visco-elastic part of the stress is included (it has no ghost points).
//-----------------------------------------------------------------------
void EW::DRMInterfaceGhost( vector<Sarray>& a_U, vector<Sarray>& a_Mu, vector<Sarray>& a_Lambda,
                            vector<Sarray*>& a_AlphaVE )
{
  const int off[5] = {-3,-1,0,1,3};
  const float_sw4 w[5] = {-1,9,16,9,-1};
  for ( int gc = 0; gc < mNumberOfGrids-1; gc++ ){
    const int gf = gc+1, nkf = m_global_nz[gf];
    const float_sw4 hc = mGridSize[gc], hf = mGridSize[gf];
    Sarray& Uc = a_U[gc];
    Sarray& Uf = a_U[gf];

    for ( int c = 1; c <= 3; c++ )
      for ( int j = m_jStart[gf]; j <= m_jEnd[gf]; j++ )
      for ( int i = m_iStart[gf]; i <= m_iEnd[gf]; i++ )
        Uf(c,i,j,nkf+1) = 4*Uf(c,i,j,nkf) - 6*Uf(c,i,j,nkf-1) + 4*Uf(c,i,j,nkf-2) - Uf(c,i,j,nkf-3);

    Sarray Bf(3,m_iStart[gf],m_iEnd[gf],m_jStart[gf],m_jEnd[gf],nkf,nkf);
    Sarray Bc(3,m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],1,1);
    Bf.set_to_zero();
    Bc.set_to_zero();
    for ( int c = 1; c <= 3; c++ )
      for ( int j = m_jStart[gc]; j <= m_jEnd[gc]; j++ )
      for ( int i = m_iStart[gc]; i <= m_iEnd[gc]; i++ )
        Uc(c,i,j,0) = 0;
    compute_icstresses2( Uf, Bf, nkf, hf, a_Mu[gf], a_Lambda[gf], m_sg_str_x[gf], m_sg_str_y[gf], m_sbop, '=' );
    compute_icstresses2( Uc, Bc, 1,   hc, a_Mu[gc], a_Lambda[gc], m_sg_str_x[gc], m_sg_str_y[gc], m_sbop, '=' );
    if ( m_use_attenuation && m_number_mechanisms > 0 )
      for ( int a = 0; a < m_number_mechanisms; a++ ){
        add_ve_stresses( a_AlphaVE[gf][a], Bf, gf, nkf, a, m_sg_str_x[gf], m_sg_str_y[gf] );
        add_ve_stresses( a_AlphaVE[gc][a], Bc, gc, 1,   a, m_sg_str_x[gc], m_sg_str_y[gc] );
      }
    for ( int c = 1; c <= 3; c++ ){
      for ( int j = m_jStart[gf]; j <= m_jEnd[gf]; j++ )
      for ( int i = m_iStart[gf]; i <= m_iEnd[gf]; i++ )
        Bf(c,i,j,nkf) /= m_sg_str_x[gf][i-m_iStart[gf]]*m_sg_str_y[gf][j-m_jStart[gf]];
      for ( int j = m_jStart[gc]; j <= m_jEnd[gc]; j++ )
      for ( int i = m_iStart[gc]; i <= m_iEnd[gc]; i++ )
        Bc(c,i,j,1) /= m_sg_str_x[gc][i-m_iStart[gc]]*m_sg_str_y[gc][j-m_jStart[gc]];
    }
    communicate_array_2d( Bf, gf, nkf );

    const int i0 = std::max( m_iStartInt[gc], 3 ), i1 = std::min( m_iEndInt[gc], m_global_nx[gc]-2 );
    const int j0 = std::max( m_jStartInt[gc], 3 ), j1 = std::min( m_jEndInt[gc], m_global_ny[gc]-2 );
    for ( int jc = j0; jc <= j1; jc++ )
    for ( int ic = i0; ic <= i1; ic++ ){
      const int i = 2*ic-1, j = 2*jc-1;
      for ( int c = 1; c <= 3; c++ ){
        float_sw4 r = 0;
        for ( int a = 0; a < 5; a++ )
        for ( int b = 0; b < 5; b++ )
          r += w[a]*w[b]*Bf(c,i+off[a],j+off[b],nkf);
        r /= 1024;
        const float_sw4 M = ( c < 3 ) ? m_Mucs[gc](ic,jc,1) : m_Mlcs[gc](ic,jc,1);
        Uc(c,ic,jc,0) = ( r - Bc(c,ic,jc,1) )/( M*m_sbop[0]/hc );
      }
    }
    communicate_array( Uc, gc );
  }
}

// Generates the DRM nodes of this run on every grid and the table of file nodes
// and weights they are taken from, for a file with several blocks. The
// counterpart of setupDRMInterp for mesh refinement:
//
//   1. the nodes of grid g are its points inside the box where node motions are
//      held (DRMInData), except the row on the interface at the bottom of the
//      grid, which DRMProlongate fills from the grid below;
//   2. each one is taken from the nodes of its own block of the file
//      (drminterp::buildBlockStencil): the node itself when the grid spacing is
//      that of the file, an n x n x n interpolation otherwise. Nothing is
//      interpolated across a refinement interface;
//   3. the file nodes are looked up through 'xyz' and 'node_block'.
//
// Output: a_ijk (3 ints per node), a_grid (its grid), a_nNodes (all ranks), and
// the table m_DRM_srcNodes, m_DRM_wPtr, m_DRM_wIdx, m_DRM_wVal.
// Collective: every rank must call it.
//-----------------------------------------------------------------------
void EW::setupDRMMulti( const float_sw4* a_xyz, hsize_t a_nnodes, hid_t a_fid, std::vector<int>& a_ijk,
                        std::vector<int>& a_grid, unsigned long long& a_nNodes )
{
#ifdef USE_HDF5
  const int nb = m_DRM_nBlocks;
  const double tol = 1e-6;
  if ( mNumberOfGrids != nb ){
    if ( proc_zero() )
      printf("Error: the DRM file has %d blocks but the run has %d grids\n", nb, mNumberOfGrids);
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }

  // block of every file node
  std::vector<int> nodeBlock( a_nnodes, 0 );
  {
    hid_t ld = H5Lexists( a_fid, "node_block", H5P_DEFAULT ) > 0 ? H5Dopen( a_fid, "node_block", H5P_DEFAULT ) : -1;
    hid_t ls = ld >= 0 ? H5Dget_space( ld ) : -1;
    if ( ld < 0 || H5Sget_simple_extent_npoints( ls ) != (hssize_t)a_nnodes ){
      if ( proc_zero() )
        printf("Error: the DRM file has several blocks but no 'node_block' dataset with one entry per node\n");
      MPI_Abort( MPI_COMM_WORLD, 1 );
    }
    if ( a_nnodes > 0 ){
      herr_t st = H5Dread( ld, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &nodeBlock[0] );
      ASSERT(st >= 0);
    }
    H5Sclose( ls );
    H5Dclose( ld );
  }

  // layout of every block, and where its lattice points start in the key space
  std::vector<drminterp::BlockLayout> lay( nb );
  std::vector<unsigned long long> base( nb+1, 0 );
  const double ratio = mGridSize[0]/m_DRM_blockH[nb-1];   // h of the run / h of the file, same for all grids
  bool bad = false;
  for ( int b = 0; b < nb; b++ ){
    const int g = nb-1-b;
    const double H = m_DRM_blockH[b];
    drminterp::BlockLayout& L = lay[b];
    L.NX = static_cast<int>( floor( m_DRM_shape[0]/H + 0.5 ) );
    L.NY = static_cast<int>( floor( m_DRM_shape[1]/H + 0.5 ) );
    L.top = ( b == 0 );
    L.bottom = ( b == nb-1 );
    L.lin = m_DRM_blockLin[b];
    L.lout = m_DRM_blockLout[b];
    if ( L.bottom ){
      L.KZ = static_cast<int>( floor( ( m_DRM_shape[2] - m_DRM_blockZtop[b] )/H + 0.5 ) );
      L.Kmax = L.KZ + L.lout;
    }
    else {
      L.Kmax = static_cast<int>( floor( ( m_DRM_blockZtop[b+1] - m_DRM_blockZtop[b] )/H + 0.5 ) );
      L.KZ = L.Kmax;
    }
    L.Cc = m_DRM_nearCoarse[0];  L.Rc = m_DRM_nearCoarse[1];
    L.Cf = m_DRM_nearFine[0];    L.Rf = m_DRM_nearFine[1];
    L.setNpts();
    base[b+1] = base[b] + (unsigned long long)(L.NX+2*L.lout+1)*(L.NY+2*L.lout+1)*(L.Kmax+1);
    const bool okGrid = fabs( mGridSize[g]/H - ratio ) <= 1e-9*ratio &&
                        fabs( m_zmin[g] - m_DRM_blockZtop[b] ) <= 1e-6*mGridSize[g] &&
                        ( L.bottom || m_global_nz[g] == static_cast<int>( floor( L.Kmax/ratio + 0.5 ) ) + 1 );
    if ( !okGrid || !L.valid() ){
      if ( proc_zero() )
        printf("Error: grid %d of the run (h = %g, first row at z = %g, %d rows) does not match block %d "
               "of the DRM file (spacing %g, first row at z = %g, %d rows), or the block is too small "
               "to interpolate from\n", g, (double)mGridSize[g], (double)m_zmin[g], m_global_nz[g], b, H,
               m_DRM_blockZtop[b], L.Kmax+1);
      bad = true;
    }
  }
  if ( bad ){
    fflush(stdout);
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }
  #define DRM_BKEY(b,I,J,K) ( base[b] + ( (unsigned long long)((I)+lay[b].lout)*(lay[b].NY+2*lay[b].lout+1) \
                              + (unsigned long long)((J)+lay[b].lout) )*(lay[b].Kmax+1) + (unsigned long long)(K) )

  // ----------------------------------------------------------------------
  // 1 + 2: this rank's nodes and their stencils
  // ----------------------------------------------------------------------
  a_ijk.clear();
  a_grid.clear();
  m_DRM_wPtr.assign(1, 0);
  m_DRM_wVal.clear();
  std::vector<unsigned long long> wKey;
  unsigned long long nOff = 0, nUncovered = 0;
  double badNode[4] = {0, 0, 0, 0};
  for ( int g = 0; g < mNumberOfGrids; g++ ){
    const int b = nb-1-g;
    const double r = mGridSize[g]/m_DRM_blockH[b];
    int ia, ib, ja, jb;
    DRMBoxOnGrid( g, ia, ib, ja, jb );
    const int ilo = std::max( ia, m_iStartInt[g] ), ihi = std::min( ib, m_iEndInt[g] );
    const int jlo = std::max( ja, m_jStartInt[g] ), jhi = std::min( jb, m_jEndInt[g] );
    // the row on the interface at the bottom of a grid is filled by DRMProlongate
    const int khi = ( g == 0 ) ? m_DRM_kMax : m_global_nz[g]-1;
    for ( int i = ilo; i <= ihi; i++ )
    for ( int j = jlo; j <= jhi; j++ )
    for ( int k = 1; k <= khi; k++ ){
      if ( !DRMInData( g, i, j, k ) )
        continue;
      drminterp::Stencil1D sx, sy, sz;
      if ( !drminterp::buildBlockStencil( (i-ia)*r, (j-ja)*r, (k-1)*r, lay[b], tol, sx, sy, sz ) ){
        if ( nUncovered == 0 ){
          badNode[0] = (i-ia)*mGridSize[g];  badNode[1] = (j-ja)*mGridSize[g];
          badNode[2] = m_zmin[g] + (k-1)*mGridSize[g];  badNode[3] = g;
        }
        nUncovered++;
        continue;
      }
      if ( sx.n*sy.n*sz.n > 1 )
        nOff++;
      for ( int p = 0; p < sx.n; p++ )
      for ( int q = 0; q < sy.n; q++ )
      for ( int s = 0; s < sz.n; s++ ){
        wKey.push_back( DRM_BKEY( b, sx.start+p, sy.start+q, sz.start+s ) );
        m_DRM_wVal.push_back( static_cast<float_sw4>( sx.w[p]*sy.w[q]*sz.w[s] ) );
      }
      m_DRM_wPtr.push_back( wKey.size() );
      a_ijk.push_back(i);  a_ijk.push_back(j);  a_ijk.push_back(k);
      a_grid.push_back(g);
    }
  }

  std::vector<unsigned long long> need( wKey );
  std::sort( need.begin(), need.end() );
  need.erase( std::unique( need.begin(), need.end() ), need.end() );

  // ----------------------------------------------------------------------
  // 3: find them in the file ('xyz' is in single precision, hence the tolerance)
  // ----------------------------------------------------------------------
  const double ftol = 1e-3;
  const hsize_t NOROW = (hsize_t)(-1);
  std::vector<hsize_t> rowOf( need.size(), NOROW );
  unsigned long long nOffLattice = 0, nDuplicate = 0;
  for ( hsize_t ix = 0; ix < a_nnodes; ix++ ){
    const int b = nodeBlock[ix];
    if ( b < 0 || b >= nb ){ nOffLattice++; continue; }
    const double H = m_DRM_blockH[b];
    const double cc[3] = { a_xyz[3*ix]/H, a_xyz[3*ix+1]/H, ( a_xyz[3*ix+2] - m_DRM_blockZtop[b] )/H };
    long IJK[3];
    bool ok = true;
    for ( int d = 0; d < 3; d++ ){
      IJK[d] = static_cast<long>( floor(cc[d] + 0.5) );
      if ( fabs(cc[d] - IJK[d]) > ftol )
        ok = false;
    }
    if ( !ok ){ nOffLattice++; continue; }
    const drminterp::BlockLayout& L = lay[b];
    if ( IJK[0] < -L.lout || IJK[0] > L.NX+L.lout || IJK[1] < -L.lout || IJK[1] > L.NY+L.lout ||
         IJK[2] < 0 || IJK[2] > L.Kmax )
      continue;   // a node this run has no use for (for example the rows below the last one it reads)
    const unsigned long long key = DRM_BKEY( b, IJK[0], IJK[1], IJK[2] );
    std::vector<unsigned long long>::const_iterator it = std::lower_bound( need.begin(), need.end(), key );
    if ( it == need.end() || *it != key )
      continue;
    hsize_t& row = rowOf[ it - need.begin() ];
    if ( row != NOROW ) nDuplicate++;
    row = ix;
  }
  #undef DRM_BKEY
  unsigned long long nMissing = 0;
  for ( size_t m = 0; m < need.size(); m++ )
    if ( rowOf[m] == NOROW ) nMissing++;

  unsigned long long loc[4] = { nUncovered, nMissing, nOff, (unsigned long long)(a_ijk.size()/3) };
  unsigned long long glob[4];
  MPI_Allreduce( loc, glob, 4, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD );
  a_nNodes = glob[3];
  if ( nUncovered > 0 )
    printf("Error: rank %d: %llu DRM nodes are not covered by the nodes of the file, e.g. the node of "
           "grid %d at (%g, %g, %g) from the DRM origin\n", m_myRank, nUncovered, (int)badNode[3],
           badNode[0], badNode[1], badNode[2]);
  if ( nMissing > 0 )
    printf("Error: rank %d: %llu nodes needed for the DRM node motions are not in the DRM file\n",
           m_myRank, nMissing);
  if ( proc_zero() && nOffLattice > 0 )
    printf("Error: %llu of the %llu nodes in the DRM file are not on the lattice of their block\n",
           nOffLattice, (unsigned long long)a_nnodes);
  if ( proc_zero() && ( glob[0] > 0 || glob[1] > 0 ) )
    printf("Error: next to a refinement interface the run needs node motions on 10 columns in the 8 "
           "rows above it and on 8 columns in the 8 rows below it (convert_sw4drm.py --nearfine 10,8 "
           "--nearcoarse 8,8), and 4 layers elsewhere\n");
  if ( nDuplicate > 0 && proc_zero() )
    printf("Warning: the DRM file has nodes with the same coordinates in one block; the last one is used\n");
  if ( glob[0] > 0 || glob[1] > 0 || nOffLattice > 0 ){
    fflush(stdout);
    MPI_Abort( MPI_COMM_WORLD, 1 );
  }

  // The table, as in setupDRMInterp: file nodes sorted by row
  std::vector< std::pair<hsize_t, size_t> > byRow( need.size() );
  for ( size_t m = 0; m < need.size(); m++ )
    byRow[m] = std::make_pair( rowOf[m], m );
  std::sort( byRow.begin(), byRow.end() );
  std::vector<int> slotOf( need.size() );
  m_DRM_srcNodes.resize( need.size() );
  for ( size_t q = 0; q < byRow.size(); q++ ){
    m_DRM_srcNodes[q] = byRow[q].first;
    slotOf[ byRow[q].second ] = static_cast<int>(q);
  }
  m_DRM_wIdx.resize( wKey.size() );
  for ( size_t q = 0; q < wKey.size(); q++ )
    m_DRM_wIdx[q] = slotOf[ std::lower_bound( need.begin(), need.end(), wKey[q] ) - need.begin() ];

  unsigned long long nsrc = need.size(), nsrcMax = 0, nw = wKey.size(), nwSum = 0;
  MPI_Allreduce( &nsrc, &nsrcMax, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, MPI_COMM_WORLD );
  MPI_Allreduce( &nw,   &nwSum,   1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD );
  if ( proc_zero() ){
    if ( glob[2] > 0 )
      printf("> Node motions on %d grids: %llu DRM nodes, %llu of them off the grid of the file "
             "(interpolated inside their own block, %.1f file nodes per DRM node on average)\n",
             mNumberOfGrids, glob[3], glob[2], glob[3] > 0 ? (double)nwSum/glob[3] : 0.0);
    else
      printf("> Node motions on %d grids: %llu DRM nodes, all on the grid of the file "
             "(no interpolation)\n", mNumberOfGrids, glob[3]);
    printf("> Busiest rank reads %llu file nodes per time window\n", nsrcMax);
    fflush(stdout);
  }
#endif // USE_HDF5
}
