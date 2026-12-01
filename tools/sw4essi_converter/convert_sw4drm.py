#!/usr/bin/env python3
"""
Modified version of the original convert.py, specifically for use
with SW4 -> SW4 DRM.
"""

# from genericpath import exists
import os
# import sys
import argparse
import h5py
import math
import scipy
from scipy import integrate
import numpy as np
import pandas as pd
import datetime
import time
import matplotlib
import matplotlib.pyplot as plt
matplotlib.rcParams['figure.dpi'] = 150
matplotlib.use('Agg')
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from mpi4py import MPI
import functools
print = functools.partial(print, flush=True) # Don't buffer print
import hdf5plugin # Use this when SW4 output uses ZFP compression, can be installed with "pip install hdf5plugin"

# [PY-1] NEW: chunk layout for 'node_motion_data'. SW4 now reads the node motions
#   one time window at a time (DRM ... window=N), i.e. a few thousand columns of
#   many rows. With the old contiguous layout every row of a window is a separate
#   small read; with chunks of (rows x DRM_CHUNK_TIME) each window read touches
#   whole chunks. Keep DRM_CHUNK_TIME equal to (or a divisor of) the SW4 window.
DRM_CHUNK_ROWS = 192   # 64 nodes x 3 components
DRM_CHUNK_TIME = 512   # time samples per chunk; set with -c/--chunktime

def plot_cube(save_path, cube_definition, x, y, z, view):
    """
    Plots a 3D cube and the grid points of interest specified by 
    the x, y, z arrays.

    Parameters
    ----------
    save_path : str
        Path to where png images of the generated plots will be saved.
    cube_definition : list of tuple
        A list containing four tuples of (float, float, float).
        Each tuple represents:
            - sw4_y_coord (float)
            - sw4_x_coord (float) 
            - sw4_z_coord (float)
        Combined, the four tuples define the 3D cube in the SW4 coordinate frame.
    x, y, z : (N,) np.ndarray
        Contains the (x,y,z) coordinates for the N grid points of interest to plot.
    view : str
        Defines the desired view for the plot. Options are: 'XYZ', 'XZ', or 'XY'.
    """
    cube_definition_array = [
        np.array(list(item))
        for item in cube_definition
    ]

    points = []
    points += cube_definition_array
    vectors = [
        cube_definition_array[1] - cube_definition_array[0],
        cube_definition_array[2] - cube_definition_array[0],
        cube_definition_array[3] - cube_definition_array[0]
    ]

    points += [cube_definition_array[0] + vectors[0] + vectors[1]]
    points += [cube_definition_array[0] + vectors[0] + vectors[2]]
    points += [cube_definition_array[0] + vectors[1] + vectors[2]]
    points += [cube_definition_array[0] + vectors[0] + vectors[1] + vectors[2]]

    points = np.array(points)

    edges = [
        [points[0], points[3], points[5], points[1]],
        [points[1], points[5], points[7], points[4]],
        [points[4], points[2], points[6], points[7]],
        [points[2], points[6], points[3], points[0]],
        [points[0], points[2], points[4], points[1]],
        [points[3], points[6], points[7], points[5]]
    ]

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    faces = Poly3DCollection(edges, linewidths=1, edgecolors='xkcd:grey')
    faces.set_facecolor((0,0,1,0.05))
    ax.add_collection3d(faces)

    # Plot the points themselves to force the scaling of the axes
    ax.scatter(points[:,0], points[:,1], points[:,2], s=0)
    #[(1500, 500, 0), (1700, 500, 0), (1500, 650, 0), (1500, 500, 200)]
    x_min = cube_definition[0][0]
    x_max = cube_definition[1][0]
    y_min = cube_definition[0][1]
    y_max = cube_definition[2][1]
    z_min = cube_definition[0][2]
    z_max = cube_definition[3][2]
    x_len = x_max - x_min
    y_len = y_max - y_min
    z_len = z_max - z_min

    x_plot_min = x_min
    x_plot_max = x_max
    y_plot_min = y_min
    y_plot_max = y_max
    z_plot_min = z_min
    z_plot_max = z_max
    
    #print('plot min/max %.2f %.2f %.2f %.2f %.2f %.2f' %( x_plot_min, x_plot_max, y_plot_min, y_plot_max, z_plot_min, z_plot_max))

    x_y_len_diff = abs(x_len-y_len)
    if x_len < y_len:
        x_plot_min = x_min - x_y_len_diff/2
        x_plot_max = x_max + x_y_len_diff/2
    elif x_len > y_len:
        y_plot_min = y_min - x_y_len_diff/2
        y_plot_max = y_max + x_y_len_diff/2
    else:
        tmp0 = 0.95
        tmp1 = 1+(1-tmp0)
        x_plot_min *= tmp0
        x_plot_max *= tmp1
        y_plot_min *= tmp0
        y_plot_max *= tmp1
        
    #print('plot min/max', x_plot_min, x_plot_max, y_plot_min, y_plot_max, z_plot_min, z_plot_max)
       
    ax.set_xlabel('Y(SW4)')
    ax.set_ylabel('X(SW4)')
    ax.set_zlabel('Z(SW4)')
    ax.set_xlim(x_plot_min, x_plot_max) 
    ax.set_ylim(y_plot_min, y_plot_max) 
    ax.set_zlim(z_plot_max, 0) 
    
    lblsize = 5
    ax.zaxis.set_tick_params(labelsize=lblsize)
    ax.yaxis.set_tick_params(labelsize=lblsize)
    ax.xaxis.set_tick_params(labelsize=lblsize)
    
    # ax.dist = 12
    #ax.set_aspect('equal')
    ax.set_box_aspect(None, zoom=0.5)
    
    ax.text(cube_definition[2][0], cube_definition[2][1], cube_definition[2][2]-z_len*.05, 'SW4-ESSI domain', fontsize=7)

    xcolor = 'xkcd:azure'
    ycolor = 'xkcd:green'
    zcolor = 'xkcd:goldenrod'
    xyzmarker = 'x'
    xyzalpha = 0.1
    markersize=2

    # xs = x + cube_definition[0][1]
    # ys = y + cube_definition[0][0]
    # zs = z + cube_definition[0][2]
    xs = x
    ys = y
    zs = z
    
    #print(xs)
    #print(ys)
    #print(zs)
    
    ax.scatter(ys, xs, zs, c='r', marker='.')
    ax.plot(ys, zs, linestyle = 'None', marker=xyzmarker, markersize=markersize, color=ycolor, zdir='y', zs=y_plot_max, alpha=xyzalpha)
    ax.plot(xs, zs, linestyle = 'None', marker=xyzmarker, markersize=markersize,  color=xcolor, zdir='x', zs=x_plot_min, alpha=xyzalpha)
    ax.plot(ys, xs, linestyle = 'None', marker=xyzmarker, markersize=markersize,  color=zcolor, zdir='z', zs=z_plot_max, alpha=xyzalpha)
    
    if view == 'XZ':
        ax.view_init(azim=0, elev=0)    # XZ
        ax.set_proj_type('ortho')
    elif view == 'XY':
        ax.view_init(azim=0, elev=90)   # XY
        ax.set_proj_type('ortho')
    #ax.view_init(azim=0, elev=-90)   # XZ
    fname = save_path + '/input_coords' + view + '.png'
    plt.savefig(fname)

def plot_coords(
    sbdmn_x0, sbdmn_y0, sbdmn_z0, sbdmn_h, 
    sbdmn_nx, sbdmn_ny, sbdmn_nz, 
    user_sbdmn_x, user_sbdmn_y, user_sbdmn_z, 
    save_path='./'
) -> None:
    """
    Plot user specified grid points along with the DRM domain, 
    and its relative location in the SW4 domain.

    Parameters
    ----------
    sbdmn_x0, sbdmn_y0, sbdmn_z0 : float
        Coordinates that define the origin of the DRM subdomain 
        relative to the SW4 origin.
    sbdmn_h : float
        Grid spacing of the DRM subdomain.
    sbdmn_nx, sbdmn_ny, sbdmn_nz : float
        Defines the number of grid points in the DRM subdomain in the
        x, y, and z directions.
    user_sbdmn_x, user_sbdmn_y, user_sbdmn_z : (N,) np.ndarray
        Contains the (x,y,z) coordinates for the N grid points of interest to plot.
    save_path : str
        The path to save the generated png plots to.
    """
    sw4_start_x = sbdmn_x0
    sw4_end_x   = sbdmn_x0 + (sbdmn_nx-1)*sbdmn_h
    sw4_start_y = sbdmn_y0
    sw4_end_y   = sbdmn_y0 + (sbdmn_ny-1)*sbdmn_h
    sw4_start_z = sbdmn_z0
    sw4_end_z   = sbdmn_z0 + (sbdmn_nz-1)*sbdmn_h

    cube_definition = [ (sw4_start_y,sw4_start_x,sw4_start_z), 
                        (sw4_end_y,sw4_start_x,sw4_start_z), 
                        (sw4_start_y,sw4_end_x,sw4_start_z), 
                        (sw4_start_y,sw4_start_x,sw4_end_z)   ]

    # print(cube_definition)
    plot_cube(save_path, cube_definition, user_sbdmn_x, user_sbdmn_y, user_sbdmn_z, 'XYZ')
    plot_cube(save_path, cube_definition, user_sbdmn_x, user_sbdmn_y, user_sbdmn_z, 'XZ')
    plot_cube(save_path, cube_definition, user_sbdmn_x, user_sbdmn_y, user_sbdmn_z, 'XY')

def convert_to_essi_coord(from_x, from_y, from_z, ref_essi_xyz, ref_sbdmn):
    """
    Converts coordinates from the full SW4 domain coordinate frame
    to the SW4 ssioutput ESSI subdomain coordinate frame (not always the same).
    Carried out effectively as a coordinate offset.
    
    Parameters
    ----------
    from_x, from_y, from_z : np.ndarray
        The (x,y,z) coordinate arrays in the original SW4 coordinate frame to convert from.
    ref_essi_xyz : (3,) np.ndarray
        Contains the coordinates of the ESSI subdomain origin relative to the SW4 coord. frame.
    
    Returns
    -------
    Arrays of (x,y,z) grid point coordinates relative to the ESSI subdomain coordinate frame,
    rounded to 8 decimal points.
    """
    user_essi_x = from_x + ref_sbdmn[0] - ref_essi_xyz[0]
    user_essi_y = from_y + ref_sbdmn[1] - ref_essi_xyz[1]
    user_essi_z = from_z + ref_sbdmn[2] - ref_essi_xyz[2]
    
    return np.round(user_essi_x, decimals=8), np.round(user_essi_y, decimals=8), np.round(user_essi_z, decimals=8)

def get_csv_meta(csv_fname):
    """
    Gets the parameter values from the CSV settings file.

    Parameters
    ----------
    csv_fname : str
        The name/path of the csv file to read the parameters from.

    Returns
    -------
    ref_coord : (3,) np.ndarray
        The subdomain origin in the SW4 coordinate frame.
    start_t : float
        Start time.
    end_t : float
        End time.
    tstep : float
        Time step.
    """
    df = pd.read_csv(csv_fname)

    # reference point, which is the ESSI or OpenSees origin in the SW4 coordinate system
    ref_coord = np.zeros(3)
    ref_coord[0] = df['sbdmnXstart'][0]
    ref_coord[1] = df['sbdmnYstart'][0]
    ref_coord[2] = df['sbdmnZstart'][0]

    # start time and end time for truncation
    start_t = df['startTime'][0]
    end_t = df['endTime'][0]
    tstep = int(df['tstep'][0])

    # print('In csv file: ref_coord, start_t, end_t, rotate_angle:', ref_coord, start_t, end_t, rotate_angle)
    return ref_coord, start_t, end_t, tstep

def get_essi_meta(ssi_fname, verbose):
    """
    Get parameter values from the SW4 "ssioutput" HDF5 data file.

    Returns
    -------
    x0, y0, z0 : float
        Origin of the extracted volumetric data region relative to the
        original full SW4 domain.
    h : float
        Grid spacing of the volumetric data.
    nx, ny, nz : int
        Number of grid points in the x, y, z direction for the extracted data.
    nt : int
        Number of time steps.
    dt : float
        Timestep.
    timeseq : np.ndarray
        The sequence of time from the simulation.
    """
    essiout = h5py.File(ssi_fname, 'r')
    h  = essiout['ESSI xyz grid spacing'][0]
    x0 = essiout['ESSI xyz origin'][0]
    y0 = essiout['ESSI xyz origin'][1]
    z0 = essiout['ESSI xyz origin'][2]
    t0 = essiout['time start'][0]
    dt = essiout['timestep'][0]
    nt = essiout['vel_0 ijk layout'].shape[0]
    nx = essiout['vel_0 ijk layout'].shape[1]
    ny = essiout['vel_0 ijk layout'].shape[2]
    nz = essiout['vel_0 ijk layout'].shape[3]
    ll = essiout['Grid lon-lat origin'][:]
    az = essiout['Grid azimuth'][:]
    t1 = t0 + dt*(nt-1)
    timeseq = np.linspace(t0, t1, nt)
    # print('dt, t0, t1, timeseq =', dt, t0, t1, timeseq)
    essiout.close()
    
    return x0, y0, z0, h, nx, ny, nz, nt, dt, timeseq, ll, az

def get_essi_time_meta(ssi_fname):
    """
    [PY-12] NEW: time metadata of the ESSI file needed to place its samples.

    Returns
    -------
    t0 : float
        'time start', the time of the first stored sample.
    dump_interval : int or None
        'dump interval' (solver steps per stored sample). Only files written by
        an SW4 with [ESSI-4] have it; None for older files, whose 'timestep' is
        the solver dt even if the run used ssioutput dumpInterval > 1.
    """
    essiout = h5py.File(ssi_fname, 'r')
    t0 = float(essiout['time start'][0])
    k = int(essiout['dump interval'][0]) if 'dump interval' in essiout else None
    essiout.close()
    return t0, k

def get_essi_blocks(ssi_fname):
    """
    [PY-20] NEW: the blocks (one per grid) of an ESSI file, see FORMATS.md section 1.

    A file without 'format version' is version 1: one block, the root datasets.
    Block 0 is the top grid (root datasets); block m >= 1 is the group /grid_<m>.

    Returns
    -------
    blocks : list of dict
        per block: 'prefix' (HDF5 path prefix of its datasets), 'h', 'x0', 'y0', 'z0'
        (its ESSI origin), 'nx', 'ny', 'nz', 'chunks' (nt, nx, ny, nz of the HDF5
        chunk), 'ztop' (z of its first row, 0 for block 0), [PY-25] 'has_ghost'
        (all three ghost_c datasets present), 'ghost_chunks'.
    zref : np.ndarray
        'refinement zmax': z of all refinement interfaces of the run (may be empty).
    """
    with h5py.File(ssi_fname, 'r') as f:
        ver = int(f['format version'][0]) if 'format version' in f else 1
        if ver not in (1, 2):
            print('Error: ESSI file format version {} is not supported (1 and 2 are)'.format(ver))
            exit(1)
        nblk = int(f['number of grids'][0]) if ver >= 2 else 1
        zref = np.zeros(0)
        if 'refinement zmax' in f and f['refinement zmax'].shape is not None:   # zero-length or absent: none
            zref = np.atleast_1d(f['refinement zmax'][()]).astype('f8')
        blocks = []
        for m in range(nblk):
            g = f if m == 0 else f['grid_%d' % m]
            dset = g['vel_0 ijk layout']
            o = g['ESSI xyz origin'][:]
            blocks.append({'prefix': '' if m == 0 else 'grid_%d/' % m,
                           'h': float(g['ESSI xyz grid spacing'][0]),
                           'x0': float(o[0]), 'y0': float(o[1]), 'z0': float(o[2]),
                           'nx': dset.shape[1], 'ny': dset.shape[2], 'nz': dset.shape[3],
                           'chunks': tuple(int(c) for c in (dset.chunks or dset.shape)),
                           'ztop': 0.0 if m == 0 else float(o[2])})
            if dset.shape[0] != f['vel_0 ijk layout'].shape[0]:
                print('Error: block {} has {} time samples, block 0 has {}'.format(m, dset.shape[0], f['vel_0 ijk layout'].shape[0]))
                exit(1)
            # [PY-25] NEW: optional ghost row below the block (FORMATS.md 3.1): all three or none
            gnames = ['ghost_%d ijk layout' % c for c in range(3)]
            nhave = sum(1 for n in gnames if n in g)
            blocks[-1]['has_ghost'] = (nhave == 3)
            blocks[-1]['ghost_partial'] = (0 < nhave < 3)
            if nhave == 3:
                gd = g[gnames[0]]
                for n in gnames:
                    if g[n].shape != (dset.shape[0], dset.shape[1], dset.shape[2], 1):
                        print('Error: dataset {}{} has shape {}, expected {}'.format(blocks[-1]['prefix'], n, g[n].shape, (dset.shape[0], dset.shape[1], dset.shape[2], 1)))
                        exit(1)
                blocks[-1]['ghost_chunks'] = tuple(int(c) for c in (gd.chunks or gd.shape))
    return blocks, zref

def check_drm_config(blocks, zref, origin, xyz_len, drm_h, mpi_rank, near_coarse_rows=1):
    """
    [PY-21] NEW: checks of the DRM box against the blocks of the ESSI file (the
    node file is only built from nodes that lie on the grid of their block).

    Returns the index of the block that holds the box bottom (z = Lz) and the node
    spacing of each block 0 .. that index. Rank 0 prints the error, every rank exits.
    """
    def fail(*lines):
        if mpi_rank == 0:
            for line in lines:
                print(line)
        exit(1)
    tol = 1e-6
    nb = len(blocks)
    Lx, Ly, Lz = xyz_len
    ztops = [b['ztop'] for b in blocks]
    # all interfaces: those of the run (refinement zmax) and the tops of the blocks in the file
    interfaces = sorted(set([round(float(z), 8) for z in zref] + [round(z, 8) for z in ztops[1:]]))
    hmin = min(b['h'] for b in blocks)
    for z in interfaces:
        if abs(Lz - z) < tol*hmin:
            fail('Error: the box bottom Lz = {:g} lies exactly on the refinement interface at z = {:g}.'.format(Lz, z),
                 '       Move it into a grid: Lz <= {:g} (3 spacings above the interface of the grid above) or'.format(z),
                 '       deeper than the interface by at least 4 spacings of the grid below.')
    ibot = sum(1 for z in interfaces if z < Lz)
    if ibot > nb - 1:
        fail('Error: the box bottom Lz = {:g} is below the refinement interface at z = {:g}, whose grid is not in'.format(Lz, interfaces[nb-1]),
             '       the ESSI file (it holds {} grid(s)). Increase depth in ssioutput beyond {:g} (plus the'.format(nb, Lz),
             '       outside layers), or reduce Lz.')
    blk = blocks[ibot]
    hB = blk['h']
    single = (nb == 1)
    # [PY-10] a one-grid file may still be used with h a whole multiple of its spacing, as before
    hn = drm_h if single else hB
    if single:
        q = drm_h/hB
        if abs(q - round(q)) > tol:
            fail('Error: DRM h = {:g} is not a whole multiple of the ESSI spacing {:g}.'.format(drm_h, hB))
    elif abs(drm_h - hB) > 1e-9*hB:
        fail('Error: DRM h = {:g}, but the box bottom Lz = {:g} lies in block {} (z from {:g}), whose spacing is {:g}.'.format(drm_h, Lz, ibot, blk['ztop'], hB),
             '       Set h = {:g} in the DRM configuration.'.format(hB))
    # x0, y0 on the lattice of the bottom block; this also aligns all finer blocks
    for name, v, o in (('x0', origin[0], blk['x0']), ('y0', origin[1], blk['y0'])):
        q = (v - o)/hB
        if abs(q - round(q)) > tol:
            fail('Error: the box origin {} = {:g} is not on the grid of block {} (spacing {:g}, grid starts at {:g}).'.format(name, v, ibot, hB, o),
                 '       Use {} = {:g} (nearest grid point).'.format(name, o + round(q)*hB))
    for name, L in (('Lx', Lx), ('Ly', Ly)):
        q = L/hn
        if abs(q - round(q)) > tol:
            fail('Error: {} = {:g} is not a whole multiple of the spacing {:g} of block {} ({:g} cells).'.format(name, L, hn, ibot, q),
                 '       Use {} = {:g}.'.format(name, round(q)*hn))
    q = (Lz - blk['ztop'])/hn
    if abs(q - round(q)) > tol:
        fail('Error: Lz - (top of block {}) = {:g} - {:g} is not a whole multiple of the spacing {:g} ({:g} cells).'.format(ibot, Lz, blk['ztop'], hn, q),
             '       Use Lz = {:g}.'.format(blk['ztop'] + round(q)*hn))
    # [PY-25] CHANGED: 4 spacings became R_coarse + 3 (the rows of the near-coarse zone and 3 more)
    need = near_coarse_rows + 3
    if ibot > 0 and Lz - blk['ztop'] < need*hn - tol*hn:
        fail('Error: the box bottom Lz = {:g} is only {:g} spacings below the top of block {} (z = {:g}); at least {}'.format(Lz, (Lz - blk['ztop'])/hn, ibot, blk['ztop'], need),
             '       spacings are needed (the {} rows of the near-coarse zone and 3 more). Use Lz >= {:g} ({} spacings of {:g}).'.format(near_coarse_rows, blk['ztop'] + need*hn, need, hn))
    deeper = [z for z in interfaces if z > Lz]
    if deeper and deeper[0] - Lz < 3*hn - tol*hn:
        fail('Error: the box bottom Lz = {:g} is only {:g} spacings above the refinement interface at z = {:g}.'.format(Lz, (deeper[0] - Lz)/hn, deeper[0]),
             '       The interpolation in SW4 needs 3 spacings of {:g} between them. Use Lz <= {:g}.'.format(hn, deeper[0] - 3*hn))
    for b in range(ibot):   # the rows of every block above the bottom block end on its interface
        q = (ztops[b+1] - ztops[b])/blocks[b]['h']
        if abs(q - round(q)) > tol:
            fail('Error: block {} spans {:g} to {:g}, not a whole number of its spacing {:g}: the ESSI file is inconsistent.'.format(b, ztops[b], ztops[b+1], blocks[b]['h']))
    return ibot, [b['h'] for b in blocks[:ibot+1]] if not single else [drm_h]

def write_to_hdf5_range(h5_fname, gname, dname, data, mystart, myend):
    """
    Writes data to the hdf5 file within a given range.

    Parameters
    ----------
    h5_fname : str
        The filename for the hdf5 file to write into.
    gname : str
        The HDF5 file group to write the data into. If
        writing into the base file, gname = '/'.
    dname : str
        Name of the data being written into the file.
    data : np.ndarray
        The data to be written.
    mystart, myend : int
        The indices of the dataset within the hdf5 file to
        which the data will be written.
    """
    h5file = h5py.File(h5_fname, 'r+')
    if gname == '/':
        dset = h5file[dname]
    else:
        grp = h5file[gname]
        dset = grp[dname]

    #print('write_to_hdf5_range, data shape:', data.shape, 'dset shape:', dset.shape)
    #print('mystart=%d, myend=%d' %(mystart, myend))
    dset[mystart:myend, :] = data[:]
    h5file.close()

def write_to_hdf5_range_2d(h5_fname, gname, dname, data, mystart, myend):
    """
    Writes 2D data to the hdf5 file within a given range.
    """
    h5file = h5py.File(h5_fname, 'r+')
    if gname == '/':
        dset = h5file[dname]
    else:
        grp = h5file[gname]
        dset = grp[dname]

    #print('mystart=%d, myend=%d' %(mystart, myend))
    dset[mystart:myend,:] = data[:,:]
    h5file.close()

def write_node_runs(h5_fname, idx, xyz_part, motion_part):
    """
    [PY-22] NEW: writes the nodes of this rank at their own positions in the file.
    idx : increasing global node numbers of this rank's nodes; xyz_part (n,3) and
    motion_part (3n,nt) are their rows. The nodes of a rank are not contiguous
    in the file (it is ordered block by block, not by rank), so each run of
    consecutive node numbers is written by itself. For one rank that is a single
    write of everything, as before.
    """
    idx = np.asarray(idx, dtype=np.int64)
    if len(idx) == 0:
        return
    brk = np.flatnonzero(np.diff(idx) != 1) + 1
    run_start = np.concatenate(([0], brk))
    run_end = np.concatenate((brk, [len(idx)]))
    with h5py.File(h5_fname, 'r+', rdcc_nbytes=128*1024**2) as h5file:
        xyz_dset, mot_dset = h5file['xyz'], h5file['node_motion_data']
        for s, e in zip(run_start, run_end):
            a = int(idx[s])
            xyz_dset[a:a+(e-s), :] = xyz_part[s:e, :]
            mot_dset[3*a:3*(a+(e-s)), :] = motion_part[3*s:3*e, :]

def create_hdf5_csv(
    h5_fname, ncoord, tsteprange, 
    essi_dt, out_h,
    gen_vel, gen_acc, gen_dis,
    lonlat, az, sbdmn_0, sbdmn_len,
    essi_h=None, layers_in=4, layers_out=0, peak=None, blk_meta=None
) -> None:
    """
    Sets up the HDF5 file to save node motions into.

    [PY-10] CHANGED: the 'h' dataset is the spacing of the DRM nodes in this
    file (out_h, the h from the DRM config CSV), not the ESSI spacing. SW4 builds
    the whole DRM grid from 'h', so it must match the node spacing. The ESSI
    spacing is kept as 'essi_h' for reference only; SW4 does not read it.
    """
    h5file = h5py.File(h5_fname, 'w')
    tstart, tend, tstep = (tsteprange[0]+1)*essi_dt, (tsteprange[-1]+1)*essi_dt, tsteprange.step
    nstep = len(tsteprange)
    dt = tstep*essi_dt
    
    print('Create HDF5 file with ', ncoord, ' coordinates, ', nstep, ' steps')
    # [PY-2] CHANGED: chunked instead of contiguous (see [PY-1])
    chunks = (min(DRM_CHUNK_ROWS, ncoord*3), min(DRM_CHUNK_TIME, nstep))
    print('node_motion_data chunk shape:', chunks)
    dset = h5file.create_dataset('node_motion_data', (ncoord*3, nstep), dtype='f4', chunks=chunks)
    dset = h5file.create_dataset('xyz', (ncoord, 3), dtype='f4')
    
    # use array form [dt] instead of scalar dt, so that it has a shape and facilitate postprocessing
    dset = h5file.create_dataset('dt', data=[dt], dtype='f8')
    dset = h5file.create_dataset('h', data=[out_h], dtype='f8')   # [PY-10]
    if essi_h is not None:
        dset = h5file.create_dataset('essi_h', data=[essi_h], dtype='f8')   # [PY-10] reference only

    dset = h5file.create_dataset('t_start', data=[dt], dtype='f8')
    dset = h5file.create_dataset('t_end', data=[tend - tstart + dt], dtype='f8')
    dset = h5file.create_dataset('grid_lon_lat', data=lonlat, dtype='f8')
    dset = h5file.create_dataset('grid_az', data=az, dtype='f8')
    dset = h5file.create_dataset('drm_origin', data=sbdmn_0, dtype='f8')
    dset = h5file.create_dataset('drm_shape', data=sbdmn_len, dtype='f8')
    # [PY-16] NEW: layers of nodes inside / outside the DRM box. SW4 reads these to
    #   tell the 4 main layers of the DRM shell from the auxiliary layers that only
    #   serve its interpolation. drm_origin and drm_shape still describe the box
    #   itself, so SW4's grid does not depend on the layer counts.
    dset = h5file.create_dataset('layers_in', data=[layers_in], dtype='i4')
    dset = h5file.create_dataset('layers_out', data=[layers_out], dtype='i4')
    # [PY-17] NEW: peak |motion| per component over all nodes (reference only)
    if peak is not None:
        dset = h5file.create_dataset('peak_motion', data=peak, dtype='f8')
    # [PY-21] NEW: format version 2, the blocks of the file (FORMATS.md section 2).
    #   Nodes are ordered block by block, block 0 (top grid) first.
    if blk_meta is not None:
        nblk = len(blk_meta['block_h'])
        h5file.create_dataset('format_version', data=[2], dtype='i4')
        h5file.create_dataset('n_blocks', data=[nblk], dtype='i4')
        h5file.create_dataset('node_block', data=blk_meta['node_block'], dtype='i4')
        h5file.create_dataset('block_h', data=blk_meta['block_h'], dtype='f8')
        h5file.create_dataset('block_ztop', data=blk_meta['block_ztop'], dtype='f8')
        h5file.create_dataset('block_zbot', data=blk_meta['block_zbot'], dtype='f8')
        h5file.create_dataset('block_node_start', data=blk_meta['block_node_start'], dtype='i8')
        h5file.create_dataset('block_layers_in', data=[layers_in]*nblk, dtype='i4')
        h5file.create_dataset('block_layers_out', data=[layers_out]*nblk, dtype='i4')
        h5file.create_dataset('refinement_zmax', data=np.asarray(blk_meta['refinement_zmax'], dtype='f8'))
        # [PY-25] NEW: ghost-row nodes and the widening next to interfaces (FORMATS.md 3.2)
        h5file.create_dataset('node_ghost', data=blk_meta['node_ghost'], dtype='i1')
        h5file.create_dataset('block_ghost_start', data=blk_meta['block_ghost_start'], dtype='i8')
        h5file.create_dataset('near_fine', data=blk_meta['near_fine'], dtype='i4')
        h5file.create_dataset('near_coarse', data=blk_meta['near_coarse'], dtype='i4')
    
    h5file.close()

def coord_to_chunkid(x, y, z, chk_x, chk_y, chk_z, nchk_x, nchk_y, nchk_z):
    val = int(np.floor(x/chk_x)*nchk_y*nchk_z + np.floor(y/chk_y)*nchk_z + np.floor(z/chk_z))
    #print('coord_to_chunkid:', x, y, z, chk_x, chk_y, chk_z, nchk_x, nchk_y, nchk_z, val)
    return val

def chunkid_to_start(cid, chk_x, chk_y, chk_z, nchk_x, nchk_y, nchk_z):
    #print('cid2:', cid, chk_x, chk_y, chk_z, nchk_x, nchk_y, nchk_z)
    x = math.floor(cid / (nchk_z * nchk_y))
    y = math.floor((cid - x*nchk_z*nchk_y) / nchk_z)
    z = cid - y*nchk_z - x*nchk_z*nchk_y
    return int(x*chk_x), int(y*chk_y), int(z*chk_z)

def get_nchunk_from_coords(x, y, z, node_block, chk, nchk):
    """
    [PY-23] CHANGED: chunks are numbered per block; a chunk is the pair (block, cid).
    chk[b] = (chk_x, chk_y, chk_z) and nchk[b] = (nchk_x, nchk_y, nchk_z) of block b.
    The pairs are numbered in the order the nodes first need them (as before).
    """
    if len(x) != len(y) or len(y) != len(z):
        print('Not equal sizes of the x,y,z coordinates array')
    chk_ids = {}
    cnt = 0
    for i in range(0, len(x)):
        b = int(node_block[i])
        cid = (b, coord_to_chunkid(x[i], y[i], z[i], *chk[b], *nchk[b]))
        if cid not in chk_ids:
            chk_ids[cid] = cnt
            cnt += 1
    return len(chk_ids), chk_ids

def coord_to_str_3d(x, y, z):
    return str(x)+','+str(y)+','+str(z)

def node_key(b, x, y, z):
    """[PY-23] key of the series of the node at grid index (x, y, z) of block b"""
    return str(b) + ':' + coord_to_str_3d(int(x), int(y), int(z))

def str_to_coord_3d(s):
    val = s.split(',')
    return int(val[0]), int(val[1]), int(val[2])
    
def read_hdf5_by_chunk(ssi_fname, data_dict, comp, cids_dict, blocks, chk, nchk, mpi_rank, verbose, peak=None, keep=None):
    """
    Reads the series of this rank's nodes, one ESSI chunk at a time.

    [PY-23] CHANGED: the ESSI file can hold several blocks. cids_dict is keyed by
      (block, chunk id), data_dict by 'block:x,y,z' (indices in the block's own
      dataset 'vel_<comp> ijk layout' under blocks[block]['prefix']), chk[b] and
      nchk[b] are the chunk and chunk-count shapes (x, y, z) of block b; the time
      chunk is blocks[b]['chunks'][0]. Everything else is as for one block.

    [PY-17] peak : optional (3,) array. peak[comp] is raised to the largest
      |value| of the node series as they are read (all ESSI time steps of the
      DRM nodes this rank reads, before any downsampling in time).

    [PY-18] CHANGED: the nodes of a chunk are taken out of each chunk read with
      one array operation, instead of a Python loop over the nodes for every
      time slice of every chunk (nodes x time slices x 3 iterations, which
      dominated the run time for millions of nodes; the per-node peak added in
      [PY-17] made each of those iterations several times slower still). The
      values read are the same. Rank 0 also prints its progress, so a long read
      no longer looks like a hang.

    [PY-19] keep : optional range of ESSI time-step indices to retain (the
      samples that --tstep keeps). When given, only those samples of each chunk
      read are stored, so a node's series in data_dict has len(keep) samples
      instead of all ESSI time steps. Memory per rank drops by about the --tstep
      factor. Every chunk is still read in full, and the peak is still taken
      over all of its time steps, before the other samples are dropped.
    """
    fid = h5py.File(ssi_fname, 'r')
    ncid = len(cids_dict)
    t_begin = time.time()
    next_report = 0.1
    for icid, cids_key in enumerate(cids_dict):
        ib, cids_iter = cids_key
        dset_name = blocks[ib]['prefix'] + blocks[ib].get('field', 'vel') + '_' + str(int(comp)) + ' ijk layout'   # [PY-26] 'ghost' for ghost-row readers
        dset = fid[dset_name]
        chk_t = blocks[ib]['chunks'][0]
        chk_x, chk_y, chk_z = chk[ib]
        nt_all = dset.shape[0]
        nread = math.ceil(nt_all / chk_t)
        start_x, start_y, start_z = chunkid_to_start(cids_iter, chk_x, chk_y, chk_z, *nchk[ib])
        # positions of this chunk's nodes inside the chunk (built once per chunk)
        keys = list(cids_dict[cids_key])
        loc = np.array([str_to_coord_3d(k.split(':', 1)[1]) for k in keys], dtype=np.int64).reshape(-1, 3)
        xi, yi, zi = loc[:, 0] % chk_x, loc[:, 1] % chk_y, loc[:, 2] % chk_z
        if keep is None:
            keep = range(0, nt_all)
        block = np.empty((len(keep), len(keys)), dtype=dset.dtype)   # kept samples of this chunk's nodes
        for start_t in range(0, nread): 
            # print('Read chunk cid =', cids_iter, start_x, chk_x, start_y, chk_y, start_z, chk_z)
            starttime = time.time()
            chk_data = dset[int(chk_t*start_t):int(chk_t*(start_t+1)), int(start_x):int(start_x+chk_x), int(start_y):int(start_y+chk_y), int(start_z):int(start_z+chk_z)]
            endtime = time.time()
            if verbose: 
                # print('Rank', mpi_rank, 'read: cid', cids_iter, dset_name, ',time sub chunk', start_t+1, '/', nread, 'time:', endtime-starttime)
                print('Rank {:3d} read: chunk cid {:4d} {}, time slice {:3d}/{} took {:.3f}s'.format(mpi_rank, cids_iter, dset_name, start_t+1, nread, endtime-starttime))
                #sys.stdout.flush()

            # assign values from the chunk to its nodes: one gather for all of them
            vals = chk_data[:, xi, yi, zi]
            if peak is not None and vals.size > 0:   # [PY-17] over ALL time steps read
                peak[int(comp)] = max(peak[int(comp)], float(np.max(np.abs(vals))))
            # [PY-19] store only the kept samples that fall in this time slice:
            #   global step g = keep.start + m*keep.step, t0 <= g < t1, is row
            #   g - t0 of vals and row m of block
            t0 = int(chk_t*start_t); t1 = t0 + vals.shape[0]
            m0 = max(0, -((keep.start - t0)//keep.step))          # first m with g >= t0
            m1 = min(len(keep), -((keep.start - t1)//keep.step))  # first m with g >= t1
            if m1 > m0:
                g0 = keep.start + m0*keep.step
                block[m0:m1, :] = vals[g0 - t0 : t1 - t0 : keep.step, :]
        # hand each node its series (a column of block)
        for j, coord_str in enumerate(keys):
            data_dict[coord_str] = block[:, j]
        if mpi_rank == 0 and ncid > 0 and (icid+1)/ncid >= next_report:
            print('Rank 0: read {} of its {} chunks of {} ({:.0f} s so far)'.format(icid+1, ncid, dset_name, time.time()-t_begin))
            while (icid+1)/ncid >= next_report:
                next_report += 0.1
    fid.close()

def get_essi_compression(ssi_fname, dname='vel_0 ijk layout'):
    """
    [PY-17] NEW: how the ESSI node series are compressed.

    Returns a dict with 'kind': 'none', 'lossless' (gzip, szip, ZFP reversible),
    'zfp-accuracy', 'zfp-precision', 'zfp-rate' or 'unknown', a 'text' description,
    and for 'zfp-accuracy' the 'tolerance' ZFP actually uses.

    SW4 writes ZFP data through the H5Z-ZFP filter (id 32013). The filter stores
    the ZFP stream header in the dataset's filter parameters: after the 32-bit
    magic 'zfp'+codec and 52 bits describing the array come 12 bits with the
    compression mode. For the fixed-accuracy mode (ssioutput zfp-accuracy=tol)
    these hold the exponent e of the tolerance, which ZFP rounds down to a power
    of two: 2^e <= tol < 2^(e+1). Every stored value is within 2^e of the
    original, in the units of the field.
    """
    info = {'kind': 'none', 'text': 'not compressed', 'tolerance': None}
    try:
        with h5py.File(ssi_fname, 'r') as f:
            plist = f[dname].id.get_create_plist()   # [PY-23] dname: dataset of any block
            for i in range(plist.get_nfilters()):
                fid, flags, cd, name = plist.get_filter(i)
                if fid == 32013:
                    info = {'kind': 'unknown', 'text': 'ZFP (settings not recognised)', 'tolerance': None}
                    if len(cd) >= 4 and (cd[1] & 0xffffff) == 0x70667a:   # 'zfp'
                        mode = (cd[3] >> 20) & 0xfff
                        if mode < 2048:
                            info = {'kind': 'zfp-rate', 'text': 'ZFP fixed rate', 'tolerance': None}
                        elif mode < 2176:
                            info = {'kind': 'zfp-precision', 'tolerance': None,
                                    'text': 'ZFP fixed precision ({} bit planes)'.format(mode - 2047)}
                        elif mode == 2176:
                            info = {'kind': 'lossless', 'text': 'ZFP reversible (lossless)', 'tolerance': None}
                        elif mode < 4095:
                            e = mode - 3251
                            info = {'kind': 'zfp-accuracy', 'tolerance': 2.0**e,
                                    'text': 'ZFP fixed accuracy, tolerance 2^{} = {:.3g} (zfp-accuracy from {:.3g} up to {:.3g} in the SW4 input)'.format(
                                        e, 2.0**e, 2.0**e, 2.0**(e+1))}
                    return info
                elif fid in (1, 4, 2, 3):      # deflate, szip, shuffle, fletcher32
                    if fid in (1, 4):
                        info = {'kind': 'lossless', 'text': 'lossless ({})'.format('gzip' if fid == 1 else 'szip'), 'tolerance': None}
                else:
                    info = {'kind': 'unknown', 'tolerance': None,
                            'text': 'filter {} ({})'.format(fid, name.decode(errors='replace') if isinstance(name, bytes) else name)}
    except Exception as err:
        info = {'kind': 'unknown', 'text': 'could not be read ({})'.format(err), 'tolerance': None}
    return info

def surface_noise_factor(npts, frac=0.5):
    """
    [PY-17] Worst-case factor by which errors in the node values grow when SW4
    interpolates with a one-sided npts-point stencil just below the free surface
    (the sum of the absolute Lagrange weights at depth frac of a node spacing).
    Everywhere else the factor is between 1 and about 1.7.
    """
    total = 0.0
    for i in range(npts):
        w = 1.0
        for j in range(npts):
            if j != i:
                w *= (frac - j)/(i - j)
        total += abs(w)
    return total

def report_peak_and_zfp(ssi_fname, peak, layers_in, layers_out, target=1e-4, dnames=('vel_0 ijk layout',)):
    """
    [PY-17] NEW: prints the peak of the extracted node motions and what the
    compression of the ESSI file means for them, with a zfp-accuracy to use.

    ZFP's accuracy tolerance is absolute (same units as the motions), so whether
    it is tight enough depends on how large the motions at the DRM box are. The
    recommendation keeps the compression error at or below `target` (1e-4, i.e.
    0.01 %) of the peak motion at the DRM nodes, which is below the error of the
    interpolation in SW4 at 8 points per wavelength.
    """
    pmax = float(np.max(peak))
    print('\n--- Peak node motion and ESSI compression ---')
    print('Peak |motion| over the DRM nodes, all ESSI time steps: x {:.4g}, y {:.4g}, z {:.4g}  (largest: {:.4g})'.format(
        peak[0], peak[1], peak[2], pmax))
    # [PY-23] CHANGED: compression is read for each block (dnames: one dataset per
    #   block); one line if all blocks agree, else one per block, and the
    #   recommendation below is for the block with the coarsest compression
    comps = [get_essi_compression(ssi_fname, d) for d in dnames]
    if all(c == comps[0] for c in comps):
        comp = comps[0]
        print('ESSI file compression: ' + comp['text'])
    else:
        for b, c in enumerate(comps):
            print('ESSI file compression, block {}: {}'.format(b, c['text']))
        def _coarseness(c):
            return (2, 0) if c['kind'] not in ('none', 'lossless', 'zfp-accuracy') else \
                   ((1, c['tolerance']) if c['kind'] == 'zfp-accuracy' else (0, 0))
        comp = max(comps, key=_coarseness)
        print('The report below is for the block with the coarsest compression ({}).'.format(comp['text']))
    if pmax <= 0:
        print('All node motions are zero: no zfp-accuracy recommendation.')
        return
    rec = 10.0**math.floor(math.log10(target*pmax) + 1e-12)
    npts = min(layers_in + layers_out, 8)
    amp = surface_noise_factor(npts)
    if comp['kind'] == 'zfp-accuracy':
        rel = comp['tolerance']/pmax
        print('  Error bound from compression: {:.3g} = {:.3g} % of the peak motion.'.format(comp['tolerance'], 100*rel))
        print('  (This is ZFP\'s guaranteed bound; its actual error is usually several times smaller.)')
        print('  Where SW4 interpolates in space, the bound grows by up to {:.1f}x for nodes just below the free'.format(amp))
        print('  surface ({}-point stencil for this file\'s {} layers; about 1.7x or less elsewhere): {:.3g} % of the peak.'.format(
            npts, layers_in + layers_out, 100*rel*amp))
        if rel <= target*1.0001:
            print('  -> OK: the tolerance is at or below {:.3g} % of the peak. No change needed.'.format(100*target))
        elif rel <= 10*target:
            print('  -> Acceptable, but comparable to the interpolation error in SW4. For {:.3g} % of the peak,'.format(100*target))
            print('     rerun the base simulation with: ssioutput ... zfp-accuracy={:g}'.format(rec))
        else:
            print('  -> TOO COARSE for these motions: the compression error can exceed {:.3g} % of the peak.'.format(1000*target))
            print('     Rerun the base simulation with: ssioutput ... zfp-accuracy={:g}'.format(rec))
    elif comp['kind'] in ('none', 'lossless'):
        print('  -> No compression error. If you compress the ESSI output of a run like this one,')
        print('     zfp-accuracy={:g} keeps the error at or below {:.3g} % of the peak motion.'.format(rec, 100*target))
    else:
        print('  -> The error of this compression cannot be bounded from the file. With the fixed-accuracy')
        print('     mode, zfp-accuracy={:g} would keep it at or below {:.3g} % of the peak motion.'.format(rec, 100*target))
    print('  (The recommendation is the power of ten at or below {:g} x the peak motion.)\n'.format(target))

def report_interface_continuity(comm, mpi_rank, node_block, x, y, z, hs, ztops, owner, key_of, series, nsteps, pmax):
    """
    [PY-24] NEW: informational check, never fatal. On each interface row, the shell
    nodes that exist in both blocks at the same x, y, z (every second point of the
    fine block) are compared: the largest |fine - coarse| over the kept time samples
    and the same as a fraction of the peak motion pmax. Collective: the series of
    a pair may be on different ranks, so the pairs are collected on rank 0 in
    batches (sum of buffers that are zero except where a rank owns the node).
    x, y, z : node coordinates relative to the DRM origin; hs : node spacing of each
    block; ztops : z of the first row of each block; owner : rank that read each
    node; key_of(g) : key of node g in the series dicts (3 components).
    """
    lines = []
    for b in range(len(ztops) - 1):
        zi = ztops[b+1]
        # block b (above) is the fine one, block b+1 (below) the coarse one
        r = hs[b+1]/hs[b]
        if abs(r - round(r)) > 1e-6:
            lines.append('Interface z = {:g} (blocks {}|{}): spacings {:g} and {:g} are not a whole ratio, not compared.'.format(zi, b, b+1, hs[b], hs[b+1]))
            continue
        tol = 1e-6*hs[b]
        ia = np.flatnonzero((node_block == b) & (np.abs(z - zi) < tol))
        ib = np.flatnonzero((node_block == b+1) & (np.abs(z - zi) < tol))
        u = hs[b]
        def pkey(g):
            return (np.rint(x[g]/u).astype(np.int64) + 2**24)*2**26 + (np.rint(y[g]/u).astype(np.int64) + 2**24)
        _, ja, jb = np.intersect1d(pkey(ia), pkey(ib), return_indices=True)
        pa, pb = ia[ja], ib[jb]   # pa: node in the fine block b, pb: the same point in the coarse block b+1
        nbatch = max(1, int(64e6 // (24*max(nsteps, 1))))
        maxdiff = 0.0
        for s0 in range(0, len(pa), nbatch):
            ga, gb = pa[s0:s0+nbatch], pb[s0:s0+nbatch]
            buf = np.zeros((len(ga), 2, 3, nsteps), dtype='f4')
            for p in range(len(ga)):
                for side, g in ((0, ga[p]), (1, gb[p])):
                    if owner[g] == mpi_rank:
                        k = key_of(g)
                        for c in range(3):
                            buf[p, side, c, :] = series[c][k]
            tot = np.zeros_like(buf) if mpi_rank == 0 else None
            comm.Reduce(buf, tot, op=MPI.SUM, root=0)
            if mpi_rank == 0:
                maxdiff = max(maxdiff, float(np.max(np.abs(tot[:, 1].astype('f8') - tot[:, 0].astype('f8')))))
        lines.append('Interface z = {:g} (blocks {}|{}): {} nodes stored in both blocks; largest |fine - coarse| = {:.4g} = {:.3g} of the peak motion.'.format(
            zi, b, b+1, len(pa), maxdiff, maxdiff/pmax if pmax > 0 else 0.0))
    if mpi_rank == 0:
        print('\n--- Continuity across refinement interfaces (information only) ---')
        for line in lines:
            print(line)
        print('SW4 enforces continuity of the motion across an interface, so a value well above the compression error points to compression or to a problem with the file.\n')

def generate_acc_dis_time(ssi_fname,
    subdomain_origin, subdomain_xyz_len,
    user_x0, user_y0, user_z0, n_coord,
    start_t, end_t, tstep,
    gen_vel, gen_acc, gen_dis,
    verbose, plot_only, output_fname,
    mpi_rank, mpi_size, output_format,
    drm_h=None,
    essi_dump_interval=0,
    layers_in=4, layers_out=0,
    blocks=None, node_block=None, blk_meta=None,
) -> None:
    """
    The function which does the extraction of DRM boundary data and
    saves the extracted data into a hdf5 file for use with DRM.

    [PY-10] drm_h : float, optional
        Spacing of the DRM nodes (user_x0, ...). Written to the output 'h'
        dataset, which SW4 uses as the DRM grid spacing. None -> ESSI spacing.

    [PY-13] essi_dump_interval : int, optional
        For ESSI files from an SW4 without [ESSI-4] only: the ssioutput
        dumpInterval the source run used. 0 or 1 = every step (the default).

    Parameters
    ----------
    ssi_fname : str
        Filename of SW4 ssioutput file to extract data from.
    subdomain_origin : list of float
        The origin for the subdomain reference frame that we want to extract
        motions from. This origin coordinate is in the coordinate frame of
        the original SW4 simulation domain.
    user_x0, user_y0, user_z0 : np.ndarray
        Arrays containing the node coords (in the subdomain ref. frame) that
        we want to extract motions from.
    """
    # Read ESSI metadata
    essi_x0, essi_y0, essi_z0, essi_h,  essi_nx, essi_ny, essi_nz,\
        essi_nt, essi_dt, essi_timeseq, essi_lonlat, essi_az = get_essi_meta(ssi_fname, verbose)
    essi_x_len_max = (essi_nx-1) * essi_h
    essi_y_len_max = (essi_ny-1) * essi_h
    essi_z_len_max = (essi_nz-1) * essi_h
    
    # [PY-10] NEW: spacing written to the output file. SW4 sets its DRM grid
    #   spacing from it, so it has to be the spacing the nodes were generated on.
    out_h = essi_h if drm_h is None else float(drm_h)
    # [PY-26] blocks = the real blocks, then one reader per ghost row (blk['field'] == 'ghost');
    #   node_block holds the reader of each node, blk_meta['node_block'] its real block
    nreal = len(blk_meta['block_h'])
    if mpi_rank == 0 and nreal > 1:   # [PY-21] per-block spacings are reported in convert_drm
        print('DRM node spacing h = {:g} (spacing of the block that holds the box bottom; top block: {:g}).'.format(out_h, essi_h))
    elif mpi_rank == 0:
        if abs(out_h - essi_h) > 1e-9*essi_h:
            print('DRM node spacing h = {:g} differs from ESSI spacing h = {:g} (ratio {:g}). '
                  'This script does not interpolate: every node must lie on the ESSI grid.'.format(
                      out_h, essi_h, out_h/essi_h))
        else:
            print('DRM node spacing h = {:g} (same as ESSI).'.format(out_h))

    # [PY-12] NEW: ESSI time convention. SW4 stores ESSI sample i at
    #   t = (i+1)*essi_dt (the first sample is the first stored cycle, not t = 0),
    #   and SW4's DRM code places output column m at t = (m+1)*dt. Everything
    #   below relies on 'time start' == essi_dt, so check it.
    # [PY-13] NEW: ESSI files from an SW4 without [ESSI-4] record the solver dt
    #   as 'timestep' even when ssioutput used dumpInterval=k > 1. For those,
    #   -k/--essidumpinterval gives k: the sample spacing and first-sample time
    #   are scaled by k, and the last sample is dropped, since that SW4 could
    #   overwrite it with the solution at the final step (fixed by [ESSI-3]).
    essi_t0, essi_k = get_essi_time_meta(ssi_fname)
    essi_nt_use = essi_nt
    k_legacy = essi_dump_interval if essi_dump_interval and essi_dump_interval > 1 else 1
    if essi_k is not None:
        if k_legacy > 1 and k_legacy != essi_k:
            if mpi_rank == 0:
                print('Error: -k {} given, but the ESSI file records dump interval {}; '
                      'drop -k for files from this SW4 version'.format(k_legacy, essi_k))
            exit(1)
        if mpi_rank == 0:
            print('ESSI dump interval = {} (from file), sample dt = {:.8g} s'.format(essi_k, essi_dt))
    elif k_legacy > 1:
        essi_dt *= k_legacy
        essi_t0 *= k_legacy
        essi_nt_use = essi_nt - 1
        if mpi_rank == 0:
            print('Legacy ESSI file with dumpInterval = {} (-k): sample dt = {:.8g} s; '
                  'dropping the last sample'.format(k_legacy, essi_dt))
    elif mpi_rank == 0:
        print('ESSI file has no dump interval record (older SW4): assuming every '
              'step was stored. If the source run used ssioutput dumpInterval=k > 1, '
              'rerun with -k k.')
    if abs(essi_t0 - essi_dt) > 1e-6*essi_dt and mpi_rank == 0:
        print('WARNING: ESSI time start {:.8g} s != sample dt {:.8g} s. SW4 DRM assumes the '
              'first sample is at one dt (a source run from t = 0); the boundary motions '
              'will be shifted by {:.8g} s.'.format(essi_t0, essi_dt, essi_dt - essi_t0))

    # Start and end time step
    if start_t > -1e-6 and end_t > -1e-6:
        start_ts = int(abs(start_t)/essi_dt)
        end_ts   = int(abs(end_t)/essi_dt)
        # if start and end time step equals, we are likely to want all following steps till the end
        if end_ts > essi_nt_use or start_ts == end_ts:   # [PY-13] was essi_nt
            end_ts = int(essi_nt_use)
        if end_ts <= start_ts:
            print('End time step {} <= start time step {}, no need to extract motions, exit...'.format(end_ts, start_ts))
            exit(0)
    else:
        print('Error getting start and end time step: start_t, end_t, essi_dt =', start_t, end_t, essi_dt)
        exit(0)

    # Time step information
    # [PY-11] BUG FIX: keep ESSI indices tstep-1, 2*tstep-1, ... whose times
    #   tstep*essi_dt, 2*tstep*essi_dt, ... are exactly where SW4 places output
    #   columns 0, 1, ... (t = (m+1)*dt). The old range started at index 0 (time
    #   essi_dt), so with tstep = n > 1 every boundary motion was applied
    #   (n-1)*essi_dt late. tstep = 1 is unchanged.
    tsteprange = range(start_ts + tstep - 1, end_ts, tstep)
    nsteps = len(tsteprange)
    if nsteps < 1:
        if mpi_rank == 0:
            print('Error: --tstep {} keeps no samples of the {} ESSI steps'.format(tstep, end_ts - start_ts))
        exit(1)
    dt = tstep * essi_dt

    # Print metadata for ssioutput file
    if verbose and mpi_rank == 0:
        print('\nESSI origin x0, y0, z0, h: ', essi_x0, essi_y0, essi_z0, essi_h)
        print('ESSI origin nx, ny, nz, nt, dt: ', essi_nx, essi_ny, essi_nz, essi_nt, essi_dt)
        print('ESSI max len x, y, z: ', essi_x_len_max, essi_y_len_max, essi_z_len_max)
        print('ESSI max x, y, z: ', essi_x0+essi_x_len_max, essi_y0+essi_y_len_max, essi_z0+essi_z_len_max)
        print(' ')
        print('Generate output file with timesteps between', start_ts, 'and', end_ts, 'with step interval', tstep, 'in', output_format, 'format')
    if mpi_rank == 0 and tstep > 1:
        # [PY-8] downsampling summary. No anti-alias filter is applied, so the
        #   ESSI motions must have no content above the new Nyquist frequency.
        print('Downsampling in time: keeping every {} ESSI step(s) -> {} of {} steps, dt = {:.8g} s, Nyquist = {:.2f} Hz (ESSI: {:.2f} Hz)'.format(
            tstep, nsteps, end_ts - start_ts, dt, 0.5/dt, 0.5/essi_dt))

    # Convert user coordinate to sw4 coordinate, relative to ESSI domain (potentially a subset of SW4 domain)
    # user_x,user_y,user_z := coordinates in ESSI subdomain
    # user_x0,user_y0,user_z0 := coordinates in DRM boundary subdomain
    # [PY-21] CHANGED: relative to the ESSI origin of the block the node belongs to
    nblk = len(blocks)
    block_h = np.array([blk['h'] for blk in blocks])   # spacing of the stored data of each block
    user_x, user_y, user_z = user_x0, user_y0, user_z0
    user_essi_x, user_essi_y, user_essi_z = np.empty(n_coord), np.empty(n_coord), np.empty(n_coord)
    for b, blk in enumerate(blocks):
        m = node_block == b
        ref_coord = np.array([blk['x0'], blk['y0'], blk['z0']])
        user_essi_x[m], user_essi_y[m], user_essi_z[m] = convert_to_essi_coord(user_x[m], user_y[m], user_z[m], ref_coord, subdomain_origin)
    node_ref = np.array([[blk['x0'], blk['y0'], blk['z0']] for blk in blocks])[node_block]   # origin of each node's block

    # debug print
    nprint = 0
    for i in range(0, nprint):
        if i == 0:
            print('converted essi coordinate:')
        print('(%d, %d, %d)' % (user_essi_x[i], user_essi_y[i], user_essi_z[i]))

    # Plot
    # [PY-9] CHANGED: plot at most ~50,000 nodes. Matplotlib needs minutes per
    #   million 3D markers, and only rank 0 plots, so with millions of DRM nodes
    #   (e.g. a DRM h of half the ESSI spacing) the other ranks sat waiting for
    #   rank 0 at the first collective and the run looked hung.
    if mpi_rank == 0:
        plot_stride = max(1, len(user_essi_x) // 50000)
        if plot_stride > 1:
            print('Plotting 1 in every {} of {} nodes'.format(plot_stride, len(user_essi_x)))
        # [PY-15] the plot is in SW4 coordinates, so the ESSI origin is added back
        #   to the ESSI-relative node coordinates (it used to be left out, which
        #   drew the nodes shifted when the ESSI volume did not start at the origin)
        # [PY-21] the domain box is the union of the blocks: they share the x, y
        #   extent, and z runs from the top of block 0 to the last stored row of the
        #   deepest block in the output. The origin added back is that of the node's block.
        zlast = max(blk['z0'] + (blk['nz']-1)*blk['h'] for blk in blocks[:nreal])
        nz_plot = essi_nz if nreal == 1 else (zlast - essi_z0)/essi_h + 1
        plot_coords(essi_x0, essi_y0, essi_z0, essi_h, essi_nx, essi_ny, nz_plot,
                    (user_essi_x + node_ref[:, 0])[::plot_stride], (user_essi_y + node_ref[:, 1])[::plot_stride],
                    (user_essi_z + node_ref[:, 2])[::plot_stride], save_path)

    if plot_only:
        if mpi_rank == 0:
            print('Only generate the plots of input nodes')
        exit(0)

    # Check if all node coordinates are within the ESSI volume
    # [PY-15] BUG FIX: user_essi_x/y/z are relative to the ESSI origin (see
    #   convert_to_essi_coord), so they are compared with 0 .. length of the
    #   volume. The old test compared them with the absolute bounds
    #   essi_x0 .. essi_x0+length, and the grid index below subtracted the ESSI
    #   origin a second time. Both were only right for an ESSI volume that starts
    #   at x = y = z = 0; any other ssioutput window was rejected.
    # [PY-21] CHANGED: the test is made for each block, against the data stored for it.
    bad_blocks = []
    for b, blk in enumerate(blocks):
        m = node_block == b
        edge_tol = 1e-6*blk['h']
        if np.min(user_essi_x[m]) < -edge_tol or np.max(user_essi_x[m]) > (blk['nx']-1)*blk['h'] + edge_tol or \
           np.min(user_essi_y[m]) < -edge_tol or np.max(user_essi_y[m]) > (blk['ny']-1)*blk['h'] + edge_tol or \
           np.min(user_essi_z[m]) < -edge_tol or np.max(user_essi_z[m]) > (blk['nz']-1)*blk['h'] + edge_tol:
            bad_blocks.append(b)
    if bad_blocks:
        if mpi_rank == 0:
            print('Error: all DRM nodes should be within the ESSI volume for extracting the motion')
            if layers_out > 0:
                # [PY-16] the outside layers need a margin around (and below) the box
                print('       The file is to hold {} layer(s) of nodes OUTSIDE the DRM box, so the ssioutput volume'.format(layers_out))
                print('       has to extend at least {:g} beyond the box on all four sides and below its bottom.'.format(layers_out*out_h))
                print('       Either widen/deepen the ssioutput window, or use --layersout 0.')
            for b in bad_blocks:
                blk = blocks[b]
                m = node_block == b
                xl, yl, zl = (blk['nx']-1)*blk['h'], (blk['ny']-1)*blk['h'], (blk['nz']-1)*blk['h']
                print('{} (spacing {:g}) while (in SW4 coordinates):'.format(blk.get('label', 'Block %d' % b), blk['h']))
                print('\t','Min/Max ESSI x:',blk['x0'],blk['x0']+xl,'Min/Max node x:',np.min(user_essi_x[m])+blk['x0'],np.max(user_essi_x[m])+blk['x0'])
                print('\t','Min/Max ESSI y:',blk['y0'],blk['y0']+yl,'Min/Max node y:',np.min(user_essi_y[m])+blk['y0'],np.max(user_essi_y[m])+blk['y0'])
                print('\t','Min/Max ESSI z:',blk['z0'],blk['z0']+zl,'Min/Max node z:',np.min(user_essi_z[m])+blk['z0'],np.max(user_essi_z[m])+blk['z0'])
                # [PY-21] how far the ssioutput volume has to reach
                for name, v, vlen in (('x', user_essi_x[m], xl), ('y', user_essi_y[m], yl)):
                    if np.min(v) < -1e-6*blk['h']:
                        print('\tThe ssioutput window has to extend at least {:g} further to lower {} (xmin/ymin).'.format(-np.min(v), name))
                    if np.max(v) > vlen + 1e-6*blk['h']:
                        print('\tThe ssioutput window has to extend at least {:g} further to higher {} (xmax/ymax).'.format(np.max(v) - vlen, name))
                if np.max(user_essi_z[m]) > zl + 1e-6*blk['h']:
                    print('\tThe ssioutput depth has to be at least {:g} (it is {:g}); if this block ends at a refinement interface'.format(
                        np.max(user_essi_z[m]) + blk['z0'], zl + blk['z0']))
                    print('\tthat is not enough: reduce --layersout or Lz so that the nodes stay above the interface.')
            if nblk > 1:
                print('\tThe blocks share one window (snapped outward on the coarsest grid): the largest extension above applies.')
            
            debugfile = save_path + '/user_essi_xyz.npy'
            print('\tcheck the node coordinates relative to the ESSI origin in file \'{}\''.format(debugfile))
            np.save(debugfile, np.c_[user_essi_x, user_essi_y, user_essi_z])
        exit(1)
    
    # Convert to array location (spacing is 1), floating-point
    # [PY-15] the coordinates are already relative to the ESSI origin
    # [PY-21] in units of the spacing of the node's own block
    coord_x = user_essi_x / block_h[node_block]
    coord_y = user_essi_y / block_h[node_block]
    coord_z = user_essi_z / block_h[node_block]
    
    # [PY-14] CHANGED: spatial interpolation removed from this script.
    #   SW4 now interpolates the node motions itself when the grid
    #   spacing on its DRM line (DRM ... h=) differs from the 'h' of the node
    #   file, so the script only copies series of nodes that lie on the ESSI
    #   grid. The on-grid test is unchanged ([PY-6]): the grid index relative to
    #   the ESSI origin must be within grid_tol of a whole number. Nodes off the
    #   grid are now an error instead of being interpolated trilinearly.
    grid_tol = 1e-6
    off_grid = (np.abs(coord_x - np.rint(coord_x)) > grid_tol) | \
               (np.abs(coord_y - np.rint(coord_y)) > grid_tol) | \
               (np.abs(coord_z - np.rint(coord_z)) > grid_tol)
    if np.any(off_grid):
        if mpi_rank == 0:
            ibad = int(np.argmax(off_grid))
            print('Error: {} of {} DRM nodes are off the ESSI grid, e.g. the node at grid index '
                  '({:g}, {:g}, {:g}) of block {}.'.format(int(np.sum(off_grid)), n_coord,
                                              coord_x[ibad], coord_y[ibad], coord_z[ibad], int(node_block[ibad])))
            print('       This script no longer interpolates in space. Put the DRM origin on the ESSI')
            print('       grid and set h in the DRM CSV to the ESSI spacing ({:g}). For a finer DRM run,'.format(block_h[node_block[ibad]]))
            print('       give its grid spacing to SW4 instead: DRM file=... h=<spacing>')
        exit(1)
    # all nodes are on the grid: snap the indices so that int() below can
    # never turn 159.99999999 into 159 (chunk ids, keys and reads all use these)
    coord_x, coord_y, coord_z = np.rint(coord_x), np.rint(coord_y), np.rint(coord_z)
    if mpi_rank == 0:
        print('All {} nodes are on the ESSI grid.'.format(n_coord))
    
    #for i in range(0, len(user_essi_x)):
    #    print('(%.2f, %.2f, %.2f)' % (coord_x[i], coord_y[i], coord_z[i]))
    
    # [PY-23] CHANGED: chunk shapes are per block
    chk = [list(blk['chunks'][1:]) for blk in blocks]   # (chk_x, chk_y, chk_z) of each block
    for b, blk in enumerate(blocks):
        if min(blk['chunks']) <= 0:
            print('Error getting chunk size from essi file', blk['chunks'])
            exit(0)
    
    nchk = [[int(np.ceil(blk[n]/chk[b][i])) for i, n in enumerate(('nx', 'ny', 'nz'))] for b, blk in enumerate(blocks)]
    if min(min(n) for n in nchk) <= 0:
        print('Error getting number of chunks', nchk)
        exit(0) 
    
    if verbose and mpi_rank == 0:
        print('Essi file: chunks (t, x, y, z) per block =', [blk['chunks'] for blk in blocks], ', number of chunks (x, y, z) =', nchk)
    
    ntry = 0
    ntry_max = 1
    nchk_tot = 0
    # Try to reduce the chunk size if the number of chunks is less than half the number of ranks
    while(nchk_tot < 0.5*mpi_size):
        if ntry > 0:
            for b in range(nblk):
                if ntry % 3 == 1 and chk[b][0] % 2 == 0:
                    chk[b][0] = int(chk[b][0]/2)
                elif ntry % 3 == 2 and chk[b][1] % 2 == 0:
                    chk[b][1] = int(chk[b][1]/2)
                elif ntry % 3 == 0 and chk[b][2] % 2 == 0:
                    chk[b][2] = int(chk[b][2]/2)
        
        # Find chunks where all the user input coordinates are
        # cids_dict format: {(block, cid1):index1_in_all_cids,}
        nchk_tot, cids_dict = get_nchunk_from_coords(coord_x, coord_y, coord_z, node_block, chk, nchk)
        
        if ntry == 0 and mpi_rank == 0 and nchk_tot != mpi_size:
            print('\nRecommend using', nchk_tot, 'MPI rank(s)', 'instead of currently used', mpi_size, '\n')
        
        # Don't try too many times
        ntry += 1
        if ntry > ntry_max:
            break
    
    if verbose and mpi_rank == 0:
        print(nchk_tot, 'total chunks to read/distribute', 'using chunk sizes (x, y, z) per block', chk)
        print('All needed chuck ids and their order: cids_dict =', cids_dict)
    
    # Get the coordinates assigned to this rank
    read_coords_vel_0 = {}
    read_coords_vel_1 = {}
    read_coords_vel_2 = {}
    # coords_str_dict = {}
    my_ncoord = np.zeros(1, dtype='int')
    my_user_coordinates = np.zeros((n_coord,3), dtype='f8')
    my_converted_coordinates = np.zeros((n_coord,3), dtype='f8')
    my_index = np.zeros(n_coord, dtype='i8')   # [PY-22] position of each of my nodes in the file
    my_cids_dict = {} # format: {(block, cid1):{coord_str1,},}, all the chunks this rank reads
    owner = np.zeros(n_coord, dtype=np.int32)   # [PY-24] rank that reads each node
    
    # Iterate over all of the coordinates
    for i in range(0, n_coord):
        ib = int(node_block[i])
        cid = coord_to_chunkid(coord_x[i], coord_y[i], coord_z[i], *chk[ib], *nchk[ib])
        if cid < 0:
            print('Error with coord_to_chunkid', coord_x[i], coord_y[i], coord_z[i], cid)
            exit(0)
        # # Debug
        # if mpi_rank == 0:
        #     tmp0, tmp1, tmp2 = chunkid_to_start(cid, chk_x, chk_y, chk_z, nchk_x, nchk_y, nchk_z)
        #     print('cid', cid, coord_x[i], coord_y[i], coord_z[i], 'reverse:', tmp0, tmp1, tmp2)
            
        # cids_dict stores the actual unique ids of chunks that contain input coordinates
        owner[i] = cids_dict[(ib, cid)] % mpi_size
        if owner[i] == mpi_rank:
            # if verbose:
            #    print(i, coord_x[i], coord_y[i], coord_z[i], 'goes to chunk', cid, 'and rank', mpi_rank)
            my_user_coordinates[my_ncoord[0], 0] = user_x0[i]
            my_user_coordinates[my_ncoord[0], 1] = user_y0[i]
            my_user_coordinates[my_ncoord[0], 2] = user_z0[i]
            
            my_converted_coordinates[my_ncoord[0], 0] = coord_x[i]
            my_converted_coordinates[my_ncoord[0], 1] = coord_y[i]
            my_converted_coordinates[my_ncoord[0], 2] = coord_z[i]
            my_index[my_ncoord[0]] = i
            
            coord_str = node_key(ib, coord_x[i], coord_y[i], coord_z[i])
            # coords_str_dict[coord_str] = 1
                    
            if coord_str not in read_coords_vel_0:
                read_coords_vel_0[coord_str] = None   # [PY-19] filled by read_hdf5_by_chunk
                read_coords_vel_1[coord_str] = None   # [PY-19] filled by read_hdf5_by_chunk
                read_coords_vel_2[coord_str] = None   # [PY-19] filled by read_hdf5_by_chunk

            if (ib, cid) in my_cids_dict:
                my_cids_dict[(ib, cid)].add(coord_str)
            else:
                my_cids_dict[(ib, cid)] = {coord_str}
                
            my_ncoord[0] += 1        
        #end if assigned to my rank
    #end for i in all coordinates

    if verbose:
        print('Rank', mpi_rank, 'has my_cids_dict.keys() =', my_cids_dict.keys())

    # Allocated more than needed previously, adjust
    my_user_coordinates.resize(my_ncoord[0], 3)
    my_converted_coordinates.resize(my_ncoord[0], 3)
    my_index = my_index[:my_ncoord[0]]
    
    # if mpi_rank == 0:
    #     # print('read_coords_vel_0 =', read_coords_vel_0)
    #     print('Rank', mpi_rank, ': my_converted_coordinates =', my_converted_coordinates)

    comm = MPI.COMM_WORLD
    all_ncoord = np.empty(mpi_size, dtype='int')
    comm.Allgather([my_ncoord, MPI.INT], [all_ncoord, MPI.INT])
    
    my_nchk = len(my_cids_dict)
    if verbose:
        print('Rank', mpi_rank, ': assigned', my_ncoord, 'nodes, need to read', len(read_coords_vel_0), 'nodes, in', my_nchk, 'chunk')

    my_peak = np.zeros(3, dtype='f8')   # [PY-17] peak |motion| per component on this rank
    if my_ncoord[0] > 0:
        # Read data by chunk and assign to read_coords_vel_012
        read_hdf5_by_chunk(ssi_fname, read_coords_vel_0, 0, my_cids_dict, blocks, chk, nchk, mpi_rank, verbose, my_peak, keep=tsteprange)
        read_hdf5_by_chunk(ssi_fname, read_coords_vel_1, 1, my_cids_dict, blocks, chk, nchk, mpi_rank, verbose, my_peak, keep=tsteprange)
        read_hdf5_by_chunk(ssi_fname, read_coords_vel_2, 2, my_cids_dict, blocks, chk, nchk, mpi_rank, verbose, my_peak, keep=tsteprange)

    # [PY-17] NEW: peak of the node motions over all ranks, and what the ESSI
    #   compression means for motions of that size (printed once, by rank 0)
    # [PY-23] over all blocks; the compression is read for each block
    all_peak = np.zeros(3, dtype='f8')
    comm.Allreduce([my_peak, MPI.DOUBLE], [all_peak, MPI.DOUBLE], op=MPI.MAX)
    if mpi_rank == 0:
        report_peak_and_zfp(ssi_fname, all_peak, layers_in, layers_out,
                            dnames=[blk['prefix'] + 'vel_0 ijk layout' for blk in blocks[:nreal]])

    # [PY-24] NEW: continuity of the motion across the refinement interfaces (informational)
    if nreal > 1:
        # [PY-25] ghost-row nodes are left out (block -1)
        report_interface_continuity(comm, mpi_rank, np.where(blk_meta['node_ghost'] > 0, -1, blk_meta['node_block']), user_x0, user_y0, user_z0, block_h,
                                    [blk['ztop'] for blk in blocks[:nreal]], owner,
                                    lambda g: node_key(int(node_block[g]), coord_x[g], coord_y[g], coord_z[g]),
                                    (read_coords_vel_0, read_coords_vel_1, read_coords_vel_2), nsteps, float(np.max(all_peak)))

    # [PY-8] Downsampling in time: the samples in tsteprange (ESSI steps
    #   start_ts+tstep-1, start_ts+2*tstep-1, ... < end_ts) are kept.
    # [PY-19] CHANGED: this now happens inside read_hdf5_by_chunk (keep=tsteprange),
    #   as each chunk is read, so the full-length series are never held in memory.
    #   The series in read_coords_vel_* already have nsteps samples here.

    # [PY-8] sized to the downsampled length (series were trimmed above)
    output_acc_all = np.zeros((my_ncoord[0]*3, nsteps), dtype='f4')
    output_dis_all = np.zeros((my_ncoord[0]*3, nsteps), dtype='f4')
    output_vel_all = np.zeros((my_ncoord[0]*3, nsteps), dtype='f4')
    
    # Iterate over all coordinates, all the vel data (vel_0 to 2) in read_coords_vel_012 dict for this rank
    # [PY-14] every node is on the ESSI grid and copies its own series
    iter_count = 0 
    print('Rank', mpi_rank, 'size of read_coords_vel_0:', len(read_coords_vel_0))
    for iter_count in range(0, my_ncoord[0]):
        x = my_converted_coordinates[iter_count, 0]
        y = my_converted_coordinates[iter_count, 1]
        z = my_converted_coordinates[iter_count, 2]

        if gen_vel:
            coord_str = node_key(int(node_block[my_index[iter_count]]), x, y, z)   # exact: indices were snapped in [PY-6]
            output_vel_all[iter_count*3+0, :] = read_coords_vel_0[coord_str][:]
            output_vel_all[iter_count*3+1, :] = read_coords_vel_1[coord_str][:]
            output_vel_all[iter_count*3+2, :] = read_coords_vel_2[coord_str][:]
            # debug
            #if iter_count == 0:
            #    print('vel_0 for', vel_iter, 'is:', read_coords_vel_0[vel_iter])
        # iter_count += 1
    #end for
    print('Rank', mpi_rank, 'has written', iter_count+1, 'coordinates')

    # Write coordinates and boundary nodes (file created previously), in serial with baton passing
    comm.Barrier()

    # [PY-22] CHANGED: the nodes of a rank go to their own rows (my_index), the file is in block order
    if output_format == "csv" or output_format == "DRM":
        if mpi_rank == 0:
            create_hdf5_csv(output_fname, n_coord, tsteprange, 
                essi_dt, out_h, gen_vel, gen_acc, gen_dis,   # [PY-10] was essi_h
                essi_lonlat, essi_az, subdomain_origin, subdomain_xyz_len,
                essi_h=essi_h, layers_in=layers_in, layers_out=layers_out, peak=all_peak,   # [PY-16], [PY-17]
                blk_meta=blk_meta)   # [PY-21]
            if my_ncoord[0] > 0:
                write_node_runs(output_fname, my_index, my_user_coordinates, output_vel_all)
            if mpi_size > 1:
                comm.send(my_ncoord, dest=1, tag=11)
        else:
            data = comm.recv(source=mpi_rank-1, tag=11)
            if my_ncoord[0] > 0:
                if verbose:
                    print('Rank', mpi_rank, 'start to write data')
                write_node_runs(output_fname, my_index, my_user_coordinates, output_vel_all)
            if mpi_rank != mpi_size-1:
                comm.send(my_ncoord, dest=mpi_rank+1, tag=11) 
    else:
        if mpi_rank == 0:
            print('Invalid output format', output_format)
    
    comm.Barrier()
    if mpi_rank == 0:
        print('Rank', mpi_rank, 'Finished writing data')    
    return

def dframeToDict(dFrame):
    dFrame = list(dFrame.iterrows())
    return {i[1].to_list()[0] : i[1].to_list()[1] for i in dFrame}

def convert_csv(
    csv_fname, ssi_fname, save_path, 
    ref_coord, start_t, end_t, tstep, 
    plot_only, mpi_rank, mpi_size, verbose
) -> None:
    """
    Docstring
    """
    # TODO: THIS FUNCTION
    print('Warning: CSV settings file not implemented yet for convert_sw4drm.py...')
    return

def generate_drm_shell_nodes(xyz_len, h, layers_in=4, layers_out=0, ztop=0.0, bottom=True, near_fine=None, near_coarse=None, ghost=False):
    """
    [PY-16] NEW, replaces generate_drm_planes / generate_drm_nodes.

    Node coordinates (relative to the DRM origin, which is on the surface) of the
    shell of nodes written to the file, on a lattice of spacing h.

    The DRM box runs from lattice index 0 to nx, ny, nz (z down from the free
    surface). SW4's DRM shell is 4 layers of nodes on the four sides and on the
    bottom of the box, counted inwards from each face: indices 0..3 and n-3..n.
    Those are the "main" layers, and layers_in=4, layers_out=0 gives exactly
    them (the same nodes as the old functions).

    For the interpolation in SW4 the file can hold more:
      layers_in  : layers inside the box, counted from each face (>= 4; the
                   first 4 are the main layers)
      layers_out : layers outside the box, on the four sides and below the
                   bottom (none above the free surface)
    A node (I, J, K), with -layers_out <= I <= nx+layers_out (same for J) and
    0 <= K <= nz+layers_out, is in the file when

        I <= layers_in-1  or  I >= nx-layers_in+1  or  J <= layers_in-1
        or  J >= ny-layers_in+1  or  K >= nz-layers_in+1

    SW4 applies the same rule (DRMInterp.h), and recognises the main layers from
    the node coordinates and the box size, so the extra layers never change which
    grid points carry the DRM motions.

    [PY-21] NEW: with several blocks this makes the nodes of one block. xyz_len[2]
    is the depth of the block's rows that the nodes span below ztop (z of its first
    row, the K = 0 row), K counts rows from there. For the block that holds the
    box bottom (bottom=True) that is as above, with xyz_len[2] = Lz - ztop. A block
    above it (bottom=False) holds only the side walls, on all rows K = 0 .. nz
    (nz = rows down to its interface), and no outside rows below. With the defaults
    (one block) the result is unchanged.

    [PY-25] NEW: near_fine = (C, R) / near_coarse = (C, R) (R already limited to the
    rows of the block): in the last R rows (near_fine, interface at the bottom) or the
    first R rows (near_coarse, interface at the top) the side-wall rule uses
    max(layers_in, C) in place of layers_in. ghost=True appends the nodes of the ghost
    row (K = nz+1, one spacing below the interface) with the near_fine columns.
    Returns x, y, z, n_main, n_extra (nodes that the widening adds), n_ghost; the
    ghost nodes are the last n_ghost entries.
    """
    nx, ny, nz = (int(round(length/h)) for length in xyz_len)
    li, lo = layers_in, layers_out
    kmax = nz + lo if bottom else nz
    I, J, K = np.meshgrid(np.arange(-lo, nx+lo+1), np.arange(-lo, ny+lo+1), np.arange(0, kmax+1), indexing='ij')
    def walls(c):   # side-wall rule with c columns (c may be an array over the rows)
        return (I <= c-1) | (I >= nx-c+1) | (J <= c-1) | (J >= ny-c+1)
    c = np.full(I.shape, li)
    if near_fine is not None:
        c = np.where(K >= nz-near_fine[1]+1, np.maximum(c, near_fine[0]), c)
    if near_coarse is not None:
        c = np.where(K <= near_coarse[1]-1, np.maximum(c, near_coarse[0]), c)
    shell = walls(c)
    base = walls(li)
    main = (I <= 3) | (I >= nx-3) | (J <= 3) | (J >= ny-3)
    if bottom:
        shell = shell | (K >= nz-li+1)
        base = base | (K >= nz-li+1)
        main = main | (K >= nz-3)
    main = base & (I >= 0) & (I <= nx) & (J >= 0) & (J <= ny) & (K <= nz) & main
    n_main = int(np.count_nonzero(main))
    n_extra = int(np.count_nonzero(shell & ~base))
    x, y, z = I[shell]*float(h), J[shell]*float(h), ztop + K[shell]*float(h)
    n_ghost = 0
    if ghost:
        Ig, Jg = np.meshgrid(np.arange(-lo, nx+lo+1), np.arange(-lo, ny+lo+1), indexing='ij')
        cg = max(li, near_fine[0]) if near_fine is not None else li
        gs = (Ig <= cg-1) | (Ig >= nx-cg+1) | (Jg <= cg-1) | (Jg >= ny-cg+1)
        n_ghost = int(np.count_nonzero(gs))
        x = np.concatenate((x, Ig[gs]*float(h)))
        y = np.concatenate((y, Jg[gs]*float(h)))
        z = np.concatenate((z, np.full(n_ghost, ztop + (nz+1)*float(h))))
    return x, y, z, n_main, n_extra, n_ghost

def convert_drm(
    csv_fname, ssi_fname, save_path, 
    ref_coord, start_t, end_t, tstep, 
    plot_only, mpi_rank, mpi_size, verbose,
    essi_dump_interval=0,   # [PY-13]
    layers_in=4, layers_out=0,   # [PY-16]
    near_fine=(10, 8), near_coarse=(8, 6)   # [PY-25] (columns C, rows R)
) -> None:
    """
    Reads the DRM boundary configuration from the CSV file, and calls 
    the function `generate_acc_dis_time` to extract and save the data.
    
    Parameters
    ----------
    csv_fname : str
        Filename of the CSV file containing the DRM configuration info.
    ssi_fname : str
        Filename of the SW4 ssioutput file containing the simulation data.
    save_path : str
        Filepath to save the hdf5 containing the extracted motions to.
    ref_coord : (3,) np.ndarray
        The DRM subdomain origin in the SW4 coordinate frame.
    """
    if mpi_rank == 0:
        print('Input  CSV [%s]' %csv_fname)
        print('Input ESSI [%s]' %ssi_fname)
    
    # By default, we assume the input and output are in velocity for now
    gen_vel = True
    gen_dis = False
    gen_acc = False
    
    # Load DRM boundary information (in coordinate frame of original SW4 simulation)
    df = np.loadtxt(csv_fname, delimiter=',', dtype=float, skiprows=1)
    drm_xyz_0 = [df[0], df[1], 0.0] # by default we assume drm boundary origin lies on surface
    drm_xyz_len = [df[2], df[3], df[4]]
    drm_h = float(df[5])

    # [PY-10] NEW: SW4 places the DRM box edges with floor(x/h+1), and the node
    #   planes below are built with np.arange(..., h). Both only agree when each
    #   box length is a whole number of h, so check that before doing any work.
    if drm_h <= 0:
        if mpi_rank == 0:
            print('Error: DRM h must be > 0, got', drm_h)
        exit(1)
    # [PY-21] CHANGED: this and the other checks of the box against the blocks of
    #   the ESSI file are in check_drm_config: Lx, Ly and Lz - (top of the bottom
    #   block) must be whole multiples of the spacing of the bottom block.
    blocks, zref = get_essi_blocks(ssi_fname)
    ibot, node_h = check_drm_config(blocks, zref, drm_xyz_0, drm_xyz_len, drm_h, mpi_rank, near_coarse[1])
    blocks = blocks[:ibot+1]   # blocks entirely below the box bottom are left out
    
    # Generate the list of node coordinates given boundary information
    # - In SW4, the DRM boundary requires four layers of node motions.
    # - These node coordinates are in the coordinate frame of the
    #   DRM boundary (so the origin is 0,0,0).
    # [PY-16] CHANGED: the file can also hold auxiliary layers (inside beyond the
    #   4 main ones, and outside the box) for the interpolation in SW4.
    # [PY-21] CHANGED: nodes block by block, block 0 (top grid) first.
    # [PY-25] CHANGED: near-interface widening and ghost-row nodes (FORMATS.md 3.2). The rows
    #   of the zones are limited to the rows of the block (a note is printed).
    parts, n_extra_b, n_ghost_b, notes, nowarn = [], [], [], [], []
    for b, blk in enumerate(blocks):
        zbot_b = drm_xyz_len[2] if b == ibot else blocks[b+1]['ztop']
        nz_b = int(round((zbot_b - blk['ztop'])/node_h[b]))
        nrows = nz_b + layers_out + 1 if b == ibot else nz_b + 1
        nf = nc = None
        if b < ibot:   # interface at the bottom
            nf = (near_fine[0], min(near_fine[1], nrows))
            if nf[1] < near_fine[1]:
                notes.append('block {}: --nearfine rows {} limited to the {} rows of the block'.format(b, near_fine[1], nrows))
        if b > 0:   # interface at the top
            nc = (near_coarse[0], min(near_coarse[1], nrows))
            if nc[1] < near_coarse[1]:
                notes.append('block {}: --nearcoarse rows {} limited to the {} rows of the block'.format(b, near_coarse[1], nrows))
        gh = b < ibot and blk.get('has_ghost', False)
        if b < ibot and not gh:
            nowarn.append(b)
        p = generate_drm_shell_nodes([drm_xyz_len[0], drm_xyz_len[1], zbot_b - blk['ztop']],
                                     node_h[b], layers_in, layers_out, ztop=blk['ztop'], bottom=(b == ibot),
                                     near_fine=nf, near_coarse=nc, ghost=gh)
        parts.append(p)
        n_extra_b.append(p[4]); n_ghost_b.append(p[5])
    user_x = np.concatenate([p[0] for p in parts])
    user_y = np.concatenate([p[1] for p in parts])
    user_z = np.concatenate([p[2] for p in parts])
    node_block = np.concatenate([np.full(len(p[0]), b, dtype=np.int32) for b, p in enumerate(parts)])
    node_ghost = np.concatenate([(np.arange(len(p[0])) >= len(p[0]) - p[5]).astype(np.int8) for p in parts])
    n_main = sum(p[3] for p in parts)
    n_coord = user_x.shape[0]
    block_node_start = np.concatenate(([0], np.cumsum([len(p[0]) for p in parts]))).astype(np.int64)
    block_ghost_start = block_node_start[1:] - np.array(n_ghost_b, dtype=np.int64)
    # the series of a ghost row come from the ghost datasets: one more reader per block that has them
    blocks_all = list(blocks)
    node_reader = node_block.copy()
    for b in range(len(blocks)):
        if n_ghost_b[b] > 0:
            g = dict(blocks[b])
            g.update({'field': 'ghost', 'nz': 1, 'chunks': blocks[b]['ghost_chunks'],
                      'ztop': blocks[b+1]['ztop'] + blocks[b]['h'], 'z0': blocks[b+1]['ztop'] + blocks[b]['h'],
                      'label': 'Ghost row of block %d' % b})
            node_reader[(node_block == b) & (node_ghost > 0)] = len(blocks_all)
            blocks_all.append(g)
    blk_meta = {'node_block': node_block, 'block_h': np.array(node_h), 'block_node_start': block_node_start,
                'block_ztop': np.array([blk['ztop'] for blk in blocks]),
                'block_zbot': np.array([float(np.max(p[2][:len(p[2]) - p[5]])) for p in parts]),
                'refinement_zmax': zref,
                'node_ghost': node_ghost, 'block_ghost_start': block_ghost_start,
                'near_fine': np.array(near_fine), 'near_coarse': np.array(near_coarse)}
    
    if mpi_rank == 0:
        for b in nowarn:
            print('WARNING: block {} has no ghost datasets ("ghost_c ijk layout") in the ESSI file{}: no ghost-row nodes are written for it. '
                  'SW4 will have to extrapolate that row (about 100 times less accurate in the C0 tests).'.format(
                      b, ' (only some of the three are present)' if blocks[b].get('ghost_partial') else ''))
        for line in notes:
            print('Note:', line)
        n_ghost = int(sum(n_ghost_b))
        print(f'Generating motions for {n_coord} nodes...')
        print('Layers of nodes: {} inside the DRM box, {} outside. {} nodes are the 4 main layers of the '
              'DRM shell, {} are auxiliary (for interpolation in SW4 only), {} of them near-interface extras '
              '(--nearfine {},{} --nearcoarse {},{}); {} are ghost-row nodes.'.format(
                  layers_in, layers_out, n_main, n_coord - n_ghost - n_main, sum(n_extra_b), near_fine[0], near_fine[1],
                  near_coarse[0], near_coarse[1], n_ghost))
        if len(blocks) > 1 or len(zref) > 0:   # [PY-21]
            print('Box bottom z = {:g} is in block {} (spacing {:g}); nodes in {} block(s):'.format(
                drm_xyz_len[2], ibot, node_h[ibot], len(blocks)))
            for b, blk in enumerate(blocks):
                print('  block {}: spacing {:g}, z {:g} to {:g}, {} nodes ({} near-interface extras, {} ghost-row nodes)'.format(
                    b, node_h[b], blk_meta['block_ztop'][b], blk_meta['block_zbot'][b], block_node_start[b+1] - block_node_start[b],
                    n_extra_b[b], n_ghost_b[b]))
    
    output_format = 'DRM'
    output_fname = save_path + '/' + output_format + 'NodeMotion.h5'
    
    generate_acc_dis_time(ssi_fname,
        drm_xyz_0, drm_xyz_len,
        user_x, user_y, user_z, n_coord,
        start_t, end_t, tstep,
        gen_vel, gen_acc, gen_dis,
        verbose, plot_only, output_fname,
        mpi_rank, mpi_size, output_format,
        drm_h=drm_h,   # [PY-10]
        essi_dump_interval=essi_dump_interval,   # [PY-13]
        layers_in=layers_in, layers_out=layers_out,   # [PY-16]
        blocks=blocks_all, node_block=node_reader, blk_meta=blk_meta)   # [PY-21], [PY-26] readers incl. ghost rows
    
    return

if __name__ == "__main__":
    # Define defaults
    os.environ['HDF5_USE_FILE_LOCKING'] = 'FALSE'
    os.environ['PYTHONUNBUFFERED'] = 'TRUE'
    verbose=False
    plotonly=False
    use_drm=False
    use_csv=False
    ssi_fname=''
    drm_fname=''
    csv_fname=''
    save_path='./'
    ref_coord=np.zeros(3)
    start_t=0
    end_t=0
    tstep = 1
    
    # Parse arguments
    parser=argparse.ArgumentParser()
    parser.add_argument("-v", "--verbose", help="increase output verbosity", action="store_true")
    parser.add_argument("-p", "--plotonly", help="only generate plots of the input nodes", action="store_true")
    parser.add_argument("-s", "--savepath", help="full path for saving the result files", default="")
    parser.add_argument("-d", "--drm", help="full path to the CSV file with DRM boundary information", default="")
    parser.add_argument("-e", "--essi", help="full path to the SW4 ESSI output file (required)", default="")
    # [PY-8] downsample the output time series by keeping every n-th ESSI time step
    parser.add_argument("-t", "--tstep", help="keep every n-th ESSI time step in the output (default 1 = all steps)", type=int, default=1)
    # [PY-3] NEW: time-chunk length of node_motion_data (match SW4's DRM window=)
    parser.add_argument("-c", "--chunktime", help="time samples per HDF5 chunk of node_motion_data (default 512)", type=int, default=512)
    # [PY-13] NEW: for ESSI files from an SW4 without the 'dump interval' record
    parser.add_argument("-k", "--essidumpinterval", help="legacy ESSI files only: the ssioutput dumpInterval of the source run (default 0 = every step)", type=int, default=0)
    # [PY-16] NEW: layers of nodes written to the file. The DRM shell itself is the first
    #   4 inside; the rest are auxiliary layers for the interpolation in SW4 (DRM ... h=).
    parser.add_argument("-li", "--layersin", help="layers of nodes inside the DRM box, counted from each face (default 5, minimum 4 = the DRM shell itself)", type=int, default=5)
    parser.add_argument("-lo", "--layersout", help="layers of nodes outside the DRM box, on the sides and below (default 1; the ssioutput volume must extend that many grid spacings beyond the box)", type=int, default=1)
    # [PY-25] NEW: widening of the side walls next to refinement interfaces (columns C, rows R)
    def col_row(txt):
        try:
            v = [int(t) for t in txt.split(',')]
            if len(v) != 2 or min(v) < 1:
                raise ValueError
        except ValueError:
            raise argparse.ArgumentTypeError("'{}' is not C,R (two positive integers, e.g. 10,8)".format(txt))
        return tuple(v)
    parser.add_argument("--nearfine", help="C,R (default 10,8): in the R rows of a block next to the interface at its bottom (interface row included) the side wall is kept on max(layersin, C) columns", type=col_row, default=(10, 8))
    parser.add_argument("--nearcoarse", help="C,R (default 8,6): the same for the R rows next to the interface at the block top; also sets the bottom-clearance check R+3 spacings", type=col_row, default=(8, 6))
    args = parser.parse_args()
    if args.layersin < 4:
        print('Error: --layersin must be >= 4 (the 4 layers of the DRM shell), got', args.layersin)
        exit(1)
    if args.layersout < 0:
        print('Error: --layersout must be >= 0, got', args.layersout)
        exit(1)
    if args.chunktime < 1:
        print('Error: --chunktime must be >= 1, exit...')
        exit(0)
    if args.essidumpinterval < 0:
        print('Error: --essidumpinterval must be >= 0, exit...')
        exit(1)
    DRM_CHUNK_TIME = args.chunktime
    
    if args.verbose:
        verbose=True
    if args.plotonly:
        plotonly=True
    if args.savepath:
        save_path = args.savepath
    if args.drm:
        drm_fname=args.drm
        use_drm=True
    if args.essi:
        ssi_fname=args.essi
    if args.tstep < 1:
        print('Error: --tstep must be an integer >= 1, got', args.tstep)
        exit(1)
    tstep = args.tstep
    
    comm = MPI.COMM_WORLD
    mpi_size = comm.Get_size()
    mpi_rank = comm.Get_rank()
    
    if mpi_rank == 0:
        print('Running with ', mpi_size, 'MPI processes')
        os.makedirs(save_path, exist_ok=True)
        
        startTime = time.time()
        startTimeStr = time.strftime("%Y/%m/%d %H:%M:%S", time.localtime(startTime))
        print('Start time:', startTimeStr)
    
    # Check that all required data has been provided, and no extra
    if csv_fname == '' and drm_fname == '':
        print('Error: no node coordinate input file is provided, exit...')
        exit(0)
    if csv_fname != '' and drm_fname != '':
        print('Error: both a csv node coordinate file and DRM configuration file were provided, please only provide one, exit...')
        exit(0)
    if ssi_fname == '':
        print('Error: no SW4 ESSI output file is provided, exit...')
        exit(0) 
    
    # EXTRACT THE DATA AND SAVE
    if use_drm:
        convert_drm(drm_fname, ssi_fname, save_path, ref_coord, start_t, end_t, tstep, plotonly, mpi_rank, mpi_size, verbose,
                    essi_dump_interval=args.essidumpinterval,   # [PY-13]
                    layers_in=args.layersin, layers_out=args.layersout,   # [PY-16]
                    near_fine=args.nearfine, near_coarse=args.nearcoarse)   # [PY-25]
    # elif use_csv:
    #     convert_csv(csv_fname, ssi_fname, save_path, ref_coord, start_t, end_t, tstep, plotonly, mpi_rank, mpi_size, verbose)
    
    if mpi_rank == 0:
        endTime = time.time()
        endTimeStr = time.strftime("%Y/%m/%d %H:%M:%S", time.localtime(endTime))
        print(f'End time: {endTimeStr} (time spent: {endTime-startTime:.2f} s)')