# SW4 ESSI converter

`convert_sw4drm.py` extracts DRM boundary motions from an SW4 `ssioutput` (ESSI)
HDF5 file, optionally ZFP-compressed, and writes the HDF5 file that SW4 reads
with its `DRM` command.

It requires the Python packages numpy, scipy, pandas, h5py, mpi4py, hdf5plugin
(for ZFP) and matplotlib.

## Inputs

1. **The ESSI file** (`-e`), written by SW4's `ssioutput` command. It holds the
   velocity time series `vel_0/1/2 ijk layout` on a regular grid. The `ssioutput`
   volume can be any window of the domain (`xmin=`, `xmax=`, `ymin=`, `ymax=`,
   `depth=`) that contains the whole DRM box; it does not have to start at
   x = y = 0. With the default layers (see *Layers of nodes*) it must extend at
   least one grid spacing beyond the box on all four sides and below its bottom.
   The script stops with an error if a node lies outside it.

   With mesh refinement SW4 writes one data block per grid (ESSI file format
   version 2: block 0 is the top grid, in the root datasets; block m is the group
   `/grid_m`; the spacing doubles from one block to the next, going down). All
   blocks cover the same x, y window, and the row on a refinement interface is
   stored in both blocks it separates. A file without `format version` is one block.
2. **A DRM configuration CSV** (`-d`) that defines the DRM box, for example:

   ```
   drm_origin_x,drm_origin_y,x_length,y_length,depth,h
   2700,2700,2100,2100,1000,50
   ```

   | Column | Meaning |
   |---|---|
   | `drm_origin_x`, `drm_origin_y` | DRM box origin in the original SW4 coordinates (the box starts at the surface, z = 0) |
   | `x_length`, `y_length`, `depth` | Box size |
   | `h` | Spacing of the DRM nodes written to the file. Use the ESSI spacing (with several blocks: the spacing of the block that holds the box bottom, z = `depth`; the script stops and names the value if it differs), also when the SW4 DRM run is to use a finer grid: give that grid spacing to SW4 with `DRM ... h=` and SW4 interpolates the node motions itself (see *Spatial interpolation*). Each box length must be a whole multiple of `h`, and every node must lie on the ESSI grid, otherwise the script stops with an error |

With several blocks the box is checked against them, and the script stops with
a message naming the value and a fix if:

- `drm_origin_x/y` are not on the grid of the bottom block (counted from that block's
  origin), or `x_length`, `y_length` are not whole multiples of its spacing
  (this keeps the box on the grid of every finer block above it);
- `depth` minus the top of the bottom block is not a whole multiple of its spacing;
- `depth` lies on a refinement interface; or, when the bottom block is not the top
  block, is less than R_coarse + 3 spacings of that block below its top (9 with
  the default `--nearcoarse 8,6`); or lies less than 3 spacings above
  the next interface below (the interfaces are those of `refinement zmax` in the file);
- a node, including the outside layers at the sides and below the bottom, lies
  outside the data stored for its block. The message says how far the `ssioutput`
  window (`xmin` ... `ymax`) or `depth` has to extend.

## Command-line options

```
-v or --verbose:   increase output verbosity
-p or --plotonly:  only generate plots of the input nodes
-s or --savepath:  full path for saving the result files, default=""
-d or --drm:       full path to the DRM configuration CSV file, default=""
-e or --essi:      full path to the SW4 ESSI output file (required), default=""
-t or --tstep:     keep every n-th ESSI time step in the output, default=1 (all steps)
-c or --chunktime: time samples per HDF5 chunk of node_motion_data, default=512
-k or --essidumpinterval: legacy ESSI files only, the ssioutput dumpInterval of the source run, default=0 (every step)
-li or --layersin: layers of nodes inside the DRM box, counted from each face, default=5 (minimum 4)
-lo or --layersout: layers of nodes outside the DRM box, default=1
--nearfine C,R:    next to a refinement interface at the BOTTOM of a block: keep the side wall on C columns in its last R rows, default=10,8
--nearcoarse C,R:  the same for the R first rows of a block below an interface, default=8,6
```
Both take two positive integers. `R` larger than the number of rows of a block is
limited to it (a note is printed).

## What the script does

1. **Generates the nodes.** Layers of nodes on the four sides and the bottom of
   the box, at spacing `h`: the 4 layers of the DRM shell plus auxiliary layers
   for SW4's interpolation (see *Layers of nodes*). With several blocks, each
   block the box reaches gets its own nodes (see *Blocks*).
2. **Checks the nodes** lie inside the ESSI volume, and plots them (rank 0, at
   most about 50,000 nodes, to `input_coordsXYZ/XZ/XY.png`; with several blocks the
   domain box drawn is the union of the blocks in the output).
3. **Splits the work** over MPI ranks by ESSI chunk (a chunk of one block), and each
   rank reads only the ESSI chunks its nodes need.
4. **Checks every node is on the ESSI grid** (the script does not interpolate in
   space, see below), copies each node's series, and **downsamples in time** if
   `-t` is greater than 1.
5. **Reports the peak node motion** and what the ESSI file's compression means
   for it, with a `zfp-accuracy` to use (see *Peak motion and zfp-accuracy*). With
   several blocks it also prints the continuity check across the interfaces.
6. **Writes `DRMNodeMotion.h5`** in the save path, one rank at a time. The nodes
   are in the file in the order the script generated them, whatever the number of
   ranks (earlier versions put the nodes of rank 0 first, then those of rank 1, ...).

## Output file

| Dataset | Content |
|---|---|
| `node_motion_data` | velocity, 3N x nt (float32); rows 3i, 3i+1, 3i+2 are ux, uy, uz of node i |
| `xyz` | node coordinates relative to the DRM origin, N x 3 |
| `dt` | time step of the series (ESSI dt x tstep) |
| `h` | DRM node spacing (`h` from the CSV; with several blocks that of the block holding the box bottom); SW4 builds the DRM grid with it unless `h=` is given on its `DRM` line |
| `essi_h` | ESSI grid spacing (with several blocks: of the top block), for reference only (SW4 does not read it) |
| `t_start`, `t_end` | time range |
| `grid_lon_lat`, `grid_az` | SW4 grid geolocation, copied from the ESSI file |
| `drm_origin`, `drm_shape` | DRM box origin and size. SW4 builds its grid and its DRM shell from these alone |
| `layers_in`, `layers_out` | layers of nodes in the file inside / outside the box (absent in older files, which hold 4 / 0) |
| `peak_motion` | largest absolute node motion per component (over all blocks), for reference only |
| `format_version` | 2 |
| `n_blocks` | number of blocks in the file |
| `node_block` | block of each node (int32, N) |
| `block_h`, `block_ztop`, `block_zbot` | per block: node spacing, z of its first row (0 for block 0), z of its last row that holds nodes |
| `block_node_start` | first node of each block (int64, n_blocks+1); the last entry is N |
| `block_layers_in`, `block_layers_out` | per block, the `-li` / `-lo` values (in spacings of that block) |
| `refinement_zmax` | z of all refinement interfaces, copied from the ESSI file (may be empty) |
| `node_ghost` | 1 for a ghost-row node, else 0 (int8, N) |
| `block_ghost_start` | first ghost-row node of each block (int64, n_blocks); equals `block_node_start[b+1]` if the block has none |
| `near_fine`, `near_coarse` | the C, R values used |

## Blocks

Block 0 is the top grid; the file holds the blocks from there down to the one that
contains the box bottom, and leaves out blocks below it. Nodes are ordered block by
block, block 0 first, so `node_motion_data` keeps its layout. A node of block b has
indices I, J (0 .. Lx/h_b, Ly/h_b on the box, stored from -`lo` to +`lo` beyond
it) and K (rows from the top row of the block, z = `block_ztop` + K h_b):

- A block above the bottom block holds the side walls only, on all of its rows
  down to its interface (K = 0 .. last row): I or J within `li` of the box
  edge, `li` counted in that block's spacing.
- The bottom block holds rows K = 0 .. KZ + `lo` (KZ = (`depth` - top of block) / h_b),
  with the side-wall nodes and the bottom layers K >= KZ - `li` + 1.

**Next to interfaces.** In the R rows at the bottom of a block above another block
(`--nearfine`, interface row included) and in the R first rows of a block below an
interface (`--nearcoarse`), the side-wall rule uses max(`li`, C) in place of `li`
(both zones apply where they overlap; block 0 has no zone at its top). `-li` larger
than C changes nothing there. These columns lie inside the box, so they need no wider
`ssioutput` window.

**Ghost rows.** If the ESSI file has `ghost_0/1/2 ijk layout` for a block that lies
above another block in the output, the nodes of the ghost row (one spacing of that
block below its interface, K = number of rows of the block) are added after the
block's regular nodes, with the `--nearfine` columns and the same outside layers;
`node_ghost` is 1 for them. Without those datasets a warning is printed for the block
and no ghost nodes are written. Ghost nodes are not in the continuity check or the
count of main layers; the printed summary gives the near-interface extras and
ghost nodes per block. `block_zbot` is the last regular row.

The row on an interface is therefore written for both blocks; every second point
of it (the points the two blocks share) has the same x, y, z in both. A file with a
single block has the same nodes as before, with the extra datasets above.

**Continuity check.** For the shell nodes that exist in both blocks at the same
point, the script prints the largest |fine - coarse| over the kept time samples and
that value divided by the peak motion, for each interface. This is information
only. SW4 enforces continuity across the interface, so a large value points to
compression error or a problem with the file.

## Layers of nodes

SW4's DRM shell is always 4 layers of grid points on the four sides and the
bottom of the box, counted inwards from each face. These are the *main* layers.
A file with `-li 4 -lo 0` holds exactly those nodes.

When SW4 interpolates the node motions in space (`DRM ... h=`), more data makes
the interpolation more accurate, so by default the file also holds *auxiliary*
layers: a fifth layer inside the box and one layer outside it (`-li 5 -lo 1`).
The outside layer goes around the four sides and below the bottom; there is none
above the free surface. Node coordinates stay relative to the DRM origin, so
outside nodes have negative or larger-than-box coordinates.

The auxiliary layers are data only:

- `drm_origin` and `drm_shape` still describe the box itself, and SW4 builds its
  grid from them, so the grid is the same whatever the layer counts.
- SW4 reads `layers_in` and `layers_out`, and works out from each node's
  coordinates and the box size whether it is in the 4 main layers.
- Without `h=` (or with `h=` equal to the file's `h`), SW4 uses the main-layer
  nodes only and ignores the rest; it prints how many it ignored.
- With `h=`, SW4 generates its own 4 layers of DRM nodes and interpolates each
  one from the file's nodes, auxiliary ones included.

SW4 interpolates with `layers_in + layers_out` points per direction (at most 8):

| `-li` / `-lo` | Points per direction | File size | Value error at 8 points per wavelength |
|---|---|---|---|
| 4 / 0 | 4 (cubic) | 1x | about 1.4 % |
| 5 / 1 (default) | 6 (quintic) | about 1.5x | about 0.14 % |
| 6 / 2 | 8 | about 2x | about 0.02 % |

The errors are worst cases for the shortest wave, with the SW4 grid at half the
file spacing; "points per wavelength" is on the file (base run) grid. Only an
SW4 with this feature can read files that have auxiliary layers. An older SW4
would treat every node as a DRM node; for it, write the file with `-li 4 -lo 0`.

## Peak motion and zfp-accuracy

While it reads the node series, the script tracks the largest absolute value per
component (over all ESSI time steps of the nodes it extracts) and prints it. It
then reads the compression settings of the ESSI file and reports what they mean
for motions of that size. The peak is over all blocks. The compression is read
for each block: one line if all blocks agree, otherwise one per block (the
recommendation is then for the block with the coarsest compression).

`ssioutput ... zfp-accuracy=tol` is an absolute tolerance, in the units of the
stored motion: every value is within `tol` of the original (ZFP rounds `tol`
down to a power of two, and its actual error is usually several times smaller).
Whether that is tight enough depends on the size of the motions at the DRM box,
so the script prints the bound as a percentage of the peak, and:

- **OK** when the bound is at or below 0.01 % of the peak;
- **Acceptable** up to 0.1 %, with the `zfp-accuracy` that would give 0.01 %;
- **TOO COARSE** above that, with the `zfp-accuracy` to rerun the base run with.

The recommended value is the power of ten at or below 1e-4 times the peak. The
report also gives the worst-case growth of the bound where SW4 interpolates just
below the free surface (3.0x with the default layers), since the stencil is
one-sided there. For uncompressed or losslessly compressed files it only prints
the value to use if you do compress; for ZFP's rate and precision modes no bound
can be derived from the file.

## Spatial interpolation

The script does not interpolate in space. Every DRM node must lie on the ESSI
grid: its grid index, relative to the ESSI origin, has to be within 1e-6 of a
whole number. In practice the DRM origin must be on the ESSI grid and `h` in the
CSV equal to the ESSI spacing (a whole multiple of it also works). The script
prints `All N nodes are on the ESSI grid`, or stops with an error that says how
many nodes are off the grid. (Earlier versions interpolated off-grid nodes
trilinearly; that has moved into SW4.)

**A DRM run on a finer grid than the ESSI file.** Give the grid spacing of the
DRM run on the SW4 `DRM` line:

```
DRM file=/path/to/DRMNodeMotion.h5 h=6.25
```

SW4 then generates the DRM nodes of its own grid (always 4 layers) and
interpolates the node motions onto them with a Lagrange polynomial through
`layers_in + layers_out` points in each direction: 6 points with the default
layers, 4 for a plain 4-layer file (see *Layers of nodes*). The node file stays
at the size of the coarse node set. SW4 checks:

- `h=` must be positive, and each box length a whole multiple of it (within 1e-6
  cells). The box must also be a whole multiple of the file's node spacing.
- Every DRM node must be covered by the nodes in the file: the 4 layers of the
  run reach 3 `h=` into the box, so 3 `h=` may not exceed (`layers_in` - 1) file
  spacings. For a 4-layer file that means `h=` no larger than the file's spacing.
- A node within 1e-6 of a file grid plane takes that plane's values without
  interpolation in that direction. SW4 prints
  `Use 6-point (degree 5) interpolation per direction (k of N DRM nodes are off the grid of the file ...)`.
- If `h=` equals the file's spacing (to 1e-9, relative) or is not given, nothing
  is interpolated.

Across the shell one polynomial runs through all the file's layers of that face
(the outside one included). Along the faces the stencil is centred on the DRM
node (3 file nodes on either side with the default layers) and shifted where the
data ends: below the free surface, and at the outer edge of the outside layers.

Interpolation adds no information beyond the ESSI resolution: the base run has
to resolve the frequencies of interest at the DRM box faces.

## Downsampling in time (`-t n`)

The output keeps ESSI samples n-1, 2n-1, 3n-1, ..., and its `dt` is n times the
ESSI sample spacing. These are the samples at t = dt, 2 dt, 3 dt, ..., which is
where SW4 places the output columns (see *Time convention*). Versions before
this fix kept samples 0, n, 2n, ..., which put every boundary motion (n-1) ESSI
steps late; regenerate files made with `-t` > 1. SW4 reads `dt` from the file
and spline-interpolates each node's series onto its own time step, so nothing
else needs changing. No anti-alias filter is
applied: the ESSI motions must have no content above the new Nyquist frequency,
1/(2 n dt_ESSI), which the script prints. A safe choice keeps it at least 2 to 3
times the simulation's maximum resolved frequency. Only the kept samples are
stored as each ESSI chunk is read, so memory per rank and the file size drop by
about n. The read time does not change (every chunk is still read in full), and
the reported peak motion is still taken over all ESSI time steps.

## Time convention

SW4 stores ESSI sample i at t = (i+1) x `timestep` (the first sample is the
first stored step, not t = 0), and its DRM code places output column m at
t = (m+1) x `dt`, after a zero sample at t = 0. The script relies on the ESSI
`time start` being one `timestep`, i.e. a source run that starts at t = 0, and
warns if it is not.

**`ssioutput dumpInterval`.** An SW4 with the ESSI fix writes `timestep` as the
spacing of the stored samples (solver dt x dumpInterval), `time start` as the
time of the first stored sample, and the interval itself as `dump interval`.
The script reads these and needs no option. Older SW4 versions wrote the solver
dt as `timestep` whatever the dumpInterval, and could overwrite the last stored
sample with the solution at the final step. For an ESSI file from an older SW4
whose source run used `dumpInterval=k` with k > 1, pass `-k k`: the script then
scales the sample spacing by k and drops the last sample. Without `-k` such a
file is read as if every step were stored, which it cannot detect. Files from
runs without `dumpInterval` (or with 1) need nothing.

## Chunk layout (`-c`)

`node_motion_data` is written in chunks of 192 rows (64 nodes x 3 components) by
`--chunktime` time samples, both shrunk if the dataset is smaller. SW4 reads the
file one time window at a time (`window=` on the `DRM` line), so keep
`--chunktime` equal to the SW4 window or a divisor of it. A mismatch only costs
I/O speed, never accuracy.

To check or change the layout of an existing file:

```
h5dump -pH DRMNodeMotion.h5 | grep -A3 node_motion_data
h5repack -l node_motion_data:CHUNK=192x512 DRMNodeMotion.h5 DRMNodeMotion_chunked.h5
```

## Using the file in SW4

```
DRM file=/path/to/DRMNodeMotion.h5 window=512 overlap=16
```

`window=` is the number of time intervals each DRM source keeps in memory
(default 512, `0` = the whole series), and `overlap=` is the number of extra
samples fitted on each side of a window (default 16). `h=` sets the grid spacing
of the DRM run (default: the file's `h`); when it differs from the file's `h`,
SW4 interpolates the node motions in space (see *Spatial interpolation*). In
that case each rank holds one time window of the file nodes it interpolates
from while a window loads; SW4 prints the size for the busiest rank. At startup SW4 prints the
number of DRM nodes each rank owns and the estimated memory on the busiest rank.

**Time step and run length.** SW4 computes the DRM run's time step from the CFL
condition, exactly as for a regular run (grid spacing `h`, material, attenuation),
and interpolates the node motions in time; the file's `dt` is only the sample
spacing. It prints both. The node motions cover t = 0 to nt x `dt`:

- `time t=...` is honoured, but capped at the end of the node motions (with a
  warning). To run the whole record, give the record length or anything larger.
- `time steps=...` is kept as given; SW4 warns if the steps run past the end of
  the node motions, where the boundary motion is held constant.

## Example usage

```
mpirun -np 1 python convert_sw4drm.py -e /resnick/groups/enceladus/fxia/2025_lbnl/06_basin_drm/drm_files/ssi.ssi -d /resnick/groups/enceladus/fxia/2025_lbnl/06_basin_drm/drm_config.csv -s /resnick/groups/enceladus/fxia/2025_lbnl/06_basin_drm/drm_inputs -v
```

On Perlmutter, with the conda environment that has mpi4py:

```
srun -n 77 python convert_sw4drm.py -e $PSCRATCH/run/ssi.ssi -d drm_config.csv -s $PSCRATCH/run/drm -t 1 -c 512 -v
```

The script prints the recommended number of ranks, which is the number of ESSI
chunks the DRM nodes touch.
