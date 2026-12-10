"""Component test for the Python remapping wrapper (tools/python/upsy/remap.py) and
the Fortran program UPSY_calculate_remapping_weights behind it.

Remaps an analytical test field from every mesh to every lon/lat-grid in the
test_meshes_and_grids directory, for every supported Arakawa grid on the mesh
(vertices and triangles) and every supported remapping method.

Usage:
    python3 remapping_test.py [test_meshes_and_grids_dir] [results_dir] [weights_dir] [--figures FIGURES_DIR]

If --figures is given, a figure comparing the source and destination fields is
saved for every combination (for visual inspection only; the figures are not checked).
The lon/lat-grid is shown on a globe, seen from below the South Pole (grid cells
outside the mesh domain have no overlapping source cells, so they are NaN and not shown).
"""

import argparse
import os
import sys
import time
from pathlib import Path

import netCDF4
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'tools' / 'python'))
from upsy.remap import Remapper

# Mesh Arakawa grids to test (c-grid is not yet supported)
MESH_ARAKAWA_GRIDS = {'a': 'vertices', 'b': 'triangles'}

# Remapping methods to test
METHODS = ['nearest_neighbour', 'first_order_conservative', 'second_order_conservative']

# Projection relating x/y-coordinates to longitude/latitude (all test meshes and grids are of Antarctica)
PROJECTION = 'oblique_stereographic_Antarctica'

# Parameters of that projection (as in src/UPSY/basic/projections/projection_oblique_stereographic.f90),
# needed only to draw the mesh domain on the globe in the figures
EARTH_RADIUS = 6.371221e6   # [m]
BETA_STEREO  = 71.0         # [degrees] Standard parallel

# Number of processes to calculate weights with, and maximum time per set of weights
N_PROCS = 2
TIMEOUT = 600


def test_field(lon, lat):
    """A smooth field with some structure at different scales (lon, lat in degrees);
    the same as in component_test_remapping_lonlat_grid_to_mesh. On the mesh, it is
    evaluated at the lon/lat of the vertices/triangle centres."""
    return (np.cos(5 * np.pi * lon / 180) * np.cos(27 * np.pi * lat / 180))


def read_lonlat_grid(filename):
    with netCDF4.Dataset(filename) as ds:
        return ds['lon'][:].data, ds['lat'][:].data


def read_mesh(filename, Arakawa_grid):
    """Coordinates of the mesh vertices (a) or triangle geometric centres (b),
    and the polygons of their Voronoi cells/triangles (for plotting)."""
    with netCDF4.Dataset(filename) as ds:
        if Arakawa_grid == 'a':
            xy    = ds['V'    ][:].data
            Vor   = ds['Vor'  ][:].data
            nVVor = ds['nVVor'][:].data
            VVor  = ds['VVor' ][:].data - 1
            polygons = [Vor[:, VVor[:nVVor[vi], vi]].T for vi in range(xy.shape[1])]
        elif Arakawa_grid == 'b':
            xy  = ds['TriGC'][:].data
            V   = ds['V'    ][:].data
            Tri = ds['Tri'  ][:].data - 1
            polygons = list(np.transpose(V[:, Tri], (2, 1, 0)))
        else:
            raise ValueError(f"unsupported Arakawa grid '{Arakawa_grid}'")
    return xy[0], xy[1], polygons


def write_result(filename, d, dims, attrs):
    """Write a remapped field to a NetCDF file. The global attributes of the
    weights file (program info) are copied along, so the test suite can
    check which build of UPSY_calculate_remapping_weights produced them."""
    with netCDF4.Dataset(filename, 'w') as ds:
        ds.setncatts(attrs)
        for name, size in zip(dims, d.shape):
            ds.createDimension(name, size)
        ds.createVariable('d', 'f8', dims)[:] = d


def orthographic_from_below(lon, lat):
    """Orthographic projection of the unit sphere, seen from directly below the South Pole,
    i.e. what a 3D globe looks like from there (only the southern hemisphere is visible).
    Oriented like the Antarctic stereographic projection (0 degrees east pointing up),
    so that the globe lines up with the mesh."""
    lon, lat = np.radians(lon), np.radians(lat)
    return np.cos(lat) * np.sin(lon), np.cos(lat) * np.cos(lon)


def inverse_stereographic_Antarctica(x, y):
    """lon/lat (degrees) of points (x,y) [m] in the Antarctic polar stereographic projection."""
    alpha = np.radians(90.0 - BETA_STEREO)
    rho = np.hypot(x, y)
    lon = np.degrees(np.arctan2(x, y))
    lat = np.degrees(2.0 * np.arctan(rho / (EARTH_RADIUS * (1.0 + np.cos(alpha)))) - np.pi / 2)
    return lon, lat


def plot_lonlat_grid_on_globe(ax, lon, lat, d, mesh_domain, **kwargs):
    """Plot lon/lat-gridded data d[lat,lon] on a globe seen from below the South Pole,
    with a graticule, and the outline of the mesh domain [xmin, xmax, ymin, ymax]."""

    # Cell edges (the cells in the first/last row are bounded by the poles, and only
    # the southern hemisphere is visible, so cut the cells off at the equator)
    dlon, dlat = lon[1] - lon[0], lat[1] - lat[0]
    lon_edges = np.concatenate((lon - dlon / 2, [lon[-1] + dlon / 2]))

    # Globe background (destination cells without data are NaN, and are not drawn)
    t = np.linspace(0, 360, 361)
    ax.fill(*orthographic_from_below(t, np.zeros_like(t)), color='0.85', zorder=0)

    lat_edges = np.clip(np.concatenate((lat - dlat / 2, [lat[-1] + dlat / 2])), -90.0, 0.0)
    rows = lat - dlat / 2 < 0.0
    lat_edges = lat_edges[:np.flatnonzero(rows)[-1] + 2]
    X, Y = orthographic_from_below(lon_edges[None, :], lat_edges[:, None])
    pc = ax.pcolormesh(X, Y, d[rows, :], shading='flat', **kwargs)

    # Graticule (every 30 degrees) and the edge of the globe (the equator)
    for lat_g in (-90 + 30 * np.arange(1, 4)):
        ax.plot(*orthographic_from_below(t, np.full_like(t, lat_g)), color='w', lw=0.4, alpha=0.6)
    for lon_g in range(0, 360, 30):
        s = np.linspace(-90, 0, 91)
        ax.plot(*orthographic_from_below(np.full_like(s, lon_g), s), color='w', lw=0.4, alpha=0.6)
    ax.plot(*orthographic_from_below(t, np.zeros_like(t)), color='k', lw=1.0)

    # Mesh domain
    xmin, xmax, ymin, ymax = mesh_domain
    s = np.linspace(0, 1, 200)
    xb = np.concatenate((xmin + (xmax - xmin) * s, np.full_like(s, xmax), xmax - (xmax - xmin) * s, np.full_like(s, xmin)))
    yb = np.concatenate((np.full_like(s, ymin), ymin + (ymax - ymin) * s, np.full_like(s, ymax), ymax - (ymax - ymin) * s))
    ax.plot(*orthographic_from_below(*inverse_stereographic_Antarctica(xb, yb)), color='r', lw=1.0)

    ax.set_xlim(-1.02, 1.02)
    ax.set_ylim(-1.02, 1.02)
    return pc


def plot_comparison(filename, title, lon, lat, polygons, d_mesh, d_lonlat_grid):
    """1x2 figure: source (mesh) -> destination (lon/lat-grid, on a globe seen from below)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    cmap = plt.get_cmap('viridis')
    # nanmin/nanmax: destination cells without any overlapping source cells are NaN
    norm = plt.Normalize(min(np.nanmin(d_lonlat_grid), np.nanmin(d_mesh)), max(np.nanmax(d_lonlat_grid), np.nanmax(d_mesh)))

    def plot_mesh(ax, d):
        return ax.add_collection(PolyCollection(polygons, array=d, cmap=cmap, norm=norm,
                                                edgecolors='face', linewidths=0.2))

    # Mesh domain (from the polygons, which include the domain border)
    all_xy = np.concatenate(polygons)
    mesh_domain = (all_xy[:, 0].min(), all_xy[:, 0].max(), all_xy[:, 1].min(), all_xy[:, 1].max())

    fig, axs = plt.subplots(1, 2, figsize=(12, 6), constrained_layout=True)
    pc = plot_mesh(axs[0], d_mesh)
    plot_lonlat_grid_on_globe(axs[1], lon, lat, d_lonlat_grid, mesh_domain, cmap=cmap, norm=norm)

    axs[0].set_title('source')
    axs[1].set_title('destination (seen from below the South Pole; red: mesh domain)')

    axs[0].set_xlim(mesh_domain[0], mesh_domain[1])
    axs[0].set_ylim(mesh_domain[2], mesh_domain[3])
    for ax in axs.flat:
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
    axs[1].axis('off')
    fig.colorbar(pc, ax=axs, shrink=0.6, label='test field')
    fig.suptitle(title)
    fig.savefig(filename, dpi=100)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('test_meshes_and_grids_dir')
    parser.add_argument('results_dir')
    parser.add_argument('weights_dir')
    parser.add_argument('--figures', metavar='FIGURES_DIR')
    args = parser.parse_args()

    grids  = sorted(Path(args.test_meshes_and_grids_dir).glob('lonlat_grid_*.nc'))
    meshes = sorted(Path(args.test_meshes_and_grids_dir).glob('mesh_*.nc'))
    if not grids or not meshes:
        raise FileNotFoundError(f'no lon/lat-grids and/or meshes found in {args.test_meshes_and_grids_dir}')

    os.makedirs(args.results_dir, exist_ok=True)
    if args.figures:
        os.makedirs(args.figures, exist_ok=True)

    remapper = Remapper(weights_dir=args.weights_dir, n_procs=N_PROCS, timeout=TIMEOUT)

    n_total = len(grids) * len(meshes) * len(MESH_ARAKAWA_GRIDS) * len(METHODS)
    i = 0

    for mesh in meshes:
        for Arakawa_grid, mesh_location in MESH_ARAKAWA_GRIDS.items():

            xm, ym, polygons = read_mesh(mesh, Arakawa_grid)
            d_mesh = test_field(*inverse_stereographic_Antarctica(xm, ym))

            for grid in grids:

                lon, lat = read_lonlat_grid(grid)

                for method in METHODS:
                    i += 1
                    print(f'[{i:3d}/{n_total}] {mesh.stem} ({mesh_location}) -> {grid.stem}, {method}',
                          end='', flush=True)
                    t0 = time.time()

                    map_m2g = remapper.get_map(mesh, grid, method, PROJECTION, Arakawa_grid, 'a')
                    d_lonlat_grid = map_m2g.apply(d_mesh)
                    write_result(
                        Path(args.results_dir) / f'res_{mesh.stem}_{mesh_location}_TO_{grid.stem}_{method}.nc',
                        d_lonlat_grid, ('lat', 'lon'), map_m2g.attrs)

                    if args.figures:
                        plot_comparison(
                            Path(args.figures) / f'{mesh.stem}_{mesh_location}_TO_{grid.stem}_{method}.png',
                            f'{mesh.name} ({mesh_location})\n{grid.name}\n{method}',
                            lon, lat, polygons, d_mesh, d_lonlat_grid)

                    print(f': {time.time() - t0:.1f} s', flush=True)


if __name__ == '__main__':
    main()
