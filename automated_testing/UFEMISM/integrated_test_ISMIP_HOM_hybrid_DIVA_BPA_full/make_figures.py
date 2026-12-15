#!/usr/bin/env python3
"""Create the ISMIP-HOM hybrid DIVA/BPA benchmark figure for the UFEMISM weekly benchmarks.

Three panels for ISMIP-HOM experiment A, L = 20 km:
  A) uabs_surf from the BPA run (reference solution)
  B) error in uabs_surf of the DIVA run, relative to BPA (DIVA - BPA)
  C) error in uabs_surf of the hybrid DIVA/BPA run, relative to BPA (hybrid - BPA)

The outline of the BPA mask used by the hybrid run is drawn on panels B and C.
"""

import argparse
import os

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import netCDF4
import numpy as np


EXPERIMENT = 'ISMIP_HOM_A_20'
FIELD = 'uabs_surf'
MASK_FILE = os.path.join('input_files', 'mask_BPA_ISMIP_HOM_A_20_heart.nc')


def read_mesh_field(results_folder, field):
    """Read the mesh and the final time slice of a triangle field from main output."""
    filename = os.path.join(results_folder, 'main_output_ANT_00001.nc')
    if not os.path.exists(filename):
        raise FileNotFoundError(f'Required UFEMISM output not found: {filename}')

    with netCDF4.Dataset(filename, 'r') as ds:
        if field not in ds.variables:
            raise KeyError(f'{field} not found in {filename}')
        V = np.asarray(ds['V'][:], dtype=float)
        Tri = np.asarray(ds['Tri'][:], dtype=int) - 1  # Fortran 1-based -> 0-based
        values = np.asarray(ds[field][-1, :], dtype=float)

    return V, Tri, values


def read_mask(mask_file):
    """Read the gridded BPA mask used by the hybrid run."""
    with netCDF4.Dataset(mask_file, 'r') as ds:
        x = np.asarray(ds['x'][:], dtype=float)
        y = np.asarray(ds['y'][:], dtype=float)
        mask = np.asarray(ds['mask_BPA'][:], dtype=float)
    return x, y, mask


def plot_mask_outline(ax, mask_data):
    """Draw the outline of the BPA region."""
    x, y, mask = mask_data
    ax.contour(x / 1e3, y / 1e3, mask, levels=[0.5], colors='k', linewidths=1.2)


def main():
    parser = argparse.ArgumentParser(
        description='Create ISMIP-HOM hybrid DIVA/BPA benchmark figure from UFEMISM results.'
    )
    parser.add_argument(
        '--results-root',
        default='.',
        help='Path to the folder containing the UFEMISM results_* directories.',
    )
    parser.add_argument(
        '--output-dir',
        default=None,
        help='Directory where output figure PNG files are written.',
    )
    args = parser.parse_args()

    results_root = os.path.abspath(args.results_root)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.abspath(os.path.join(script_dir, '../../..'))

    if args.output_dir is None:
        output_dir = os.path.join(repo_root, 'automated_testing', 'figures')
    else:
        output_dir = os.path.abspath(args.output_dir)
    os.makedirs(output_dir, exist_ok=True)

    runs = {}
    for approx in ['BPA', 'DIVA', 'hybrid_DIVA_BPA']:
        folder = os.path.join(results_root, f'results_{EXPERIMENT}_{approx}')
        runs[approx] = read_mesh_field(folder, FIELD)

    V, Tri, u_BPA = runs['BPA']
    for approx in ['DIVA', 'hybrid_DIVA_BPA']:
        V2, Tri2, _ = runs[approx]
        if not (np.array_equal(V, V2) and np.array_equal(Tri, Tri2)):
            raise ValueError(f'Mesh of the {approx} run differs from the BPA run; cannot compare directly.')

    err_DIVA = runs['DIVA'][2] - u_BPA
    err_hybrid = runs['hybrid_DIVA_BPA'][2] - u_BPA

    mask_file = os.path.join(script_dir, MASK_FILE)
    mask_data = read_mask(mask_file) if os.path.exists(mask_file) else None

    triang = mtri.Triangulation(V[0, :] / 1e3, V[1, :] / 1e3, Tri.T)

    # Shared, symmetric colour scale for both error panels so they are directly comparable
    err_max = max(np.nanmax(np.abs(err_DIVA)), np.nanmax(np.abs(err_hybrid)))
    if err_max == 0.0:
        err_max = 1.0

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0), dpi=100, sharex=True, sharey=True)

    panels = [
        (axes[0], u_BPA, 'viridis', np.nanmin(u_BPA), np.nanmax(u_BPA),
         'A) BPA', 'uabs_surf (m yr$^{-1}$)'),
        (axes[1], err_DIVA, 'RdBu_r', -err_max, err_max,
         'B) DIVA $-$ BPA', 'Error in uabs_surf (m yr$^{-1}$)'),
        (axes[2], err_hybrid, 'RdBu_r', -err_max, err_max,
         'C) hybrid $-$ BPA', 'Error in uabs_surf (m yr$^{-1}$)'),
    ]

    for ax, values, cmap, vmin, vmax, title, cbar_label in panels:
        pc = ax.tripcolor(triang, facecolors=values, cmap=cmap, vmin=vmin, vmax=vmax, shading='flat')
        cbar = fig.colorbar(pc, ax=ax, orientation='horizontal', pad=0.12, fraction=0.05)
        cbar.set_label(cbar_label, fontsize=11)
        ax.set_title(title, fontsize=13)
        ax.set_aspect('equal')
        ax.set_xlabel('x (km)', fontsize=11)
        ax.set_xlim(triang.x.min(), triang.x.max())
        ax.set_ylim(triang.y.min(), triang.y.max())

    axes[0].set_ylabel('y (km)', fontsize=11)

    if mask_data is not None:
        plot_mask_outline(axes[1], mask_data)
        plot_mask_outline(axes[2], mask_data)

    fig.suptitle('ISMIP-HOM A, L = 20 km: surface ice speed', fontsize=14)

    output_file = os.path.join(output_dir, 'Fig_integrated_test_ISMIP_HOM_hybrid_DIVA_BPA_full.png')
    fig.savefig(output_file, dpi=100, bbox_inches='tight')
    print(f'Figure saved to {output_file}')
    plt.close(fig)


if __name__ == '__main__':
    main()
