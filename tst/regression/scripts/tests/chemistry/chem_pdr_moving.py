# regression test for moving PDR chemistry
# The PDR moving with vx = 5 km/s is compared to the reference solution with vx = 0,
# shifted by vx*t, excluding the edges of the cloud.

# Modules
import os
import logging
import numpy as np                             # standard Python module for numerics
import sys                                     # standard Python module to change path
import scripts.utils.athena as athena          # utilities for running Athena++
sys.path.insert(0, '../../vis/python')         # insert path to Python read scripts
import athena_read                             # noqa
import chemistry                               # noqa utilities for chemistry output
logger = logging.getLogger('athena' + __name__[7:])  # set logger name based on module

_vx = 5.          # velocity of the moving PDR in code units (km/s)
_tlim = 0.1       # time of comparison in code units (pc/(km/s))
_xc_start = 5.    # initial left edge of the cloud in pc
_xc_end = 45.     # initial right edge of the cloud in pc
_edge = 0.5       # width in pc excluded from the comparison at each cloud edge


def prepare(**kwargs):
    try:
        if os.environ['CXX']:
            cxx = os.environ['CXX']
        else:
            cxx = 'g++'
    except KeyError:
        cxx = 'g++'
    athena.configure(
        prob='chem_pdr_moving',
        chemistry='gow17',
        eos='adiabatic',
        chem_radiation='six_ray',
        chem_ode_solver='cvode',
        cxx=cxx,
        cvode_path=os.environ['CVODE_PATH']
        )
    athena.make()


def run(**kwargs):
    arguments = ['time/tlim={}'.format(_tlim),
                 'time/ncycle_out=100',
                 'problem/vx_kms={}'.format(_vx)]
    athena.run('chemistry/athinput.pdr_moving', arguments)


def analyze():
    err_control = 1e-2
    small_ = 1e-10
    x, _, _, data_ref = athena_read.vtk('data/chem_pdr_moving_vx0.vtk')
    _, _, _, data_new = athena_read.vtk('bin/chem_gow17.block0.out1.00001.vtk')
    chemistry.get_gow17_fields(data_ref)
    chemistry.get_gow17_fields(data_new)
    species = data_new["species_all"]

    # shift of the moving PDR in number of cells
    xc = (x[:-1] + x[1:]) / 2.
    dx = xc[1] - xc[0]
    ish = int(round(_vx * _tlim / dx))
    # cells in the reference solution used for comparison, excluding the edges
    idx = np.where((xc >= _xc_start + _edge) & (xc <= _xc_end - _edge))[0]

    def get_rel_diff(key):
        f_ref = data_ref[key][0, 0, idx]
        f_new = data_new[key][0, 0, idx + ish]
        return (abs(f_new - f_ref) / (abs(f_ref) + small_)).max()

    # species
    ns = len(species)
    err_all = np.zeros(ns+1)
    for i in np.arange(ns):
        s = species[i]
        err_all[i] = get_rel_diff("r"+s)
        print(s, err_all[i])
    # temperature
    err_all[ns] = get_rel_diff("T")
    print("T", err_all[ns])
    err_max = err_all.max()
    if err_max < err_control:
        return True
    else:
        print("err_max", err_max)
        return False
