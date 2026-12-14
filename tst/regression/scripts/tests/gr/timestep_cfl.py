# Regression test for the GR hyperbolic timestep in curved coordinates

# The GR timestep is the CFL number times the shortest coordinate light-crossing time of
# any cell, dx^i / (dx^i/dt)_max, where dx^i is the coordinate width of the cell and
# (dx^i/dt)_max is the coordinate speed of light from the inverse metric at the cell
# center. Until #759 the code divided the proper widths from CenterWidth*() by the
# coordinate light speeds, which overestimated the timestep by a factor of about r in
# theta and 1/alpha in r. No other runnable test uses Schwarzschild or Kerr-Schild
# coordinates, so this test computes the expected initial timestep independently in
# Python for each coordinate system and compares it to the one the code reports.
#
# Each coordinate system is run on three 3D grids, refined in r, theta, and phi
# respectively, so that each direction sets the timestep in one of them. The radial
# grid is nonuniform (x1rat != 1). The test reproduces the code's own cell-center
# definitions, so it checks the timestep to roundoff.

# Modules
import logging
import numpy as np
import os
import sys
from shutil import move
import scripts.utils.athena as athena
sys.path.insert(0, '../../vis/python')
import athena_read  # noqa
athena_read.check_nan_flag = True
logger = logging.getLogger('athena' + __name__[7:])  # set logger name based on module

_exec = os.path.join('bin', 'athena')
_cfl = 0.4  # as in the input file
_tolerance = 1.0e-12  # relative

# Coordinate systems: (coord, black hole spin, r_min)
_coords = [('schwarzschild', 0.0, 3.0),
           ('kerr-schild', 0.9, 2.0)]

# Domain shared by all cases, as in the input file (r_min is set per coordinate system)
_r_max = 20.0
_x1rat = 1.05
_theta_min = np.pi / 4.0
_theta_max = 3.0 * np.pi / 4.0
_phi_min = 0.0
_phi_max = np.pi / 2.0

# Grids: (label, (nx1, nx2, nx3), direction expected to set the timestep)
_grids = [('r', (64, 4, 4), 0),
          ('theta', (8, 64, 4), 1),
          ('phi', (8, 4, 64), 2)]


# Prepare Athena++
def prepare(**kwargs):
    logger.debug('Running test ' + __name__)
    for coord, _, _ in _coords:
        athena.configure('g',
                         prob='gr_bondi',
                         coord=coord,
                         flux='hlle', **kwargs)
        athena.make()
        move(_exec, _exec + '_' + coord)


# Run Athena++
def run(**kwargs):
    for coord, spin, r_min in _coords:
        move(_exec + '_' + coord, _exec)
        for label, (nx1, nx2, nx3), _ in _grids:
            arguments = ['job/problem_id=gr_cfl_{0}_{1}'.format(coord, label),
                         'mesh/nx1={0}'.format(nx1),
                         'mesh/nx2={0}'.format(nx2),
                         'mesh/nx3={0}'.format(nx3),
                         'mesh/x1min={0}'.format(r_min),
                         'coord/a={0}'.format(spin)]
            athena.run('hydro_gr/athinput.timestep_cfl', arguments)
        move(_exec, _exec + '_' + coord)


def faces(xmin, xmax, n, rat=1.0):
    """Cell faces as computed by DefaultMeshGeneratorX? in src/mesh/mesh.hpp."""
    x = np.arange(n + 1) / n
    if rat == 1.0:
        rw = x
        lw = 1.0 - x
    else:
        ratn = rat**n
        rnx = rat**(x * n)
        lw = (rnx - ratn) / (1.0 - ratn)
        rw = 1.0 - lw
    f = lw * xmin + rw * xmax
    f[0] = xmin
    f[-1] = xmax
    return f


def light_speed(g00, g0i, gii):
    """Coordinate speed of light in one direction from inverse metric components."""
    return -(np.sqrt(g0i**2 - g00 * gii) + np.abs(g0i)) / g00


def expected_dt(coord, spin, r_min, n):
    """Return the expected timestep and the time limit set by each direction."""
    m = 1.0
    r_f = faces(r_min, _r_max, n[0], _x1rat)
    th_f = faces(_theta_min, _theta_max, n[1])
    ph_f = faces(_phi_min, _phi_max, n[2])
    if coord == 'schwarzschild':
        r = np.cbrt(0.5 * (r_f[:-1]**3 + r_f[1:]**3))
        th = np.arccos(0.5 * (np.cos(th_f[:-1]) + np.cos(th_f[1:])))
    else:
        r = 0.5 * (r_f[:-1] + r_f[1:])
        th = 0.5 * (th_f[:-1] + th_f[1:])
    r, th = np.meshgrid(r, th, indexing='ij')
    sin2 = np.sin(th)**2
    if coord == 'schwarzschild':
        alpha2 = 1.0 - 2.0 * m / r
        g00, g01, g03 = -1.0 / alpha2, 0.0, 0.0
        g11, g22, g33 = alpha2, 1.0 / r**2, 1.0 / (r**2 * sin2)
    else:
        sigma = r**2 + spin**2 * np.cos(th)**2
        delta = r**2 - 2.0 * m * r + spin**2
        g00, g01, g03 = -(1.0 + 2.0 * m * r / sigma), 2.0 * m * r / sigma, 0.0
        g11, g22, g33 = delta / sigma, 1.0 / sigma, 1.0 / (sigma * sin2)
    dr = np.diff(r_f)[:, None]
    dth = np.diff(th_f)[None, :]
    dph = np.diff(ph_f)[0]  # uniform in phi
    limits = [np.min(dr / light_speed(g00, g01, g11)),
              np.min(dth / light_speed(g00, 0.0, g22)),
              np.min(dph / light_speed(g00, g03, g33))]
    return _cfl * min(limits), limits


# Analyze outputs
def analyze():
    analyze_status = True
    for coord, spin, r_min in _coords:
        for label, n, binding in _grids:
            dt_expected, limits = expected_dt(coord, spin, r_min, n)
            # make sure the case exercises the direction it is meant to
            others = [limits[d] for d in range(3) if d != binding]
            if not limits[binding] < 0.9 * min(others):
                logger.warning('{0} {1}: direction {2} does not set the timestep: {3}'
                               .format(coord, label, binding, limits))
                analyze_status = False
            filename = 'bin/gr_cfl_{0}_{1}.hst'.format(coord, label)
            dt = athena_read.hst(filename)['dt'][0]
            error = abs(dt - dt_expected) / dt_expected
            logger.info('{0} {1}: dt = {2:.10e}, expected {3:.10e}, rel. error {4:.2e}'
                        .format(coord, label, dt, dt_expected, error))
            if not error < _tolerance:
                logger.warning('{0} {1}: timestep is off by a factor of {2:.6g}'
                               .format(coord, label, dt / dt_expected))
                analyze_status = False
    return analyze_status
