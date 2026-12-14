# Regression test for the frame transformations in Schwarzschild coordinates

# With -t, the Riemann solvers work in a locally orthonormal frame at each interface.
# Until #761, the Schwarzschild transformation at theta-interfaces scaled u^theta by 1/r
# instead of r, so any flow in theta got the wrong normal velocity, by a factor of r^2,
# in the Riemann problem. No other runnable test uses Schwarzschild coordinates, and
# radial flows never exercise this transformation.
#
# This test perturbs 2D Bondi accretion in theta so that the gas moves in theta, and
# runs it with HLLE twice: with frame transformations (-t, hlle_rel.cpp) and without them
# (hlle_rel_no_transform.cpp). For this diagonal metric the two agree to the precision
# of the float32 VTK output; with the #761 bug they differ by 6e-3 to 0.5 in the relative
# L1 norm of rho, u^r, and u^theta.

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
_builds = [('transform', ['g', 't']),
           ('no_transform', ['g'])]

# largest tolerated relative L1 difference between the two builds
_tolerance = 1.0e-4
# smallest max |u^theta| for the test to exercise the theta transformation
_vel2_min = 1.0e-3


# Prepare Athena++
def prepare(**kwargs):
    logger.debug('Running test ' + __name__)
    for label, flags in _builds:
        athena.configure(*flags,
                         prob='gr_bondi',
                         coord='schwarzschild',
                         flux='hlle', **kwargs)
        athena.make()
        move(_exec, _exec + '_' + label)


# Run Athena++
def run(**kwargs):
    for label, _ in _builds:
        move(_exec + '_' + label, _exec)
        athena.run('hydro_gr/athinput.bondi_theta',
                   ['job/problem_id=gr_bondi_theta_' + label])
        move(_exec, _exec + '_' + label)


def load(label):
    filename = 'bin/gr_bondi_theta_{0}.block0.out1.00001.vtk'.format(label)
    data = athena_read.vtk(filename)[3]
    return {'rho': data['rho'], 'vel1': data['vel'][..., 0], 'vel2': data['vel'][..., 1]}


# Analyze outputs
def analyze():
    analyze_status = True
    data = {label: load(label) for label, _ in _builds}
    # the perturbation must have set the gas moving in theta for the test to mean anything
    vel2_max = np.abs(data['no_transform']['vel2']).max()
    logger.info('max |u^theta| = {0:.3e}'.format(vel2_max))
    if not vel2_max > _vel2_min:
        logger.warning('flow in theta too weak to test the transformation')
        analyze_status = False
    for name in ('rho', 'vel1', 'vel2'):
        a = data['transform'][name]
        b = data['no_transform'][name]
        difference = np.abs(a - b).sum() / np.abs(b).sum()
        logger.info('{0}: relative L1 difference between builds = {1:.3e}'
                    .format(name, difference))
        if not difference < _tolerance:
            logger.warning('{0}: builds with and without -t disagree ({1:.3e} > {2})'
                           .format(name, difference, _tolerance))
            analyze_status = False
    return analyze_status
