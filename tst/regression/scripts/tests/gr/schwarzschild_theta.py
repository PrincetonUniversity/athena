# Regression tests for theta-direction geometry in Schwarzschild coordinates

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
#
# A second, very short run puts the theta boundary next to the pole, so that the first
# ghost cell straddles the pole, and checks that the first step leaves the density
# essentially unchanged. With a cell-center definition that gives that ghost cell the
# same theta as its active neighbor (as in #760, where curvilinear reconstruction then
# divides by dx2v = 0), every cell of the first active row drops to the density floor.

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

# near-pole run: a theta grid whose first ghost cell is [-dtheta/2, dtheta/2], and one
# short step
_pole_arguments = ['mesh/nx2=16', 'mesh/x2min=0.0625', 'mesh/x2max=2.0625',
                   'time/tlim=0.0001']
# largest tolerated relative change of the density in the near-pole run
_pole_tolerance = 1.0e-3  # one normal step changes it by ~2e-6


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
        athena.run('hydro_gr/athinput.bondi_theta',
                   ['job/problem_id=gr_bondi_pole_' + label] + _pole_arguments)
        move(_exec, _exec + '_' + label)


def load(label, problem='theta', index=1):
    filename = 'bin/gr_bondi_{0}_{1}.block0.out1.{2:05d}.vtk'.format(problem, label,
                                                                     index)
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
    for label, _ in _builds:
        rho_0 = load(label, 'pole', 0)['rho']
        rho_1 = load(label, 'pole', 1)['rho']
        change = np.abs(rho_1 / rho_0 - 1.0).max()
        logger.info('{0}: max relative density change near the pole = {1:.3e}'
                    .format(label, change))
        if not change < _pole_tolerance:
            logger.warning('{0}: density changed by {1:.3e} in one step near the pole'
                           .format(label, change))
            analyze_status = False
    return analyze_status
