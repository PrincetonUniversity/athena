# Regression test of the PPM radial reconstruction weights in cylindrical and
# spherical-polar coordinates, based on the radial advection test of Mignone (2014)
# section 5.1.1. The weights depend on the radius of a cell face, so the errors must
# neither depend on the number of MeshBlocks nor lose accuracy if r_min > 0.

# Modules
import logging
import os
import numpy as np
import scripts.utils.athena as athena
import sys
sys.path.insert(0, '../../vis/python')
import athena_read                             # noqa
athena_read.check_nan_flag = True
logger = logging.getLogger('athena' + __name__[7:])  # set logger name based on module

coords = ['cylindrical', 'spherical_polar']
nblocks = [1, 8]
resolutions = [64, 128, 256]


# Prepare Athena++
def prepare(**kwargs):
    logger.debug('Running test ' + __name__)
    for coord_ in coords:
        athena.configure(
            nghost=3,  # required for PPM
            prob='mignone_advection',
            eos='isothermal',
            nscalars=1,
            coord=coord_,
            **kwargs)
        athena.make()
        os.system('mv bin/athena bin/athena_{}'.format(coord_))
        os.system('mv obj obj_{}'.format(coord_))


# Run Athena++
def run(**kwargs):
    for coord_ in coords:
        os.system('mv obj_{} obj'.format(coord_))
        os.system('mv bin/athena_{} bin/athena'.format(coord_))
        for nblock in nblocks:
            for nx1 in resolutions:
                arguments = ['time/ncycle_out=0',
                             'time/xorder=3',
                             'time/integrator=rk3',
                             'time/tlim=0.3',
                             'mesh/nx1={}'.format(nx1),
                             'mesh/x1min=1.0',
                             'mesh/x1max=3.0',
                             'mesh/ix1_bc=outflow',
                             'meshblock/nx1={}'.format(nx1//nblock),
                             'output1/dt=-1',
                             'output2/dt=-1',
                             'problem/a_width=8.0',
                             'problem/b_center=1.8',
                             'problem/compute_error=true']
                athena.run('hydro/athinput.mignone_radial', arguments,
                           lcov_test_suffix=coord_)
            os.system('mv bin/mignone_radial-errors.dat bin/errors_{}_{}.dat'.format(
                coord_, nblock))
        # Stretched high-resolution radial grid (dr/r < 1e-4) must not abort with a
        # singular weight matrix in the Reconstruction constructor
        arguments = ['time/ncycle_out=0',
                     'time/xorder=3',
                     'time/integrator=rk3',
                     'time/nlim=0',
                     'mesh/nx1=8192',
                     'mesh/x1min=1.0',
                     'mesh/x1max=1.4',
                     'mesh/x1rat=1.00031',
                     'mesh/ix1_bc=outflow',
                     'meshblock/nx1=8192',
                     'output1/dt=-1',
                     'output2/dt=-1',
                     'problem/compute_error=false']
        athena.run('hydro/athinput.mignone_radial', arguments,
                   lcov_test_suffix=coord_)
    return 'skip_lcov'


# Analyze outputs
def analyze():
    analyze_status = True
    for coord_ in coords:
        errs = [athena_read.error_dat('bin/errors_{}_{}.dat'.format(coord_, n))[:, 4]
                for n in nblocks]
        logger.info('%s: L1 errors with %s MeshBlocks: %s', coord_, nblocks, errs)
        if np.max(np.abs(errs[1]/errs[0] - 1.0)) > 1.0e-6:
            logger.warning('PPM errors depend on the number of MeshBlocks')
            analyze_status = False
        for err in errs:
            if np.log2(err[-2]/err[-1]) < 2.2:
                logger.warning('PPM converges too slowly')
                analyze_status = False
    return analyze_status
