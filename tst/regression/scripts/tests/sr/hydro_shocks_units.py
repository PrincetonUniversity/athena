# Regression test of the relativistic variable inversion: ideal hydrodynamics is invariant
# if density and pressure are multiplied by the same factor, so the solution of a shock
# tube must scale with them.

# Modules
import logging
import numpy as np
import sys
import scripts.utils.athena as athena
sys.path.insert(0, '../../vis/python')
import athena_read                             # noqa
athena_read.check_nan_flag = True
logger = logging.getLogger('athena' + __name__[7:])  # set logger name based on module

scales = [1.0, 1.0e-10, 1.0e4, 1.0e8]


# Prepare Athena++
def prepare(**kwargs):
    logger.debug('Running test ' + __name__)
    athena.configure('s',
                     prob='gr_shock_tube',
                     coord='cartesian',
                     flux='hllc', **kwargs)
    athena.make()


# Run Athena++
def run(**kwargs):
    for n, scale in enumerate(scales):
        arguments = ['job/problem_id=sr_units{}'.format(n),
                     'output1/file_type=tab',
                     'output1/variable=prim',
                     'time/ncycle_out=0',
                     'problem/dl={}'.format(scale),
                     'problem/dr={}'.format(scale),
                     'problem/pl={}'.format(scale),
                     'problem/pr={}'.format(10.0*scale)]
        athena.run('hydro_sr/athinput.mb_1', arguments)


# Analyze outputs
def analyze():
    analyze_status = True
    data = [athena_read.tab('bin/sr_units{}.block0.out1.00001.tab'.format(n))
            for n in range(len(scales))]
    for scale, dat in zip(scales[1:], data[1:]):
        for var in ('rho', 'press'):
            err = np.max(np.abs(dat[var]/scale/data[0][var] - 1.0))
            logger.info('scale=%g: max. relative difference of %s: %g', scale, var, err)
            if err > 1.0e-8:
                logger.warning('Solution depends on the units of density and pressure')
                analyze_status = False
    return analyze_status
