# Regression test of a fixed external magnetic field applied by an operator-split step
#
# Problem generator external_field_split: a uniform gas with a Gaussian velocity
# perturbation in the field B0 of a fixed line current, which is held out of the evolved
# field b. After each step, the split step applies the induction term curl(v x B0) as an
# edge EMF and the force J x B0, the exact discrete adjoint of the induction term. In
# continuous time the two parts exchange energy between b and the gas and sum to zero, so
# the net energy change that the split step records (history output dE_split_face) is
# the time-splitting error. The run ends before the waves reach the boundaries.
#
# 1. The second-order (Strang) step keeps the net energy change below a small fraction of
#    the initial kinetic energy, and the first-order steps leave a much larger one.
# 2. When the time step is halved, the energy error falls at the order of the scheme.
# 3. The change of the total energy (tot-E) equals the energy recorded by the split step
#    (dE_split), to round-off, since nothing crosses the boundaries.
# 4. div(b) stays at round-off.
# 5. The first-order (induction_force) run on 16 MeshBlocks gives the same history as on
#    one MeshBlock: the split step uses the ghost zones consistently, and the ghost zones
#    are refreshed after it.

# Modules
import logging
from math import log
import numpy as np
import scripts.utils.athena as athena
import sys
sys.path.insert(0, '../../vis/python')
import athena_read                             # noqa
athena_read.check_nan_flag = True
logger = logging.getLogger('athena' + __name__[7:])  # set logger name based on module

_input = 'mhd/athinput.external_field_split'
_splits = ['induction_force', 'force_induction', 'strang']
_orders = {'induction_force': 1, 'force_induction': 1, 'strang': 2}
_cfl_numbers = [0.4, 0.2]

# tolerances, as fractions of the initial kinetic energy
_tol_strang = 2.0e-3      # largest |net energy change| of the Strang step
_min_ratio = 10.0         # first-order error over Strang error, at the largest CFL number
_min_rate = {1: 0.8, 2: 1.8}  # smallest convergence rate of the error with dt
_tol_book = 1.0e-6        # |change of tot-E - dE_split|
_tol_divb = 1.0e-12       # max |div b|*dx relative to max |b|

# 16 MeshBlocks (24 x 24 cells each) against one, and the history columns compared
_meshblock_nx = 24
_tol_blocks = 1.0e-11     # largest relative difference of a compared column
_block_columns = ['mass', '1-mom', '1-KE', '2-KE', 'tot-E', '1-ME', '2-ME', 'dE_split',
                  'dE_split_face', 'b_max']


# Prepare Athena++
def prepare(**kwargs):
    logger.debug('Running test ' + __name__)
    athena.configure('b', prob='external_field_split', coord='cartesian', flux='hlld',
                     **kwargs)
    athena.make()


# Run Athena++
def run(**kwargs):
    for split in _splits:
        for cfl in _cfl_numbers:
            arguments = ['job/problem_id=EFS_{}_{}'.format(split, cfl),
                         'problem/split=' + split,
                         'time/cfl_number=' + repr(cfl),
                         'output2/dt=-1']
            athena.run(_input, arguments)
    arguments = ['job/problem_id=EFS_induction_force_blocks',
                 'problem/split=induction_force',
                 'time/cfl_number=' + repr(_cfl_numbers[0]),
                 'output2/dt=-1',
                 'meshblock/nx1=' + repr(_meshblock_nx),
                 'meshblock/nx2=' + repr(_meshblock_nx)]
    athena.run(_input, arguments)


# Analyze outputs
def analyze():
    analyze_status = True
    errors = {}
    for split in _splits:
        for cfl in _cfl_numbers:
            data = athena_read.hst('bin/EFS_{}_{}.hst'.format(split, cfl))
            e0 = data['1-KE'][0] + data['2-KE'][0] + data['3-KE'][0]
            error = np.max(np.abs(data['dE_split_face']))/e0
            errors[(split, cfl)] = error
            book = np.max(np.abs(data['tot-E'] - data['tot-E'][0]
                                 - data['dE_split']))/e0
            divb = np.max(data['divb_max'])/np.max(data['b_max'])
            logger.info('{} CFL {}: net energy change {:.3e}, tot-E bookkeeping {:.2e}, '
                        'div(b) {:.2e} (relative)'.format(split, cfl, error, book, divb))
            if not book <= _tol_book:
                logger.warning('{} CFL {}: tot-E changed by {:.3e} more than the split '
                               'step recorded'.format(split, cfl, book))
                analyze_status = False
            if not divb <= _tol_divb:
                logger.warning('{} CFL {}: div(b) is {:.3e}, above round-off'.format(
                    split, cfl, divb))
                analyze_status = False

    cfl = _cfl_numbers[0]
    strang = errors[('strang', cfl)]
    if not strang <= _tol_strang:
        logger.warning('strang: net energy change {:.3e} above {:.1e}'.format(
            strang, _tol_strang))
        analyze_status = False
    for split in ['induction_force', 'force_induction']:
        ratio = errors[(split, cfl)]/strang
        logger.info('{} over strang at CFL {}: {:.1f}'.format(split, cfl, ratio))
        if not ratio >= _min_ratio:
            logger.warning('{}: the first-order error is only {:.1f} times the Strang '
                           'error'.format(split, ratio))
            analyze_status = False

    for split in _splits:
        rate = (log(errors[(split, _cfl_numbers[0])]/errors[(split, _cfl_numbers[1])])
                / log(_cfl_numbers[0]/_cfl_numbers[1]))
        order = _orders[split]
        logger.info('{}: convergence rate {:.2f} (minimum {})'.format(
            split, rate, _min_rate[order]))
        if not rate >= _min_rate[order]:
            logger.warning('{}: the energy error converges at the rate {:.2f}, slower '
                           'than {}'.format(split, rate, _min_rate[order]))
            analyze_status = False

    one = athena_read.hst('bin/EFS_induction_force_{}.hst'.format(_cfl_numbers[0]))
    many = athena_read.hst('bin/EFS_induction_force_blocks.hst')
    worst = 0.0
    for column in _block_columns:
        scale = max(np.max(np.abs(one[column])), np.max(np.abs(many[column])))
        worst = max(worst, np.max(np.abs(one[column] - many[column]))/scale)
    logger.info('induction_force on 16 MeshBlocks: largest relative difference to one '
                'MeshBlock {:.2e} (tolerance {:.1e})'.format(worst, _tol_blocks))
    if not worst <= _tol_blocks:
        logger.warning('induction_force: the history depends on the MeshBlock layout '
                       '({:.2e})'.format(worst))
        analyze_status = False
    return analyze_status
