# Exercise the linear-wave error analyzer with synthetic solver output.

import io
import logging
import os
from unittest import mock

import numpy as np

import scripts.utils.athena as athena  # noqa: F401 (used by run_tests.py)
from . import mhd_linwave

logger = logging.getLogger('athena' + __name__[7:])


def prepare(**kwargs):
    os.makedirs('bin', exist_ok=True)


def run(**kwargs):
    return 'skip_lcov'


def analyze():
    fluxes = ['hlld', 'roe']
    # Ten runs per flux, with 22 columns for adiabatic MHD wave errors.
    # Converging RMS errors and equal L/R errors pass the other checks.
    data = np.zeros((len(fluxes), 10, 22))
    data[:, :8:2, 4] = 1e-8
    data[:, 1:8:2, 4] = 1e-9
    data[:, 8:, 4] = 1e-9
    data[:, 3, 6] = 1e-10  # M1_L1
    data[:, 3, 15] = 7e-10  # M1_max
    data[:, :, 13] = 7.0  # Largest-Max/L1

    status = True
    # Check a passing control and both sides of the Alfvén threshold, then
    # exercise the slow-wave warning. Test each flux independently.
    cases = [('control', 0, 3, 15, 7e-10, True, ''),
             ('boundary', 0, 3, 15, 8e-10, True, '')]
    for i, flux in enumerate(fluxes):
        cases.extend([
            ('Alfven', i, 3, 15, 9e-10, False,
             'With flux "{}": maximum relative error in L-going Alfven wave '
             'too large 9'.format(flux)),
            ('slow', i, 5, 13, 9.0, False,
             'With flux "{}": maximum relative error in L-going slow wave '
             'too large 9'.format(flux)),
        ])

    for name, i, row, col, value, expected, warning in cases:
        fixture = data.copy()
        fixture[i, row, col] = value
        np.savetxt('bin/linearwave-errors.dat', fixture.reshape(-1, 22))
        stream = io.StringIO()
        capture = logging.Logger('linwave-fixture')
        capture.addHandler(logging.StreamHandler(stream))
        with mock.patch.object(mhd_linwave, '_fluxes', fluxes), \
                mock.patch.object(mhd_linwave, 'logger', capture):
            result = mhd_linwave.analyze()
        if result != expected or stream.getvalue().strip() != warning:
            logger.warning('%s (%s): expected %s, %r; got %s, %r',
                           name, fluxes[i], expected, warning,
                           result, stream.getvalue().strip())
            status = False

    return status
