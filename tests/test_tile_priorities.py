"""Stripe boundary, survey-year, and overlap checks for tile priorities."""

import unittest

import numpy as np
from astropy.table import Table

from update_tile_priorities import priority_values


def stripes(rows):
    return Table(rows=rows, names=['STRIPE', 'DEC_CENTER', 'RA_MIN', 'RA_MAX',
                                  'DEC_MIN', 'DEC_MAX', 'YEAR'])


class PriorityTests(unittest.TestCase):
    def test_years_and_all_ibis_rows(self):
        s = stripes([(f'NGC-{y}', y*10., 120., 250., y*10.-1.5, y*10.+1.5,
                      f'Y{y}') for y in range(1, 6)])
        t = Table({'RA': [180.] * 7, 'DEC': [10., 20., 30., 40., 50., 60., 10.],
                   'IN_IBIS': [1, 1, 1, 1, 1, 1, 0],
                   'IN_HSC': [1, 1, 0, 0, 0, 0, 0],
                   'DONE': [1, 0, 1, 0, 0, 0, 0],
                   'PROGRAM': ['NAOC', '', 'LBNL', 'NAOC', '', '', ''],
                   'PRIORITY': [1.] * 6 + [3.]})
        np.testing.assert_array_equal(priority_values(t, s), [10, 9, 8, 7, 6, 6, 3])

    def test_declination_padding_and_ra_boundaries(self):
        s = stripes([('NGC-7', -3.52, 129.81, 225.58, -5.375, -1.625, 'Y1')])
        t = Table({'RA': [180., 180., 180., 180., 129.81, 225.58, 129.809, 225.581],
                   'DEC': [-5.62, -1.42, -5.621, -1.419, -3.52, -3.52, -3.52, -3.52],
                   'IN_IBIS': [1] * 8})
        # tiles just outside the bounds are footprint-edge tiles: nearest stripe
        np.testing.assert_array_equal(priority_values(t, s), [10] * 8)

    def test_highest_overlap_wins_independent_of_row_order(self):
        s = stripes([('NGC-1', 0., 100., 200., -1.5, 1.5, 'Y1'),
                     ('NGC-2', 2.8, 100., 200., 1.3, 4.3, 'Y2'),
                     ('NGC-3', 0., 100., 200., -1.5, 1.5, 'Y5')])
        t = Table({'RA': [150., 150.], 'DEC': [1.4, 3.], 'IN_IBIS': [1, 1]})
        np.testing.assert_array_equal(priority_values(t, s), [10, 9])
        np.testing.assert_array_equal(priority_values(t, s[::-1]), [10, 9])

    def test_sgc_wraparound(self):
        s = stripes([('SGC-7', -13.51, 306.53, 56.64, -15.375, -11.625, 'Y1')])
        t = Table({'RA': [0., 360., 359., 306.53, 56.64, 306.529, 56.641, 180.],
                   'DEC': [-13.51]*8, 'IN_IBIS': [1]*8})
        # RA 180 is in the NGC, where this table has no stripe: fallback 1
        np.testing.assert_array_equal(priority_values(t, s), [10, 10, 10, 10, 10, 10, 10, 1])

    def test_padding_applies_to_later_years_by_default(self):
        s = stripes([('NGC-2', 0., 100., 200., -1.5, 1.5, 'Y2')])
        t = Table({'RA': [150.], 'DEC': [2.1], 'IN_IBIS': [1]})
        np.testing.assert_array_equal(priority_values(t, s), [9])
        # without the padding the tile is outside the stripe, and takes the nearest stripe
        np.testing.assert_array_equal(priority_values(t, s, pad_all=False), [9])

    def test_edge_tiles_take_the_nearest_stripe_in_their_cap(self):
        s = stripes([('NGC-8', -6.32, 131.56, 222.41, -8.125, -4.625, 'Y1'),
                     ('NGC-9', -9.12, 133.43, 218.59, -10.875, -7.375, 'Y5'),
                     ('SGC-9', -19.11, 304.10, 59.06, -20.875, -17.375, 'Y4')])
        t = Table({'RA': [132.5, 180., 225., 0.], 'DEC': [-9.2, -11.4, -6., -21.4], 'IN_IBIS': [1] * 4})
        np.testing.assert_array_equal(priority_values(t, s), [6, 6, 10, 7])

    def test_edge_tiles_ignore_stripes_without_cfht_decam_imaging(self):
        s = stripes([('SGC-1', 3.29, 330.2, 39.7, 1.625, 5.125, 'Y4'),
                     ('SGC-2', 0.49, 313.82, 47.15, -1.375, 2.375, 'Y3')])
        s['POLU_IBIS'] = [0, 1]
        # an SGC-2 edge tile beyond the end of SGC-1: nearer SGC-1 in DEC, but SGC-1 has no CFHT/DECam imaging
        t = Table({'RA': [320.], 'DEC': [2.8], 'IN_IBIS': [1]})
        np.testing.assert_array_equal(priority_values(t, s), [8])

    def test_recomputing_is_idempotent(self):
        s = stripes([('NGC-1', 0., 100., 200., -1.5, 1.5, 'Y1')])
        t = Table({'RA': [150., 150.], 'DEC': [0., 10.], 'IN_IBIS': [1, 1]})
        t['PRIORITY'] = priority_values(t, s)
        np.testing.assert_array_equal(priority_values(t, s), t['PRIORITY'])


if __name__ == '__main__':
    unittest.main()
