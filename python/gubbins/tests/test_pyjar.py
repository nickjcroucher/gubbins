#! /usr/bin/env python3
# encoding: utf-8

"""
Tests the substitution model used for joint ancestral reconstruction.
"""

import unittest
import numpy
from gubbins.pyjar import create_rate_matrix

# Rates are ordered ac, ag, at, cg, ct, gt
RATE_PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


class TestRateMatrix(unittest.TestCase):

    frequencies = [0.1, 0.2, 0.3, 0.4]
    rates = [1.0, 4.0, 0.5, 0.75, 3.5, 1.0]

    def test_rate_matrix_rows_sum_to_zero(self):
        rate_matrix = create_rate_matrix(self.frequencies, self.rates)
        assert numpy.allclose(rate_matrix.sum(axis=1), 0.0)

    def test_rate_matrix_off_diagonal_entries(self):
        rate_matrix = create_rate_matrix(self.frequencies, self.rates)
        for (first, second), rate in zip(RATE_PAIRS, self.rates):
            assert numpy.isclose(rate_matrix[first][second], rate * self.frequencies[second])
            assert numpy.isclose(rate_matrix[second][first], rate * self.frequencies[first])

    def test_rate_matrix_is_reversible(self):
        rate_matrix = create_rate_matrix(self.frequencies, self.rates)
        for first in range(4):
            for second in range(4):
                assert numpy.isclose(self.frequencies[first] * rate_matrix[first][second],
                                     self.frequencies[second] * rate_matrix[second][first])

    def test_base_frequencies_are_stationary(self):
        rate_matrix = create_rate_matrix(self.frequencies, self.rates)
        assert numpy.allclose(numpy.array(self.frequencies) @ rate_matrix, 0.0)


if __name__ == "__main__":
    unittest.main(buffer=True)
