#!/usr/bin/env python3
"""Unit tests for label-independent tcrdist graph features (no tcrdist install needed)."""
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
import tcrdist_features as tf  # noqa: E402


class TestConnectedComponents(unittest.TestCase):
    def test_component_sizes_with_chain_and_isolate(self):
        # 0--1--2 are connected transitively; 3 is isolated.
        d = np.array([
            [0, 50, 150, 300],
            [50, 0, 70, 300],
            [150, 70, 0, 300],
            [300, 300, 300, 0],
        ], dtype=float)
        np.testing.assert_array_equal(
            tf.connected_component_sizes(d, 120), [3, 3, 3, 1]
        )

    def test_diagonal_does_not_create_edges(self):
        d = np.array([[0.0, 200.0], [200.0, 0.0]])
        np.testing.assert_array_equal(
            tf.connected_component_sizes(d, 120), [1, 1]
        )


if __name__ == "__main__":
    unittest.main()
