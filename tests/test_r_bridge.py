"""The R package's back end (copykat_py.r_bridge)."""

import numpy as np

from copykat_py._types import DistanceMetric
from copykat_py.r_bridge import linkage_to_hclust
from copykat_py.rcompat.final_call import ward_d

# Seven cells, four bins; expected values printed by R 4.3:
#   h <- hclust(dist(t(m)), "ward.D"); dput(h$merge); dput(h$height); dput(h$order)
MAT = np.array(
    [
        [-0.96, 0.20, -1.22, -0.72, -0.95, -0.58, -0.48],
        [-0.29, 0.03, 1.27, 0.25, -0.65, -0.94, -0.74],
        [0.26, 0.09, -0.74, 0.15, 1.22, -0.20, 1.16],
        [-1.15, 1.12, -1.13, -0.31, 0.20, -1.67, 1.01],
    ]
)
R_MERGE = np.array([[-5, -7], [-1, -6], [-4, 2], [-2, 1], [-3, 3], [4, 5]])
R_HEIGHT = np.array(
    [0.942708862799115, 1.02415819090607, 1.57790144741915, 1.99529507150047, 2.32712371184241, 4.79002551016577]
)
R_ORDER = np.array([2, 5, 7, 3, 4, 1, 6])


def test_linkage_to_hclust_matches_r() -> None:
    merge, height, order = linkage_to_hclust(ward_d(MAT, DistanceMetric.EUCLIDEAN))
    np.testing.assert_array_equal(merge, R_MERGE)
    np.testing.assert_allclose(height, R_HEIGHT, rtol=1e-12)
    np.testing.assert_array_equal(order, R_ORDER)
