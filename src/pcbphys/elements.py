"""P1 triangle primitives shared by planar sheets and unrolled via walls."""

import numpy as np

from .core import current
from .mesh import LayerMesh, MeshBudgetExceeded


def _gradient(coords: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    d1 = coords[:, 1] - coords[:, 0]
    d2 = coords[:, 2] - coords[:, 0]
    twice_area = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    if not np.all(twice_area > 0):
        raise ValueError("Nonpositive element area")
    grad = np.empty_like(coords)
    grad[:, 1, 0], grad[:, 1, 1] = d2[:, 1], -d2[:, 0]
    grad[:, 2, 0], grad[:, 2, 1] = -d1[:, 1], d1[:, 0]
    grad[:, 0] = -grad[:, 1] - grad[:, 2]
    grad /= twice_area[:, None, None]
    return 0.5 * twice_area, grad


def _midpoints(mesh: LayerMesh, limit: int) -> tuple[np.ndarray, np.ndarray]:
    tri = mesh.triangles
    n = len(mesh.xy_mm)
    ends = tri[:, [1, 2, 0]]
    codes = np.minimum(tri, ends) * np.int64(n) + np.maximum(tri, ends)
    edges, inverse = np.unique(codes.ravel(), return_inverse=True)
    if n + len(edges) > limit:
        raise MeshBudgetExceeded(
            "Refined mesh exceeds max_nodes. Adjust the starting mesh or node budget"
        )
    midpoints = (mesh.xy_mm[edges // n] + mesh.xy_mm[edges % n]) * 0.5
    a, b, c = tri.T
    ab, bc, ca = (inverse.reshape(tri.shape) + n).T
    children = np.column_stack([a, ab, ca, ab, b, bc, ca, bc, c, ab, bc, ca]).reshape(-1, 3)
    return np.vstack([mesh.xy_mm, midpoints]), children


def _subdivide(mesh: LayerMesh, limit: int) -> LayerMesh:
    """Split every parent into four similar elements, with shared edge midpoints.

    Remeshing with a smaller maximum edge alone can leave a thin bottleneck
    entirely unchanged. A nested space also makes energy monotonicity testable.
    """
    core = current()
    refine = _midpoints if core is None else core.dc.refine
    xy, children = refine(mesh, limit)
    regions = {
        name: (indices[:, None] * 4 + np.arange(4)).ravel()
        for name, indices in mesh.region_triangles.items()
    }
    return LayerMesh(xy, children, np.repeat(mesh.triangle_nets, 4), regions, len(xy))
