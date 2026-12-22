"""split_blocks must keep every cell and leave neighbouring blocks sharing a face."""

import numpy as np
import pytest

from plot3d import Block, Direction, split_blocks


def make_block(ni, nj, nk):
    i, j, k = np.meshgrid(np.arange(ni), np.arange(nj), np.arange(nk), indexing="ij")
    return Block(i.astype(float), j.astype(float), k.astype(float))


@pytest.mark.parametrize("pick_direction", [False, True])
@pytest.mark.parametrize("axis, direction", [(0, Direction.i), (1, Direction.j), (2, Direction.k)])
def test_split_keeps_cells_and_shared_faces(axis, direction, pick_direction):
    shape = [5, 5, 5]
    shape[axis] = 21
    block = make_block(*shape)

    # With direction=None the longest index is used, which is the same axis here.
    parts = split_blocks([block], 200, direction=None if pick_direction else direction)

    assert len(parts) > 1
    cells = sum((p.IMAX - 1) * (p.JMAX - 1) * (p.KMAX - 1) for p in parts)
    assert cells == (block.IMAX - 1) * (block.JMAX - 1) * (block.KMAX - 1)

    for left, right in zip(parts, parts[1:]):
        for name in ("X", "Y", "Z"):
            last = np.take(getattr(left, name), -1, axis=axis)
            first = np.take(getattr(right, name), 0, axis=axis)
            np.testing.assert_array_equal(last, first)
