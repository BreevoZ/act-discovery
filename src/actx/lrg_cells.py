"""Export the additive sky sums behind the primary LRG table, without object rows."""
import numpy as np

from . import lrg_parent_sums as parent


def records(levels, data):
    """Join the two depth groups only after normalizing C within each stratum."""
    samples = ("full", "core", "ends")
    modes = ("unit", "local_c", "catalogue", "pair12", "high_c")
    if parent.FIELDS[0] != "y4" or parent.SAMPLES[:3] != list(samples):
        raise ValueError("Unexpected fields or sample order")
    ids, slot = np.unique(levels // 2, return_inverse=True)
    values = data[:, :, :, :3, :, :2].take([parent.MODES.index(x) for x in modes], axis=4)
    sums = np.zeros((len(ids),) + values.shape[1:])
    np.add.at(sums, slot, values)
    if not np.isfinite(sums).all():
        raise ValueError("Non-finite sky sum")
    counts = sums[..., 0, 0]
    np.testing.assert_allclose(sums[..., 1, 0], counts, rtol=1.e-11, atol=1.e-7)
    np.testing.assert_allclose(sums[..., 3, 0], 0., atol=1.e-7)
    if np.any(np.count_nonzero(counts[:, :, :, 0].sum(axis=1), axis=1) != 1):
        raise ValueError("Expected one cap per occupied cell on this footprint")
    for i, cell in enumerate(ids):
        cap = int(counts[i, :, :, 0].sum(axis=0).argmax())
        if np.any(sums[i, :, 1-cap]):
            raise ValueError("Unrepresented cap")
        for j, sample in enumerate(samples):
            for k, pop in enumerate(("LRG", "random")):
                unit, local, catalogue, pair, high = sums[i, k, cap, j]
                if not (0 <= high[0] <= unit[0] and high[0].is_integer() and unit[0].is_integer()):
                    raise ValueError("Invalid class counts")
                # File aperture inputs are in 1e-6. This export uses paper units throughout.
                yield dict(cell=int(cell), cap=("NGC", "SGC")[cap], sample=sample,
                           population=pop, n=int(unit[0]), high=int(high[0]),
                           equal_sum=1000*unit[1], local_sum=1000*local[1],
                           catalogue_weight=catalogue[0], catalogue_sum=1000*catalogue[1],
                           pair12_sum=1000*pair[1])


def run():
    """Require the four signed Z143 summaries. Do not rebuild missing inputs."""
    rows = list(records(*parent.merge([parent.fetch(tag) for tag in parent.TAGS])))
    if len(rows) != 246*3*2:
        raise ValueError("Incomplete Z143 footprint")
    parent.write("cells", rows)
    print("Sky sums for", len(rows)//6, "cells and", len(rows), "rows")


if __name__ == "__main__":
    run()
