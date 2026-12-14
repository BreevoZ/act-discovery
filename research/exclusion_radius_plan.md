# Z44c · Bound the digital radii and certify an explicit reconstruction

**14 December 2026, after 6da68ff.** The [0.99-scale model](exclusion_disk_plan.md) fills every failed pixel. Each mask admits several components in which all forced disks together leave pixels uncovered. This is a representation of the released binary image. The radius and locations need a second check with independent geometry, and we need to understand whether another radius and a different number of disks could fit.

### A scale test robust to multiple centers

Assume an open spherical disk centered on each native site with nominal radius n pixel spacings. Let the radius be f × n. Consider f above (n−1)/n and no larger than 1. A disk necessarily covers 2n−1 rows. Any larger radius covers too many rows for an isolated component of that height. For the smaller inpainting size the other allowed class is too tall. Much smaller radii can introduce qualitatively different explanations, even one center per pixel, and are outside the identification question.

Consider a component already verified to be a single symmetric-in-longitude disk at f = .99. In any other exact explanation in that range every contributing disk must have the same central row. Moving a center away from the middle column reduces its available width on one side. The first missing pixel in each row and the two outer rows give upper bounds on f even for many centers. For a lower bound, start from (n−1)/n. If the edge on at least one row is already included at all larger radii, shifting the center in either direction is impossible. A centered disk must then include the most distant edge on every row. Use the strongest lower bound and iterate. Report the restricting components, and check whether the same global representation remains exact across the resulting interval. Measure bounds separately for the 3′ and 6′ classes, and for a common scale across the full problem. Treat the 10′ class with care because small disks can contribute there.

### Witnesses

Compute every candidate footprint again with three-dimensional spherical trigonometry. Verify every mandatory site by providing a pixel which only it can cover. Extend this set to a cover by greedy additions and reverse deletion on the remaining components. Check irredundancy of the final cover by constructing a private pixel in that cover for each selected site. This gives an upper bound on the minimum size. Supply an independent lower bound from disjoint sets of candidates covering the remaining pixels. Make no claim of global minimality where bounds differ. Confirm round-trip identity including the good pixels, validity of alternative covers and robustness to coordinate seam handling.

Check sensitivity to close centers, hidden sites and source rounding with synthetic data. Preserve exact behavior for the assumed generating model and any failure under different conventions. Use only [guarded local inputs](storage.md).
