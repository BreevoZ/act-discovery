# Verifying the ACT exclusion geometry

[Results](exclusion.md) · [Initial question](../research/exclusion_geometry_plan.md) · [Disk model](../research/exclusion_disk_plan.md) · [Radius witnesses](../research/exclusion_radius_plan.md) · [Minimum cover](../research/exclusion_minimum_plan.md) · [Free scales](../research/exclusion_scale_plan.md)

## Scope and prior work

The [ACT DR6.02 NILC products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) distinguish source subtraction and inpainting. [Coulton et al.](https://iris.uniroma1.it/bitstream/11573/1720276/1/Coulton_Atacama-cosmology-telescope_2024.pdf) give the mapmaking context. The [ACT and DESI study](https://arxiv.org/html/2502.08850v2) motivates the nominal size classes. The 0.99 scale and the examples constraining it were found on these data. All results about representation are deterministic and conditional on the grid, spherical geometry, open boundaries, specified classes and uniform scale within each mask.

Erosion, reconstruction from contained shapes and coding of binary images are established ideas. See [Maragos and Schafer](https://robotics.ntua.gr/wp-content/uploads/sites/2/MaragosSchafer_MSkelRepresCodBinImag_ieeetASSP1986.pdf) and [Kresch and Malah](https://malah.net.technion.ac.il/files/2017/08/Kresch_Skeleton_IEEE_ImagE_Processing98-1.pdf). Minimum set cover and its packing lower bound are standard. Our contribution here is a reversible model of the actual ACT images, its unusually tight scale constraints, and explicit matched lower and upper certificates on the full native sky grid. The literature search did not establish priority. This procedure assumes no generating catalog, code history or uniqueness of astrophysical positions.

## Native geometry and private pixels

The [input manifest](../data/sources.json) and [hashes](../data/checksums.json) identify sources4, inpaint4 and mask4. Read unsigned raw pixels with FITS scaling disabled. For S and I the two bytes 128 and 129 mean clear and failed respectively, with BZERO = −128 and BSCALE = 1. F is the separate footprint thresholded above 0.99. The three arrays are 10,320 × 43,200. With zero-based row y and column x,

    RA = (21600 − x) / 120 degrees, wrapped
    Dec = (y − 7560) / 120 degrees.

Their CRPIX2 is 7561. The DR6.02 Compton-y, tSZ-deprojected temperature and triple-deprojection images have CRPIX2 = 7560.5. Never apply a row number from these science images directly to a mask without handling the 15 arcsec displacement. Here the full native exclusions are inverted before any footprint selection. The top and bottom rows are clear. For the area of each failed pixel use 2 sin(s/2) s cos(Dec) steradians for angular step s = π/21600.

[The inversion](../src/actx/exclusion_grid.py) labels eight-connected components and joins edge and corner neighbors across the longitude seam. Eight label merges matter for S. A cap cannot cross disconnected components. Its occupied rows are contiguous, each row contains the central meridian and its horizontal span is contiguous on the periodic grid. An exact explanation must place its centers on failed pixels. On each center row and allowed radius, solve the haversine inequality by row for integer longitude spans. Periodic prefix sums test each entire span for containment. Keep the sparse disk to pixel incidence and count the number of legal disks at each pixel. A zero excludes an exact solution and a one forces that disk. [Signed summaries](../src/actx/exclusion_extract.py) store the sites and component counts. [Depth counts](../results/exclusion_depth.csv) and [box tests](../results/exclusion_radius.csv) are retained.

[Independent geometry](../src/actx/exclusion_certificate.py) uses tangent components and atan2 of the sine and cosine of the great-circle separation. It checks the selected pixels against the original image, constructs an example private pixel per required site and extends the list by greedy covering and reverse removal. [The site table](../results/exclusion_sites.csv) has one row per candidate. Use private > 0 for required sites. The selected flag describes this **first greedy** list, with a witness for each selected site. A value of −1 means that there is no witness in this list. The extra sites and their witnesses apply only to this chosen cover. Witness IDs are zero-based flat indices. Inside refers to the site in F and other refers to the site failing the other mask. Components and site IDs restart in I.

## Proving the minimum

The [first construction](../results/exclusion_certificate.csv) gives 63,234 S disks with a lower bound of 63,223 and exactly 1,792 for I. The gaps are confined to [six S components](../results/exclusion_search.csv). After removing pixels covered by required disks, minimize the number of additional columns in a Boolean incidence matrix that cover its remaining rows. [The solver](../src/actx/exclusion_cover.py) uses dominance, splitting into independent subproblems, disjoint row supports and branching. All components closed within five search nodes each. [The minimum reconstruction](../src/actx/exclusion_minimum.py) has 63,227 S disks and 1,778 small plus 14 large I disks. [Summary](../results/exclusion_minimum.csv)

A separate [packing construction](../src/actx/exclusion_proof.py) first marks one private pixel of every forced disk. Add marks on the residual rows using disjoint supports, with a dual linear program for the six difficult systems. Rounding is only a proposal. Verify using integer membership that no center covers two markers. The linear program has no role in the final check. In fact the [NumPy verifier](../src/actx/exclusion_verify.py) reads neither the candidate table nor the output of the cover solver beyond the center codes.

1. Decode and compare the whole image including all clear pixels. In each mask check distinct failed markers, one per disk, with an explicit pairing.
2. Construct a half-width table by enumerating three-dimensional chords. Distances are symmetric so each marked pixel can vote for every possible center within radius. Do this independently for each radius class using **all** markers of the mask.
3. Visit every failed center with at least two votes. Reject any disk containing a clear pixel, testing row ends first and every remaining pixel of every surviving disk. Of 265,743 possible S collisions, 667 pass the endpoint check and none survive. No I collision passes the endpoint check. See [counts](../results/exclusion_verify.csv).
4. Thus at least one disk per marker is needed. The supplied cover attains equality. This proves cardinality even if several different covers attain it. It says nothing about minimum bit length.

## Extending the count to any positive scale

A [first local argument](../src/actx/exclusion_radius.py) exploits the fixed height of a nominal n-pixel-radius disk when (n−1)/n < f ≤ 1. Any cover of a component of height 2n−1 must use that same central row when only that class can fit. The first missing pixel bounds the scale above. As soon as a row at the current lower bound reaches both edges, moving horizontally would include a good pixel. Then all sites must be in the center column and the farthest edge raises the lower bound. Two iterations suffice in S and in the smaller I class. Larger I shapes could include small disks. [Iterations](../results/exclusion_bound.csv) and [coverage over scale](../results/exclusion_range.csv)

[The general calculation](../src/actx/exclusion_scale.py) uses four complete S and seven complete I components. Write d for distance in grid spacings. Given a failed pixel p, a possible center q with nominal radius n, and any clear neighbor b of the component, a required condition to cover p without touching b is

    d(q,p) / n < f ≤ d(q,b) / n.

For each q use its nearest clear pixel among the exterior neighbors. This subset is sufficient for exclusion. At a proposed left edge L, conservatively retain all sites whose upper bound exceeds L, including sites within 10⁻⁹ below L. For S just beyond 1/6 use the exact meridian constraint of one row. The smallest d(q,p)/n among retained sites gives the right edge R of an excluded interval (L,R]. Choose the pixel extending this interval farthest and restart just below the right edge. The [overlapping chain](../results/exclusion_chain.csv) has 12 S and 34 I links. It starts at 1/6 or 0.1 respectively. A second evaluation checks every distance inequality by atan2, including the row symmetries of limiting ties. The maximum of the exterior bounds in one component independently excludes all scales above the upper endpoint.

At f ≤ 1/6 an S disk covers at most five pixels on the native grid. At f ≤ 0.1 the larger I radius is at most two spacings, allowing at most 23 pixels. Dividing the full failed area in pixels by these maxima and rounding up suffices to exclude the small-scale branch from the count minimum.

On the near-nominal branch check the inside row endpoints of disks centered on **every latitude**, even where there are no legal sites. All endpoints still lie inside for f above the open lower bound. Thus decreasing f from 0.99 cannot introduce a new candidate. For increasing f, check the first outside pixel on every row of every legal disk. None enters at or below the allowed upper bound, and an illegal disk can only grow. Within I there are 11 and 62 potential row-span changes on the entire grid for the two sizes, all at centers absent from the legal set. Endpoint comparisons within 10⁻¹¹ require identical angular expressions up to reflection and exchange of the latitudes, with the same radius class. The numeric bounds are rounded for display. Recompute the tests from pixels to handle endpoint conventions. The result uses checked floating-point geometry with discrete tie checks. The counting proof itself uses integer sets.

## Injections and reproduction

[The injections](../src/actx/exclusion_injection.py) use seed 760143 for S and 760144 for I. On a narrow periodic strip with the native latitudes, populate separated fields on a regular lattice. Draw a uniform displacement within one pixel. Place neighbors at random bearings using local tangent spacings. Compare rounding to the nearest site, retaining continuous positions, using open nominal sizes on rounded sites and clipping at the field's central latitude. A separate renderer uses tangent components and atan2. No image is written. Infer every field at 0.99. Only report required centers in fields admitting an exact cover, comparing with the distinct rounded input sites. The injected rate of blending has no population interpretation.

Use the project Conda environment and [two-reader safeguards](../research/storage.md). From a clean project shell with both readers running, reproduce the eight named stages using the available signed summaries or create those summaries from the three archived masks.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  exclusion_extract exclusion_radius exclusion_certificate exclusion_minimum \
  exclusion_proof exclusion_injection exclusion_scale exclusion_figures
```

[The decoder](../src/actx/exclusion_decode.py) requires only NumPy. The sorted unsigned little-endian codes are class × 445824000 + y × 43200 + x with classes 0, 1, 2 for S 3′, I 6′, I 10′. The proof file lists one flat marker index per code. Passing S or I to decode yields a full boolean array (true for a failed pixel). To verify in the protected environment, use the following independent check. It reads the original FITS files but needs no derived table or scientific optimizer.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 32 -- python -B -c '
from astropy.io import fits
from actx.fetch import raw
from actx.exclusion_verify import check
for name,key in [("S","sources4"),("I","inpaint4")]:
    with fits.open(raw(key),do_not_scale_image_data=True,memmap=True) as f:
        print(check(name, f[0].data==129))
'
```

[The center file](../results/exclusion_centers.npy) omits metadata, headers and the footprint. The original two FITS files together are 891,653,760 bytes. A separate [packing file](../results/exclusion_proof.npy) is useful for verification only. The project keeps all originals.
