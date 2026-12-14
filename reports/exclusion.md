# Reading the positions of exclusions from ACT masks

14 December 2026 · Z44 · [Method and verification](exclusion_method.md) · [Research log](../research/log.md)

**Two lists of native grid positions reproduce every pixel of the ACT DR6.02 subtraction and inpainting masks. The smallest lists contain 63,227 and 1,792 entries under the disk model below.** The same minima hold even when we let each mask choose a scale anywhere on the positive real line. The data and a compact certificate let another reader verify the counts without using a numerical optimizer.

This is a measurement of the geometry of a public data product. It has a direct application to selection effects. In [an earlier test](mask_translation.md), losing a galaxy environment from an ACT stack depended on which holes lay near it. One can now ask separately whether there was an exclusion centered on the galaxy. There is no flux, frequency, activity class or redshift in these two binary images. Several nearby digital positions may trace one object, and one position can conceal several objects.

## What fits the images?

Use [the released masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) on their own grid. The [ACT and DESI analysis](https://arxiv.org/html/2502.08850v2) describes nominal 3′ subtraction regions and 6′ and 10′ inpainting regions. Use full spherical disks with centers on mask pixels. A pixel fails if the distance of its center from at least one disk center is strictly smaller than that disk's radius. Multiply the nominal radii by a positive factor, keeping the 6 to 10 ratio within the inpainting mask. Retain complete disks and wrap in longitude.

The exploratory search suggested a factor of 0.99. The fitted radii **2.97′, 5.94′ and 9.90′** explain all 891,648,000 binary values. We did not infer the mapmaking software or the reason for that scale. Taking the quoted nominal sizes literally works poorly. Of 36,854 subtraction components of height 11 and odd width, the central disk matches 15,787 at 3′ and 36,678 at 2.97′. The analogous counts for 23-row inpainting components are 14 and 1,737 out of 1,738. These shape diagnostics alone would leave room for multiple disks. The full check allows every such combination.

|Measured on the full native grid|Subtraction S|Inpainting I|
|---|---:|---:|
|Failed pixels|6,613,878|905,885|
|Failed area in deg²|399.159|55.173|
|Connected components|48,444|1,770|
|Legal centers including radius class|71,844|5,070|
|Centers required at the fitted scale|63,103|1,791|
|Components covered by their required centers|48,372|1,769|
|Of these, covered by a single required disk|36,678|1,750|
|Other components with an exact solution|72|1|
|Extra centers needed in one minimum cover|124|1|
|Required centers within the high-weight footprint|46,294|1,352|

A legal disk fits entirely in the failed set for its mask. A pixel that only one legal disk can reach forces that disk to occur in every exact solution at this scale. When these required disks cover the whole component they are its unique irredundant explanation. More redundant centers could still lie inside. The unaccounted pixels in the other 73 components admit several possible disks. The minimum cover need not be unique.

![Three subtraction regions and a proof of the disk counts](../figures/exclusion_pixels.png)

In each panel the outlines show one minimum cover. Dark teal marks pixels reached by only one candidate. Pale green indicates several candidates. In the middle panel the central site is redundant. On the right there are two possible places to add a fourth disk to cover the pixel outlined in gold. The red diamonds give the matching lower bound. **No legal disk fits over two red diamonds in the same mask.** This test works even in the complicated blends. The horizontal axis converts column offsets to arcminutes at the central declination. The calculation uses exact spherical distances.

The two masks overlap on 263,246 pixels. Of 1,352 required I centers on footprint pixels above 0.99, 1,346 lie in S exclusions. Of the 14 large I disks in the minimum solution, none has its center on that footprint. Treating S and I as independent source lists or adding their counts to estimate source density would be misleading. See the [full mask accounting](../results/exclusion_mask.csv), [component strata](../results/exclusion_components.csv) and [individual centers](../results/exclusion_sites.csv).

## What if the radius is unknown?

The count proof first holds the size fixed. We then use individual pixels of actual ACT components to rule out **continuous ranges** of sizes. For any candidate disk center, one nearby good pixel limits how large its disk can be. To include a particular failed pixel the same disk must also be large enough to reach it. A failed pixel for which these requirements conflict at every possible center rules out that scale. Overlapping rejection intervals from just four S and seven I components suffice.

|Mask|Small alternative branch bounded above by|Minimum disks needed there, at least|Scale interval giving the global minimum, rounded|
|---|---:|---:|---|
|S|1/6|1,322,776|(0.989999612315, 0.990001005546]|
|I|0.10|39,387|(0.989999871036, 0.990003671078]|

The small-branch numbers are conservative bounds. Tiny disks can explain the masks one pixel at a time. We make no claim that every small scale works. For each mask all scales inside the near-nominal interval give the **same legal sites and pixel memberships**. If both masks share a scale the intersection is approximately (0.989999871036, 0.990001005546]. These are geometric bounds from a lattice, with exact limits defined by pairs of pixels. They give no statistical errors on astrophysical sizes. [The rejection chain](../results/exclusion_chain.csv), [the boundary check](../results/exclusion_plateau.csv) and [the size bounds](../results/exclusion_scale.csv) preserve the calculation.

![Scale rejection and recovery after rounding](../figures/exclusion_scale.png)

Each color change within a rejection band in panel a represents another witness pixel. The gray ends extend to all larger scales. Panel b resolves the thin surviving bands. The shading shows their intersection. Panel c uses independent artificial fields and reports the number of required centers for every 100 injected entries. The 6′ pair contains two nominal 6′ disks with centers 4′ apart. The final two rows pair nominal 6′ and 10′ disks at separations of 7′ and 2′.

## Blending and model failure

All 2,709 S fields and 215 I fields generated at the fitted scale with rounded positions were recovered exactly, including seam crossings. Every required site appeared in the input. There were substantial losses of **multiplicity**.

* At 12 arcsec separation, 197 of 387 S pairs rounded to a single site. For the 1′, 3′ and 5′ pairs every input site was required.
* In groups of six S inputs, 2,322 entries gave 2,021 distinct sites and only 1,533 required sites. Even an isolated large I disk proved replaceable by a collection of smaller disks at seven of 43 test declinations.
* Continuous input positions without rounding gave exact solutions in only 15 S fields and zero I fields. Clipping every field in latitude gave none. At nominal instead of fitted radii, 1,306 S and seven I fields passed. Among the latter, the inversion forced 48 sites absent from the input. Perfect agreement by itself does not validate a source identification.

These are controlled examples, with no assumed population distribution. [All injection results](../results/exclusion_injection.csv) include coordinate rounding errors, which reach about 21 arcsec in this design. A [separate comparison to observed positions](../research/exclusion_validation_plan.md) is needed before using the inferred locations as astronomical tracers.

## Reuse

The [260,204-byte center file](../results/exclusion_centers.npy) and [NumPy decoder](../src/actx/exclusion_decode.py) reconstruct the two boolean arrays. They omit FITS headers and the footprint. A [second file of the same size](../results/exclusion_proof.npy) permits an independent [count check](../src/actx/exclusion_verify.py) against the originals. This is one useful representation, with no claim about optimal storage. See [the implementation notes](exclusion_method.md) for the encoding, selection of centers, proofs, qualified novelty and guarded reproduction.
