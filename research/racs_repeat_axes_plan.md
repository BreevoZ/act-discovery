# Z109 · Which radio shape information repeats across epochs?

14 December 2026 after [Z107–108](../reports/racs_axis_split.md), through 35f9d1e. The [23,907 radio sources](../reports/racs_at20.md) and their low1 angles, low2 beam sizes, flags and microwave outcomes have been studied. The low2 fitted sizes and directions, and PSF direction, are new. Only column names, units and information derivable from the existing projection were used to design this step.

## New input

Use the public AS110 RACS-low2 v02 table in the same declination range. All targets have second-epoch flux from 15.9 to 360.9 mJy. Retrieve only ID, fitted major and minor axes and PA for the public 15 to below 500 mJy projection. Obtain PSF PA by field and PSF size, verifying uniqueness or splitting ambiguous groups by public identifiers. Budget the queries against the remaining ledger with a margin. Require one exact match to the previous list of IDs in the same cuts. If this fails or is too expensive, keep the verified portions, identify any selection change and mark it explicitly before analysis. Retain every earlier input including the partial file.

## Repeatability

At low1 use the observed spin vector $(a^2-b^2)\exp(2i\theta)$ divided by the observed trace $a^2+b^2$ for reported Gaussian FWHM a ≥ b and PA θ east of north. The nominal low1 beam is circular. At low2 subtract the PSF spin moment from the source spin moment before dividing by the fitted trace. No eigenvalue clipping. Check the deconvolved major axis, the sign and the PA convention against published columns. Transport low2 to low1. Shape measurements can be approximate for multicomponent fits. For the main test normalize each nonzero vector to unit magnitude with exact zeros set to zero. Also examine unnormalized vectors.

Form unordered pairs i,j of distinct sources 0.05° to below 2° apart, both inside the target class and with matching low2 S or M code. Parallel transport both vectors at j to i. For each epoch e define $d_e = u_{ei} - T_{ij}u_{ej}$. Use

$$
D = \tfrac12 \operatorname{Re}\left\langle d_1^* d_2 \right\rangle .
$$

Give each pair equal weight. This subtracts the mean of the two nearby cross-epoch products from the mean of the two same-object products on identical support. A shared direction that varies slowly across a pair largely cancels. Real angular clustering, rapid changes in imaging response, repeated processing or flux-dependent selection can still affect this score. The imaginary part tests a coherent relative rotation. Check the algebra and transport with synthetic sources.

## Primary and diagnostic targets

For low2 flag 1 require D > 0 on **both** the flat (measured Aₘ ≥ −0.5) and steep sides at lower Student limits with 0.0125 per tail, taking the outer envelope over the seven RA grids, low1 tile deletions and low2 field deletions. Omit both members' contributions if either is in a deleted region. The hypothesis is that the nominally extended sample contains repeatable object-specific orientation information, even on the side with many microwave matches. These are spatial error approximations on a previously selected sample. There is no direct interpretation as a fraction of physically extended sources.

Report flag 0, S and M separately, tighter and wider separations, same field and tile, similar flux, uncorrected low2, normalizations, actual and displaced associations and sensitivity to beam direction. Include local exchange of identities or direction randomizations. Inspect raw and nearby terms for every main group. A second ASKAP observation is not an independent telescope. Follow with a separate test linking repeated shape to microwave selection. Use [disk interlocks](storage.md) throughout.
