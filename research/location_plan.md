# S5b · Estimating an optical aperture from external spectroscopy

The two candidate scalings in S5 have been tested. The journal article agrees with the detected scale. This follow-up fits the normalization and redshift power freely. It is a calibration and identifiability test, with expected parameters already known. Also diagnose the projected deficit. Keep the earlier redshift, mask and mark definitions. Simulations are needed to quantify any effect of finite-window nuisance slopes and localization.

## A locally compensated measurement

Let $t=\ln(R/{\rm Mpc})$, $s=\ln E(z)-0.4$. Consider a trial transition $b(s)=b_*-\gamma s$, or $R_1=A E^{-\gamma}$ Mpc with $A=\exp(b_*+0.4\gamma)$. Use the smooth odd filter

$$
 W_h(t-b)=h^{-1}(u^3-3u)\exp(-u^2/2),\qquad u=(t-b)/h.
$$

The inside half integral is one. The outside half integral is minus one. The first moment on each side is zero. This is a derivative of a Gaussian. It also has zero full second moment. For a flat step of height D at the true boundary the response is $D(1-v^2)\exp(-v^2/2)$, with v equal to the location error divided by h. A genuine feature should concentrate in both coordinates given a sufficient lever arm in redshift. A slope change can displace the smooth peak by order h². Treat this as a finite-bandwidth measurement. Observational smoothing changes the effective target.

Multiply this by the DESI weight and by S minus the mean S of all eligible centers, sum, then divide by the number of centers. Use h=0.04 in log distance. Scan $b_*+0.4(2/3)$ from −0.24 to +0.24 by 0.01 and $\gamma$ from −0.25 to 1.50 by 1/36. Select the largest positive studentized feature on that grid, then refine the maximum of the unstandardized moment in its neighborhood using the unbinned pair positions. Include the derivative of the mark mean in the geographic scores. Check the scan against geographic multiplier maxima over the full grid. Estimate local location errors from the score of the fitted first derivatives and the observed Hessian. Compare several bandwidths, halves of the sky, the spectroscopically separated and distant samples, raw weights, scaled randoms, and simple fixed physical or angular scales. Check the peak over narrow redshift bins, and model assumptions with controlled perturbations of the boundary. No reliable location inference if no peak is detected, the fit runs into an edge, the Hessian is flat or has wrong signs, or the result is unstable. Fits centered on a strong observed feature cannot by themselves protect against aliases, parameter selection or adaptive bias.

Use mock catalogs with known normalization and exponent including unrelated pairs, common survey fluctuations, a smooth two-sided slope and curvature, a change of slope, redshift or distance error, weight changes and known offsets. Evaluate finite-sample errors and coverage. Also verify a subset of the empirical calculation by a separate pair search from the actual source files and spherical distances.
