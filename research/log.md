# Research record

Times in UTC. Commits give the ordering of choices and results. No claims of formal preregistration or an exhaustive priority search.

## 2026-12-12 15:03–15:05 · survey and setup

The initial repository had just the title. Ubuntu 24.04 WSL2 has 24 visible CPU cores, 23.47 GiB RAM, 774 GiB free on the workspace volume. GPU execution was verified outside the default sandbox before the study. Start with single-threaded numerical libraries for catalog work. Use memory maps and batched operations for sky maps. Keep virtual environment, caches and data here. Budget 50 decimal GB of public data, with 49 GB enforced in the downloader to allow headroom.

I considered the DR6 CMB maps, SZ catalog, DR6 + Planck Compton-y field and asteroid light curves. First direction is a multi-tracer cluster experiment. Compare independent X-ray, optical and thermal SZ localizations. The two gas tracers have different density and temperature weighting. Disturbed objects give leverage, but raw offsets share positional noise and can have selection-driven alignments. Test with externally selected objects and map-level contrasts as well as ACT-selected detections. Assess available coordinates, orientations and quality metrics before specifying tests. Do not assume a catalog location is a physical potential center.

Starting references are the [ACT catalog data model](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_szcluster_catalog_info.html), [Coulton et al. maps](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_compton_maps_info.html) and [eRASS1 catalog release](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/). ACT optical coordinates have missing values and heterogeneous sources. eRASS1 morphology selection effects are discussed by [Sanders et al. II](https://arxiv.org/abs/2601.00636).
