#!/usr/bin/env bash
# Run from the project root. The default is offline. Passing "fetch" explicitly enables downloads.
set -eo pipefail
# Large legacy replays can exhaust the host even with ample room inside WSL.
if grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null; then
    if [[ ! "${ACTX_GUARD_PID:-}" =~ ^[0-9]+$ || ! "${ACTX_RESERVE_MIB:-}" =~ ^[0-9]+$ ]] ||
       ! grep -q 'scripts/guarded.py' "/proc/$ACTX_GUARD_PID/cmdline"; then
        printf 'WSL requires monitored execution. See research/storage.md\n' >&2
        exit 75
    fi
    for stage in "${@:-offline}"; do
        if [[ "$stage" == offline && "$ACTX_RESERVE_MIB" -lt 40960 ]] ||
           [[ "$stage" == fetch && "$ACTX_RESERVE_MIB" -lt 47684 ]]; then
            printf 'Insufficient reservation for full %s. See research/storage.md\n' "$stage" >&2
            exit 75
        fi
    done
fi
source scripts/env.sh
set -u
mkdir -p results figures data/derived
run_actx_module() {
    local module=$1
    shift
    printf '\n[%s] %s %s\n' "$(date -u +%FT%TZ)" "$module" "$*"
    python -u -m "actx.$module" "$@"
}
reproduce_stage() {
    local stage=$1
    case "$stage" in
        fetch)
            run_actx_module fetch act xray morph opt y mask beam calibration cib cib2 sources inpaint mask4 y4 tsznull cib4 wh pointsrc lensing triple inpaint4 sources4
            run_actx_module fetch lrg_sgc lrg_ngc lrg_sgc_random lrg_ngc_random
            run_actx_module fetch cmass_ngc cmass_sgc dr16lrg_ngc dr16lrg_sgc dr16elg_ngc dr16elg_sgc elg_ngc elg_sgc
            run_actx_module fetch pr4 cosm000 pact
            run_actx_module range_data bb_header bb_equator
            run_actx_module measure --sample
            run_actx_module xray_data Image
            run_actx_module xray_data ExposureMap
            ;;
        tests)
            python -m pip check
            python -m pytest -q
            ;;
        maps)
            run_actx_module calibrate
            run_actx_module measure --sample y cubic detect cib cib2 y4 tsznull cib4
            ;;
        primary)
            for sample in dev test all; do run_actx_module primary --sample "$sample"; done
            for task in confirm orientation sky_noise stacks nulls robustness paired ellipticity inject surroundings; do
                run_actx_module "$task"
            done
            ;;
        closure)
            for task in offsets offset_bounds closure closure_calibration closure_result closure_bounds closure_checks validation_sky; do
                run_actx_module "$task"
            done
            ;;
        pairs)
            run_actx_module pair_sky --select y y4 cib4 tsznull
            run_actx_module pair_analysis
            ;;
        photons)
            run_actx_module points
            run_actx_module cutouts --replace
            run_actx_module psf
            run_actx_module psf_response
            run_actx_module centering_mock
            run_actx_module photons baseline no_mask larger_mask smaller_mask detect opt bcg compact wide narrow_bins --workers 5
            run_actx_module empirical
            run_actx_module response_ratio
            ;;
        higher)
            run_actx_module higher_photons baseline no_mask larger_mask opt detect
            run_actx_module higher_analysis
            run_actx_module crowding
            run_actx_module projection_tests
            run_actx_module superposition
            run_actx_module refit
            run_actx_module null_sim
            run_actx_module null_sky
            run_actx_module photon_controls
            run_actx_module temperature_control
            ;;
        bridges)
            run_actx_module cap_mask
            run_actx_module bridge_pairs
            run_actx_module bridge_mock
            run_actx_module bridge_measure cib4 y4 y cib cib2 tsznull
            run_actx_module bridge_measure --factor 1.5 cib4 y4
            run_actx_module bridge_measure --factor 1.0 cib4 y4
            run_actx_module bridge_stats
            run_actx_module bridge_neighbors
            run_actx_module bridge_checks
            run_actx_module third_field
            run_actx_module bridge_measure --axis cib4 y4 y cib cib2 tsznull
            run_actx_module axis_field
            ;;
        catalog_model)
            run_actx_module sky_gram
            run_actx_module sky_projection
            run_actx_module sky_fit
            run_actx_module sky_predict
            run_actx_module sky_jack
            run_actx_module sky_calibration
            run_actx_module endpoint
            run_actx_module sky_shape
            run_actx_module pair_images
            ;;
        window)
            run_actx_module exclusion
            run_actx_module seam_audit
            run_actx_module window_check
            run_actx_module window_impact
            run_actx_module gated_mock
            run_actx_module gated_field
            ;;
        outer)
            run_actx_module outer_pairs
            run_actx_module outer_measure
            run_actx_module outer_analysis
            ;;
        neighbors)
            run_actx_module neighbor_mock
            run_actx_module neighbor_measure
            run_actx_module neighbor_inference
            run_actx_module neighbor_analysis
            ;;
        radius)
            run_actx_module aperture_pairs
            run_actx_module radius_test
            ;;
        mark_maps)
            run_actx_module lensing_archive
            run_actx_module mark_sample
            run_actx_module mark_pressure
            run_actx_module lensing
            ;;
        mark_tests)
            run_actx_module mark_model
            run_actx_module mark_analysis
            run_actx_module mark_calibration
            run_actx_module mark_shifts
            run_actx_module mark_window
            run_actx_module mark_selection
            ;;
        members)
            run_actx_module bridge_pairs --photo
            run_actx_module member_maps
            run_actx_module member_analysis
            run_actx_module member_local
            run_actx_module member_shifts
            run_actx_module member_environment
            run_actx_module member_checks
            ;;
        optical_index)
            run_actx_module index_mock
            run_actx_module index_analysis
            ;;
        angular)
            run_actx_module angular_fields
            run_actx_module angular_analysis
            run_actx_module angular_window
            ;;
        source_masks)
            run_actx_module current_masks
            run_actx_module source_analysis
            ;;
        redshift)
            run_actx_module lrg_catalog
            run_actx_module lrg_analysis
            run_actx_module lrg_validation
            run_actx_module lrg_center
            run_actx_module center_analysis
            run_actx_module center_shift
            ;;
        line_of_sight)
            run_actx_module los_sample
            run_actx_module los_measure
            run_actx_module los_analysis
            run_actx_module los_validation
            ;;
        background)
            run_actx_module physical_pairs
            run_actx_module radial_filter
            run_actx_module radial_stats
            run_actx_module radial_validation
            ;;
        membership_edge)
            run_actx_module pivotal_pairs
            run_actx_module pivotal_analysis
            run_actx_module pivotal_recheck
            run_actx_module pivotal_spectra
            run_actx_module pivotal_scan
            run_actx_module count_bound
            ;;
        edge_marks)
            run_actx_module edge_maps
            run_actx_module edge_analysis
            run_actx_module edge_mock
            ;;
        joint_thresholds)
            run_actx_module transport
            run_actx_module transport_checks
            run_actx_module projected
            ;;
        first_aperture)
            run_actx_module initial_pairs
            run_actx_module initial_analysis
            run_actx_module published
            run_actx_module location_analysis
            run_actx_module location_verify
            run_actx_module location_mock
            ;;
        redistribution)
            run_actx_module redistribution
            run_actx_module redistribution_profiles
            run_actx_module redistribution_mock
            ;;
        constrained)
            run_actx_module response_analysis
            run_actx_module response_checks
            run_actx_module response_calibration
            run_actx_module response_mock
            ;;
        transferred)
            run_actx_module external_maps
            run_actx_module external_analysis
            run_actx_module external_checks
            run_actx_module external_verify
            ;;
        spectral)
            run_actx_module spectral_maps
            run_actx_module spectral_analysis
            run_actx_module spectral_score
            run_actx_module spectral_trial
            run_actx_module spectral_mock
            ;;
        exact_count)
            run_actx_module matched_maps
            run_actx_module matched_analysis
            run_actx_module matched_literal
            run_actx_module matched_checks
            run_actx_module matched_inference
            ;;
        balance)
            run_actx_module balance_analysis
            run_actx_module balance_checks
            run_actx_module circulation_analysis
            run_actx_module optical_closure
            run_actx_module projection_model
            ;;
        tracers)
            run_actx_module trace_counts
            run_actx_module trace_validate
            run_actx_module trace_analysis
            run_actx_module trace_checks
            run_actx_module trace_local
            run_actx_module trace_distance
            ;;
        scales)
            run_actx_module scale_fields
            run_actx_module scale_analysis
            run_actx_module scale_cov
            run_actx_module scale_mock
            run_actx_module scale_point
            ;;
        tomography)
            run_actx_module tomo_maps
            run_actx_module tomo_analysis
            run_actx_module tomo_checks
            run_actx_module tomo_validate
            run_actx_module tomo_project
            run_actx_module tomo_parts
            run_actx_module tomo_ratios
            run_actx_module tomo_shifts
            ;;
        zframe)
            run_actx_module zframe_counts
            run_actx_module zframe_analysis
            run_actx_module zframe_checks
            ;;
        conditional)
            run_actx_module conditional_data
            run_actx_module conditional_counts
            run_actx_module conditional_analysis
            run_actx_module conditional_margin
            run_actx_module conditional_checks
            run_actx_module conditional_guard
            run_actx_module conditional_unique
            run_actx_module conditional_sweep
            ;;
        planck)
            run_actx_module planck_io
            run_actx_module planck_maps
            run_actx_module planck_analysis
            run_actx_module planck_gap
            run_actx_module planck_signs
            run_actx_module planck_window
            run_actx_module planck_scan
            run_actx_module planck_power
            run_actx_module planck_gaussian
            run_actx_module planck_condition
            run_actx_module planck_response
            run_actx_module planck_checks
            run_actx_module planck_shifts
            run_actx_module planck_holes
            run_actx_module planck_edges
            run_actx_module planck_fourier
            run_actx_module planck_nulls
            run_actx_module planck_lags
            run_actx_module planck_dual
            ;;
        transfer_sky)
            run_actx_module transfer_sky
            run_actx_module transfer_score
            run_actx_module transfer_validate
            run_actx_module transfer_checks
            run_actx_module transfer_grid
            run_actx_module transfer_area
            run_actx_module transfer_refits
            ;;
        tracer_ratio)
            run_actx_module tracer_pair
            run_actx_module tracer_compare
            run_actx_module tracer_nulls
            run_actx_module tracer_ladder
            run_actx_module tracer_sky
            run_actx_module tracer_response
            run_actx_module tracer_bias
            run_actx_module tracer_mock
            ;;
        pair_covariance)
            run_actx_module ucenter_measure
            run_actx_module ucenter_validate
            run_actx_module ucenter_noise
            run_actx_module edge_fields
            run_actx_module edge_estimate
            run_actx_module edge_profile
            run_actx_module edge_robust
            run_actx_module edge_classes
            run_actx_module edge_class_stats
            run_actx_module edge_restrict
            ;;
        proximity)
            run_actx_module proximity_pairs
            run_actx_module proximity_stats
            run_actx_module proximity_profile
            run_actx_module proximity_cuts
            ;;
        dual_graph)
            run_actx_module dual_fields
            run_actx_module dual_stats
            run_actx_module dual_validate
            ;;
        redshift_space)
            run_actx_module response_grid
            run_actx_module response_predict
            run_actx_module response_test
            ;;
        repeat)
            run_actx_module repeat_forecast
            run_actx_module repeat_measure
            run_actx_module repeat_stats
            ;;
        selection_stress)
            run_actx_module selection_stress
            run_actx_module selection_response
            ;;
        selection_mc)
            run_actx_module assignment_mc
            run_actx_module assignment_results
            ;;
        clustered)
            run_actx_module slab_runs
            run_actx_module slab_stats
            ;;
        signed_weights)
            run_actx_module velocity_data
            run_actx_module velocity_aperture
            run_actx_module velocity_proxy
            ;;
        signed_test)
            run_actx_module velocity_stats
            ;;
        blackbody)
            run_actx_module blackbody
            run_actx_module blackbody_test
            ;;
        ilc_cal)
            run_actx_module ilc_cov
            run_actx_module ilc_test
            ;;
        ilc_stack)
            run_actx_module ilc_adjoint
            run_actx_module ilc_stack
            ;;
        ilc_bounds)
            run_actx_module ilc_bounds
            run_actx_module ilc_cmb
            run_actx_module ilc_gram
            ;;
        ilc_window)
            run_actx_module ilc_window
            ;;
        ilc_inject)
            run_actx_module ilc_mixture
            ;;
        cmass_figures)
            run_actx_module cmass_figures
            ;;
        alias_pairs)
            run_actx_module alias_stats
            ;;
        quartet_data)
            run_actx_module quartet_data
            ;;
        quartet)
            run_actx_module quartet_stats
            ;;
        quartet_simulation)
            run_actx_module quartet_simulation
            ;;
        quartet_bound)
            run_actx_module quartet_bound
            ;;
        bound_simulation)
            run_actx_module bound_simulation
            ;;
        bound_coverage)
            run_actx_module bound_coverage
            ;;
        quartet_exception)
            run_actx_module exception_stats
            ;;
        exception_simulation)
            run_actx_module exception_simulation
            ;;
        elg_quartet_data)
            run_actx_module elg_quartet_data
            ;;
        elg_quartet)
            run_actx_module elg_quartet_stats
            ;;
        quartet_figures)
            run_actx_module quartet_figures
            ;;
        disjoint_data)
            run_actx_module disjoint_data
            ;;
        disjoint)
            run_actx_module disjoint_stats
            ;;
        disjoint_north)
            run_actx_module disjoint_north
            ;;
        disjoint_simulation)
            run_actx_module disjoint_simulation
            ;;
        disjoint_figures)
            run_actx_module disjoint_figures
            ;;
        pair_reference)
            run_actx_module pair_reference
            ;;
        pair_projection)
            run_actx_module pair_projection
            ;;
        pair_sensitivity)
            run_actx_module pair_sensitivity
            ;;
        pair_simulation)
            run_actx_module pair_simulation
            ;;
        local_pair)
            run_actx_module local_pair_stats
            ;;
        local_pair_simulation)
            run_actx_module local_pair_simulation
            ;;
        pair_transfer)
            run_actx_module pair_transfer
            ;;
        regional_sign)
            run_actx_module regional_sign
            ;;
        north_leverage)
            run_actx_module north_leverage
            ;;
        pair_depth)
            run_actx_module pair_depth
            ;;
        pair_depth_figure)
            run_actx_module pair_depth_figure
            ;;
        projection_figures)
            run_actx_module projection_figures
            ;;
        velocity_shape_data)
            run_actx_module velocity_shape_data
            ;;
        velocity_shape)
            run_actx_module velocity_shape
            ;;
        velocity_shape_signs)
            run_actx_module velocity_shape_signs
            ;;
        velocity_shape_simulation)
            run_actx_module velocity_shape_simulation
            ;;
        velocity_shape_coarse)
            run_actx_module velocity_shape_coarse
            ;;
        velocity_shape_spectral)
            run_actx_module velocity_shape_spectral
            ;;
        velocity_shape_figures)
            run_actx_module velocity_shape_figures
            ;;
        velocity_magnitude_data)
            run_actx_module velocity_magnitude_data
            ;;
        velocity_magnitude)
            run_actx_module velocity_magnitude
            ;;
        magnitude_shift_data)
            run_actx_module magnitude_shift_data
            ;;
        magnitude_shift)
            run_actx_module magnitude_shift
            ;;
        magnitude_selection_data)
            run_actx_module magnitude_selection_data
            ;;
        magnitude_selection)
            run_actx_module magnitude_selection
            ;;
        magnitude_simulation)
            run_actx_module magnitude_simulation
            ;;
        magnitude_galaxy_data)
            run_actx_module magnitude_galaxy_data
            ;;
        magnitude_galaxy_stats)
            run_actx_module magnitude_galaxy_stats
            ;;
        magnitude_figures)
            run_actx_module magnitude_figures
            ;;
        shell_data)
            run_actx_module shell_data
            ;;
        shell_optics)
            run_actx_module shell_optics
            ;;
        shell_sky)
            run_actx_module shell_sky
            ;;
        shell_displaced)
            run_actx_module shell_displaced
            ;;
        shell_offset)
            run_actx_module shell_offset
            ;;
        shell_sensitivity)
            run_actx_module shell_sensitivity
            ;;
        shell_balance_data)
            run_actx_module shell_balance_data
            ;;
        shell_balance_optics)
            run_actx_module shell_balance_optics
            ;;
        shell_balance_sky)
            run_actx_module shell_balance_sky
            ;;
        shell_pair_data)
            run_actx_module shell_pair_data
            ;;
        shell_pair_stats)
            run_actx_module shell_pair_stats
            ;;
        shell_condition_data)
            run_actx_module shell_condition_data
            ;;
        shell_condition_stats)
            run_actx_module shell_condition_stats
            ;;
        shell_poisson)
            run_actx_module shell_poisson
            ;;
        shell_injection)
            run_actx_module shell_injection
            ;;
        shell_figures)
            run_actx_module shell_figures
            ;;
        patch_data)
            run_actx_module patch_data
            ;;
        patch_stats)
            run_actx_module patch_stats
            ;;
        patch_simulation)
            run_actx_module patch_simulation
            ;;
        patch_figures)
            run_actx_module patch_figures
            ;;
        angular_pair_data)
            run_actx_module angular_pair_data
            ;;
        angular_pair_stats)
            run_actx_module angular_pair_stats
            ;;
        angular_pair_noise)
            run_actx_module angular_pair_noise
            ;;
        angular_pair_density)
            run_actx_module angular_pair_density
            ;;
        angular_pair_figures)
            run_actx_module angular_pair_figures
            ;;
        even_bound_data)
            run_actx_module even_bound_data
            ;;
        even_bound_sky)
            run_actx_module even_bound_sky
            ;;
        even_bound_stats)
            run_actx_module even_bound_stats
            ;;
        even_offsets)
            run_actx_module even_offsets
            ;;
        even_offset_stats)
            run_actx_module even_offset_stats
            ;;
        even_sign)
            run_actx_module even_sign
            ;;
        even_sign_simulation)
            run_actx_module even_sign_simulation
            ;;
        even_curve)
            run_actx_module even_curve
            ;;
        even_bound_noise)
            run_actx_module even_bound_noise
            ;;
        even_sign_transfer)
            run_actx_module even_sign_transfer
            ;;
        even_sign_central)
            run_actx_module even_sign_central
            ;;
        even_sign_direct)
            run_actx_module even_sign_direct
            ;;
        even_gaussian)
            run_actx_module even_gaussian
            ;;
        even_strict)
            run_actx_module even_strict
            ;;
        even_sign_bias)
            run_actx_module even_sign_bias
            ;;
        even_sky_checks)
            run_actx_module even_sky_checks
            ;;
        even_mask)
            run_actx_module even_mask
            ;;
        even_mask_rotation)
            run_actx_module even_mask_exact rotation
            ;;
        even_mask_thin)
            run_actx_module even_mask_exact thin
            ;;
        even_mask_stats)
            run_actx_module even_mask_stats
            ;;
        even_figures)
            run_actx_module even_figures
            ;;
        regional_trials)
            run_actx_module regional_trials
            ;;
        regional_floor_figures)
            run_actx_module regional_floor_figures
            ;;
        velocity_square_lrg)
            run_actx_module velocity_square lrg
            ;;
        velocity_square_elg)
            run_actx_module velocity_square elg
            ;;
        velocity_square_cmass)
            run_actx_module velocity_square cmass
            ;;
        velocity_square_sky_lrg)
            run_actx_module velocity_square_sky lrg
            ;;
        velocity_square_stats_lrg)
            run_actx_module velocity_square_stats lrg
            ;;
        velocity_square_sky_cmass)
            run_actx_module velocity_square_sky cmass
            ;;
        velocity_square_stats_cmass)
            run_actx_module velocity_square_stats cmass
            ;;
        velocity_square_sky_elg)
            run_actx_module velocity_square_sky elg
            ;;
        velocity_square_stats_elg)
            run_actx_module velocity_square_stats elg
            ;;
        square_gain)
            run_actx_module square_gain
            ;;
        square_gain_mock)
            run_actx_module square_gain_mock
            ;;
        square_cluster)
            run_actx_module square_cluster
            ;;
        square_cluster_stats)
            run_actx_module square_cluster_stats
            ;;
        square_offset)
            run_actx_module square_offset
            ;;
        square_offset_stats)
            run_actx_module square_offset_stats
            ;;
        square_local)
            run_actx_module square_local
            ;;
        square_local_stats)
            run_actx_module square_local_stats
            ;;
        square_figures)
            run_actx_module square_figures
            ;;
        slice_validate)
            run_actx_module slice_validate
            ;;
        cylinder)
            run_actx_module cylinder
            ;;
        cylinder_sky)
            run_actx_module cylinder_sky
            ;;
        cylinder_stats)
            run_actx_module cylinder_stats
            ;;
        cylinder_xray)
            run_actx_module cylinder_xray
            ;;
        cylinder_controls)
            run_actx_module cylinder_controls
            ;;
        cylinder_offset)
            run_actx_module cylinder_offset
            ;;
        cylinder_offset_stats)
            run_actx_module cylinder_offset_stats
            ;;
        cylinder_scales)
            run_actx_module cylinder_scales
            ;;
        slice_falsification)
            run_actx_module slice_falsification
            ;;
        cylinder_figures)
            run_actx_module cylinder_figures
            ;;
        slice_response)
            run_actx_module slice_response
            ;;
        slice_response_repeat)
            run_actx_module slice_response_repeat
            ;;
        cylinder_bands)
            run_actx_module cylinder_bands
            ;;
        cylinder_band_stats)
            run_actx_module cylinder_band_stats
            ;;
        cylinder_north_bands)
            run_actx_module cylinder_north_bands
            ;;
        cylinder_bearing)
            run_actx_module cylinder_bearing
            ;;
        cylinder_bearing_stats)
            run_actx_module cylinder_bearing_stats
            ;;
        bearing_masks)
            run_actx_module bearing_masks
            ;;
        bearing_mask_stats)
            run_actx_module bearing_mask_stats
            ;;
        radial_figures)
            run_actx_module radial_figures
            ;;
        moving_radius)
            run_actx_module moving_radius
            ;;
        moving_stats)
            run_actx_module moving_stats
            ;;
        moving_mask)
            run_actx_module moving_mask
            ;;
        moving_mask_stats)
            run_actx_module moving_mask_stats
            ;;
        moving_sign)
            run_actx_module moving_sign
            ;;
        moving_sign_sim)
            run_actx_module moving_sign_sim
            ;;
        moving_figures)
            run_actx_module moving_figures
            ;;
        radius_layer_sim)
            run_actx_module radius_layer_sim
            ;;
        radius_parts)
            run_actx_module radius_parts
            ;;
        radius_layer_stats)
            run_actx_module radius_layer_stats
            ;;
        layer_figures)
            run_actx_module layer_figures
            ;;
        random_centers_pilot)
            run_actx_module random_centers pilot
            ;;
        random_centers_complement)
            run_actx_module random_centers complement
            ;;
        random_radius_pilot)
            run_actx_module random_radius pilot
            ;;
        random_radius_complement)
            run_actx_module random_radius complement
            ;;
        random_radius_stats_pilot)
            run_actx_module random_radius_stats pilot
            ;;
        random_radius_stats_replication)
            run_actx_module random_radius_stats replication
            ;;
        random_radius_figures)
            run_actx_module random_radius_figures
            ;;
        radius_balance)
            run_actx_module radius_balance
            ;;
        radius_balance_stats)
            run_actx_module radius_balance_stats
            ;;
        radius_balance_figures)
            run_actx_module radius_balance_figures
            ;;
        radius_depth)
            run_actx_module radius_depth
            ;;
        radius_depth_stats)
            run_actx_module radius_depth_stats
            ;;
        radius_depth_changes)
            run_actx_module radius_depth_changes
            ;;
        radius_depth_figures)
            run_actx_module radius_depth_figures
            ;;
        pair_field_catalog)
            run_actx_module pair_field_catalog
            ;;
        pair_field)
            run_actx_module pair_field
            ;;
        pair_field_simulation)
            run_actx_module pair_field_simulation
            ;;
        pair_field_stats)
            run_actx_module pair_field_stats
            ;;
        pair_field_checks)
            run_actx_module pair_field_checks
            ;;
        pair_field_figures)
            run_actx_module pair_field_figures
            ;;
        pair_displacement)
            run_actx_module pair_displacement
            ;;
        pair_spectrum)
            run_actx_module pair_spectrum
            ;;
        pair_angle)
            run_actx_module pair_angle
            ;;
        pair_spectrum_simulation)
            run_actx_module pair_spectrum_simulation
            ;;
        pair_fine)
            run_actx_module pair_fine
            ;;
        pair_fine_cal)
            run_actx_module pair_fine_cal
            ;;
        pair_fine_stats)
            run_actx_module pair_fine_stats
            ;;
        pair_spectrum_figures)
            run_actx_module pair_spectrum_figures
            ;;
        member_projection)
            run_actx_module member_projection
            ;;
        member_simulation)
            run_actx_module member_simulation
            ;;
        member_stats)
            run_actx_module member_stats
            ;;
        member_injection)
            run_actx_module member_injection
            ;;
        member_partition)
            run_actx_module member_partition
            ;;
        member_figures)
            run_actx_module member_figures
            ;;
        member_marks)
            run_actx_module member_marks
            ;;
        member_mark_projection)
            run_actx_module member_mark_projection
            ;;
        member_mark_stats)
            run_actx_module member_mark_stats
            ;;
        member_mark_validation)
            run_actx_module member_mark_validation
            ;;
        member_selection)
            run_actx_module member_selection
            ;;
        member_share)
            run_actx_module member_share
            ;;
        member_mark_figures)
            run_actx_module member_mark_figures
            ;;
        thin_enumeration)
            run_actx_module thin_enumeration
            ;;
        thin_pairs)
            run_actx_module thin_pairs
            ;;
        thin_mean)
            run_actx_module thin_mean
            ;;
        thin_measure)
            run_actx_module thin_measure
            ;;
        thin_inject)
            run_actx_module thin_inject
            ;;
        thin_draw)
            run_actx_module thin_draw
            ;;
        thin_mc)
            run_actx_module thin_mc
            ;;
        thin_ratios)
            run_actx_module thin_ratios
            ;;
        thin_scan)
            run_actx_module thin_scan
            ;;
        thin_retrain)
            run_actx_module thin_retrain
            ;;
        thin_figures)
            run_actx_module thin_figures
            ;;
        thin_audit)
            run_actx_module thin_audit
            ;;
        thin_audit_stats)
            run_actx_module thin_audit_stats
            ;;
        inverse_enumeration)
            run_actx_module inverse_enumeration
            ;;
        inverse_pairs)
            run_actx_module inverse_pairs
            ;;
        inverse_mean)
            run_actx_module inverse_mean
            ;;
        inverse_stats)
            run_actx_module inverse_stats
            ;;
        inverse_control)
            run_actx_module inverse_control
            ;;
        inverse_figures)
            run_actx_module inverse_figures
            ;;
        inverse_overlap)
            run_actx_module inverse_overlap
            ;;
        inverse_local)
            run_actx_module inverse_local
            ;;
        inverse_local_figure)
            run_actx_module inverse_local_figure
            ;;
        sensitivity_stats)
            run_actx_module sensitivity_stats
            ;;
        sensitivity_refits)
            run_actx_module sensitivity_refits
            ;;
        sensitivity_extreme)
            run_actx_module sensitivity_extreme
            ;;
        sensitivity_figures)
            run_actx_module sensitivity_figures
            ;;
        coverage_extract)
            run_actx_module coverage_extract
            ;;
        coverage_stats)
            run_actx_module coverage_stats
            ;;
        coverage_checks)
            run_actx_module coverage_checks
            ;;
        coverage_figures)
            run_actx_module coverage_figures
            ;;
        translation_extract)
            run_actx_module translation_extract
            ;;
        seam_impact)
            run_actx_module seam_impact
            ;;
        translation_stats)
            run_actx_module translation_stats
            ;;
        translation_checks)
            run_actx_module translation_checks
            ;;
        translation_control)
            run_actx_module translation_control
            ;;
        translation_moments)
            run_actx_module translation_moments
            ;;
        translation_figures)
            run_actx_module translation_figures
            ;;
        bearing_extract)
            run_actx_module bearing_extract
            ;;
        bearing_stats)
            run_actx_module bearing_stats
            ;;
        bearing_checks)
            run_actx_module bearing_checks
            ;;
        bearing_residual)
            run_actx_module bearing_residual
            ;;
        bearing_sign)
            run_actx_module bearing_sign
            ;;
        bearing_student)
            run_actx_module bearing_student
            ;;
        bearing_figures)
            run_actx_module bearing_figures
            ;;
        sweep_extract)
            run_actx_module sweep_extract
            ;;
        sweep_stats)
            run_actx_module sweep_stats
            ;;
        sweep_selection)
            run_actx_module sweep_selection
            ;;
        sweep_covariance)
            run_actx_module sweep_covariance
            ;;
        sweep_figures)
            run_actx_module sweep_figures
            ;;
        sweep_opposite)
            run_actx_module sweep_opposite
            ;;
        sweep_geography)
            run_actx_module sweep_geography
            ;;
        detector_extract)
            run_actx_module detector_extract
            ;;
        detector_stats)
            run_actx_module detector_stats
            ;;
        detector_footprint)
            run_actx_module detector_footprint
            ;;
        detector_figures)
            run_actx_module detector_figures
            ;;
        direction_extract)
            run_actx_module direction_extract
            ;;
        direction_stats)
            run_actx_module direction_stats
            ;;
        direction_clear)
            run_actx_module direction_clear
            ;;
        direction_clear_stats)
            run_actx_module direction_clear_stats
            ;;
        direction_figures)
            run_actx_module direction_figures
            ;;
        exclusion_extract)
            run_actx_module exclusion_extract
            ;;
        exclusion_radius)
            run_actx_module exclusion_radius
            ;;
        exclusion_certificate)
            run_actx_module exclusion_certificate
            ;;
        exclusion_minimum)
            run_actx_module exclusion_minimum
            ;;
        exclusion_proof)
            run_actx_module exclusion_proof
            ;;
        exclusion_injection)
            run_actx_module exclusion_injection
            ;;
        exclusion_scale)
            run_actx_module exclusion_scale
            ;;
        exclusion_figures)
            run_actx_module exclusion_figures
            ;;
        astrometry_catalog)
            run_actx_module astrometry_catalog
            ;;
        astrometry_pairs)
            run_actx_module astrometry_pairs
            ;;
        astrometry_stats)
            run_actx_module astrometry_stats
            ;;
        registration)
            run_actx_module registration
            ;;
        registration_stats)
            run_actx_module registration_stats
            ;;
        registration_measure)
            run_actx_module registration_measure
            ;;
        astrometry_clusters)
            run_actx_module astrometry_clusters
            ;;
        astrometry_synthetic)
            run_actx_module astrometry_synthetic
            ;;
        registration_audit)
            run_actx_module registration_audit
            ;;
        astrometry_figures)
            run_actx_module astrometry_figures
            ;;
        registration_transfer)
            run_actx_module registration_transfer
            ;;
        registration_direct)
            run_actx_module registration_direct
            ;;
        registration_crossfit)
            run_actx_module registration_crossfit
            ;;
        registration_overlap)
            run_actx_module registration_overlap
            ;;
        registration_phase)
            run_actx_module registration_phase
            ;;
        registration_synthetic)
            run_actx_module registration_synthetic
            ;;
        lattice_raw)
            run_actx_module lattice_raw
            ;;
        lattice_classes)
            run_actx_module lattice_classes
            ;;
        lattice_associations)
            run_actx_module lattice_associations
            ;;
        registration_diagnostics)
            run_actx_module registration_diagnostics
            ;;
        lattice_mixture)
            run_actx_module lattice_mixture
            ;;
        lattice_marks)
            run_actx_module lattice_marks
            ;;
        radio_pairs)
            run_actx_module radio_pairs
            ;;
        radio_stats)
            run_actx_module radio_stats
            ;;
        radio_audit)
            run_actx_module radio_audit
            ;;
        radio_positions)
            run_actx_module radio_positions
            ;;
        lattice_figures)
            run_actx_module lattice_figures
            ;;
        radio_figures)
            run_actx_module radio_figures
            ;;
        radio_external)
            run_actx_module radio_external
            ;;
        radio_flow)
            run_actx_module radio_flow
            ;;
        radio_flux)
            run_actx_module radio_flux
            ;;
        radio_flux_synthetic)
            run_actx_module radio_flux_synthetic
            ;;
        radio_flux_radial)
            run_actx_module radio_flux_radial
            ;;
        radio_flux_figures)
            run_actx_module radio_flux_figures
            ;;
        microwave_extract)
            run_actx_module microwave_extract
            ;;
        microwave)
            run_actx_module microwave
            ;;
        microwave_reference)
            run_actx_module microwave_reference
            ;;
        microwave_selection)
            run_actx_module microwave_selection
            ;;
        microwave_counterparts)
            run_actx_module microwave_counterparts
            ;;
        microwave_interaction_sim)
            run_actx_module microwave_interaction_sim
            ;;
        microwave_sensitivity)
            run_actx_module microwave_sensitivity
            ;;
        microwave_joint)
            run_actx_module microwave_joint
            ;;
        microwave_figures)
            run_actx_module microwave_figures
            ;;
        microwave_rebuild)
            run_actx_module microwave_rebuild
            ;;
        microwave_shift)
            run_actx_module microwave_shift
            ;;
        microwave_registration)
            run_actx_module microwave_registration
            ;;
        microwave_shift_validation)
            run_actx_module microwave_shift_validation
            ;;
        microwave_shift_cross)
            run_actx_module microwave_shift_cross
            ;;
        microwave_uniform)
            run_actx_module microwave_uniform
            ;;
        microwave_superposition)
            run_actx_module microwave_superposition
            ;;
        microwave_balance)
            run_actx_module microwave_balance
            ;;
        microwave_balanced)
            run_actx_module microwave_balanced
            ;;
        microwave_balance_sim)
            run_actx_module microwave_balance_sim
            ;;
        microwave_exchange)
            run_actx_module microwave_exchange
            ;;
        microwave_center_figures)
            run_actx_module microwave_center_figures
            ;;
        microwave_center_rebuild)
            run_actx_module microwave_center_rebuild
            ;;
        microwave_direction)
            run_actx_module microwave_direction
            ;;
        microwave_finite)
            run_actx_module microwave_finite
            ;;
        microwave_boundary)
            run_actx_module microwave_boundary
            ;;
        microwave_geography)
            run_actx_module microwave_geography
            ;;
        microwave_corner)
            run_actx_module microwave_corner
            ;;
        microwave_corner_pixel)
            run_actx_module microwave_corner_pixel
            ;;
        microwave_corner_check)
            run_actx_module microwave_corner_check
            ;;
        microwave_corner_sim)
            run_actx_module microwave_corner_sim
            ;;
        microwave_geography_figures)
            run_actx_module microwave_geography_figures
            ;;
        microwave_geography_rebuild)
            run_actx_module microwave_geography_rebuild
            ;;
        microwave_label_pixel)
            run_actx_module microwave_label_pixel
            ;;
        microwave_label)
            run_actx_module microwave_label
            ;;
        microwave_label_check)
            run_actx_module microwave_label_check
            ;;
        microwave_label_sim)
            run_actx_module microwave_label_sim
            ;;
        microwave_label_ablation)
            run_actx_module microwave_label_ablation
            ;;
        microwave_label_figures)
            run_actx_module microwave_label_figures
            ;;
        microwave_label_rebuild)
            run_actx_module microwave_label_rebuild
            ;;
        microwave_exterior_pixel)
            run_actx_module microwave_exterior_pixel
            ;;
        microwave_exterior_verify)
            run_actx_module microwave_exterior_verify
            ;;
        microwave_exterior)
            run_actx_module microwave_exterior
            ;;
        microwave_exterior_profile)
            run_actx_module microwave_exterior_profile
            ;;
        microwave_exterior_check)
            run_actx_module microwave_exterior_check
            ;;
        microwave_exterior_reduced)
            run_actx_module microwave_exterior_reduced
            ;;
        microwave_exterior_figures)
            run_actx_module microwave_exterior_figures
            ;;
        microwave_exterior_rebuild)
            run_actx_module microwave_exterior_rebuild
            ;;
        microwave_axis_pixel)
            run_actx_module microwave_axis_pixel
            ;;
        microwave_axis_verify)
            run_actx_module microwave_axis_verify
            ;;
        microwave_axis)
            run_actx_module microwave_axis
            ;;
        microwave_axis_match)
            run_actx_module microwave_axis_match
            ;;
        microwave_reflection_pixel)
            run_actx_module microwave_reflection_pixel
            ;;
        microwave_reflection)
            run_actx_module microwave_reflection
            ;;
        microwave_reflection_verify)
            run_actx_module microwave_reflection_verify
            ;;
        microwave_reflection_rebuild)
            run_actx_module microwave_reflection_rebuild
            ;;
        microwave_axis_figures)
            run_actx_module microwave_axis_figures
            ;;
        companion_mask_data)
            run_actx_module companion_mask_data
            ;;
        companion_mask_outcomes)
            run_actx_module companion_mask_outcomes
            ;;
        companion_mask)
            run_actx_module companion_mask
            ;;
        companion_mask_checks)
            run_actx_module companion_mask_checks
            ;;
        companion_mask_audit)
            run_actx_module companion_mask_audit
            ;;
        companion_mask_rebuild)
            run_actx_module companion_mask_audit --rebuild
            ;;
        companion_mask_figures)
            run_actx_module companion_mask_figures
            ;;
        companion_retention_data)
            run_actx_module companion_retention_data
            ;;
        companion_retention)
            run_actx_module companion_retention
            ;;
        companion_retention_checks)
            run_actx_module companion_retention_checks
            ;;
        companion_retention_tail)
            run_actx_module companion_retention_tail
            ;;
        companion_retention_audit)
            run_actx_module companion_retention_audit
            ;;
        companion_retention_figures)
            run_actx_module companion_retention_figures
            ;;
        radio_aperture_data)
            run_actx_module radio_aperture_data
            ;;
        radio_aperture_hits)
            run_actx_module radio_aperture_hits
            ;;
        radio_aperture)
            run_actx_module radio_aperture
            ;;
        radio_aperture_checks)
            run_actx_module radio_aperture_checks
            ;;
        radio_random_data)
            run_actx_module radio_random_data
            ;;
        radio_aperture_audit)
            run_actx_module radio_aperture_audit
            ;;
        radio_aperture_rebuild)
            run_actx_module radio_aperture_audit --rebuild
            ;;
        radio_aperture_injection)
            run_actx_module radio_aperture_injection
            ;;
        radio_random_sums)
            run_actx_module radio_random_sums
            ;;
        radio_random)
            run_actx_module radio_random
            ;;
        radio_random_audit)
            run_actx_module radio_random_audit
            ;;
        radio_random_rebuild)
            run_actx_module radio_random_audit --rebuild
            ;;
        radio_random_figures)
            run_actx_module radio_random_figures
            ;;
        radio_cluster)
            run_actx_module radio_cluster
            ;;
        radio_rotation_data)
            run_actx_module radio_rotation_data
            ;;
        radio_rotation)
            run_actx_module radio_rotation
            ;;
        radio_rotation_audit)
            run_actx_module radio_rotation_audit
            ;;
        radio_rotation_rebuild)
            run_actx_module radio_rotation_audit --rebuild
            ;;
        radio_transfer)
            run_actx_module radio_transfer
            ;;
        radio_cluster_figures)
            run_actx_module radio_cluster_figures
            ;;
        radio_uniform_data)
            run_actx_module radio_uniform_data
            ;;
        radio_uniform_sums)
            run_actx_module radio_uniform_sums
            ;;
        radio_uniform)
            run_actx_module radio_uniform
            ;;
        radio_uniform_audit)
            run_actx_module radio_uniform_audit
            ;;
        radio_uniform_rebuild)
            run_actx_module radio_uniform_audit --rebuild
            ;;
        radio_uniform_figures)
            run_actx_module radio_uniform_figures
            ;;
        radio_count)
            run_actx_module radio_count
            ;;
        radio_count_targets)
            run_actx_module radio_count_targets
            ;;
        radio_count_partition)
            run_actx_module radio_count_partition
            ;;
        radio_count_figures)
            run_actx_module radio_count_figures
            ;;
        radio_direct_data)
            run_actx_module radio_direct_data
            ;;
        radio_direct)
            run_actx_module radio_direct
            ;;
        radio_direct_audit)
            run_actx_module radio_direct_audit
            ;;
        radio_direct_rebuild)
            run_actx_module radio_direct_audit --rebuild
            ;;
        radio_direct_figures)
            run_actx_module radio_direct_figures
            ;;
        radio_shell_data)
            run_actx_module radio_shell_data
            ;;
        radio_shell)
            run_actx_module radio_shell
            ;;
        radio_shell_audit)
            run_actx_module radio_shell_audit
            ;;
        radio_shell_rebuild)
            run_actx_module radio_shell_audit --rebuild
            ;;
        radio_shell_figures)
            run_actx_module radio_shell_figures
            ;;
        radio_shape)
            run_actx_module radio_shape
            ;;
        radio_shape_calibration)
            run_actx_module radio_shape_calibration
            ;;
        radio_shape_figures)
            run_actx_module radio_shape_figures
            ;;
        radio_parent)
            run_actx_module radio_parent
            ;;
        radio_parent_calibration)
            run_actx_module radio_parent_calibration
            ;;
        radio_envelope)
            run_actx_module radio_envelope
            ;;
        radio_envelope_calibration)
            run_actx_module radio_envelope_calibration
            ;;
        radio_hull)
            run_actx_module radio_hull
            ;;
        radio_hull_calibration)
            run_actx_module radio_hull_calibration
            ;;
        radio_parent_figures)
            run_actx_module radio_parent_figures
            ;;
        radio_blackbody_data)
            run_actx_module radio_blackbody_data
            ;;
        radio_blackbody)
            run_actx_module radio_blackbody
            ;;
        radio_blackbody_audit)
            run_actx_module radio_blackbody_audit
            ;;
        radio_blackbody_rebuild)
            run_actx_module radio_blackbody_audit --rebuild
            ;;
        radio_predict)
            run_actx_module radio_predict
            ;;
        radio_blackbody_figures)
            run_actx_module radio_blackbody_figures
            ;;
        radio_cost)
            run_actx_module radio_cost
            ;;
        radio_declination)
            run_actx_module radio_declination
            ;;
        radio_cost_figures)
            run_actx_module radio_cost_figures
            ;;
        radio_scatter_data)
            run_actx_module radio_scatter_data
            ;;
        radio_scatter_rebuild)
            run_actx_module radio_scatter_data --rebuild
            ;;
        radio_scatter)
            run_actx_module radio_scatter
            ;;
        radio_dilation_data)
            run_actx_module radio_dilation_data
            ;;
        radio_dilation_rebuild)
            run_actx_module radio_dilation_data --rebuild
            ;;
        radio_dilation_offsets)
            run_actx_module radio_dilation_offsets
            ;;
        radio_dilation)
            run_actx_module radio_dilation
            ;;
        radio_dilation_cv)
            run_actx_module radio_dilation_cv
            ;;
        radio_dilation_bound)
            run_actx_module radio_dilation_bound
            ;;
        radio_scatter_figures)
            run_actx_module radio_scatter_figures
            ;;
        radio_spectrum_data)
            run_actx_module radio_spectrum_data
            ;;
        radio_spectrum_rebuild)
            run_actx_module radio_spectrum_data --rebuild
            ;;
        radio_spectrum)
            run_actx_module radio_spectrum
            ;;
        radio_fainter)
            run_actx_module radio_fainter
            ;;
        radio_fainter_rotations)
            run_actx_module radio_fainter --rotations
            ;;
        radio_spectral_sites)
            run_actx_module radio_spectral_sites
            ;;
        radio_mask_overlap)
            run_actx_module radio_mask_overlap
            ;;
        radio_spectral_bins)
            run_actx_module radio_spectral_bins
            ;;
        radio_spectrum_figures)
            run_actx_module radio_spectrum_figures
            ;;
        radio_gradient_data)
            run_actx_module radio_gradient_data
            ;;
        radio_gradient_rebuild)
            run_actx_module radio_gradient_data --rebuild
            ;;
        radio_gradient)
            run_actx_module radio_gradient
            ;;
        radio_mosaic)
            run_actx_module radio_mosaic
            ;;
        radio_pointing)
            run_actx_module radio_pointing
            ;;
        radio_parity)
            run_actx_module radio_parity
            ;;
        radio_gradient_figures)
            run_actx_module radio_gradient_figures
            ;;
        radio_mirror)
            run_actx_module radio_mirror
            ;;
        radio_mirror_checks)
            run_actx_module radio_mirror_checks
            ;;
        radio_mirror_figures)
            run_actx_module radio_mirror_figures
            ;;
        racs_inputs)
            run_actx_module racs_inputs
            ;;
        racs_data)
            run_actx_module racs_data
            ;;
        racs_rebuild)
            run_actx_module racs_data --rebuild
            ;;
        racs_compare)
            run_actx_module racs_compare
            ;;
        racs_transfer_data)
            run_actx_module racs_transfer_data
            ;;
        racs_transfer_rebuild)
            run_actx_module racs_transfer_data --rebuild
            ;;
        racs_transfer)
            run_actx_module racs_transfer
            ;;
        racs_figures)
            run_actx_module racs_figures
            ;;
        radio_act_phase)
            run_actx_module radio_act_phase
            ;;
        radio_act_relabel)
            run_actx_module radio_act_relabel
            ;;
        radio_act_inverse)
            run_actx_module radio_act_inverse
            ;;
        radio_act_identity)
            run_actx_module radio_act_identity
            ;;
        radio_act_phase_figures)
            run_actx_module radio_act_phase_figures
            ;;
        radio_act_transfer)
            run_actx_module radio_act_transfer
            ;;
        radio_act_transfer_figures)
            run_actx_module radio_act_transfer_figures
            ;;
        radio_act_projection)
            run_actx_module radio_act_projection
            ;;
        racs_second)
            run_actx_module racs_second
            ;;
        racs_epochs_data)
            run_actx_module racs_epochs_data
            ;;
        racs_epochs_rebuild)
            run_actx_module racs_epochs_data --rebuild
            ;;
        racs_epochs)
            run_actx_module racs_epochs
            ;;
        racs_epochs_checks)
            run_actx_module racs_epochs_checks
            ;;
        spt_inputs)
            run_actx_module spt_inputs
            ;;
        spt_release)
            run_actx_module spt_release
            ;;
        racs_spt)
            run_actx_module racs_spt
            ;;
        racs_epochs_figures)
            run_actx_module racs_epochs_figures
            ;;
        racs_increment)
            run_actx_module racs_increment
            ;;
        racs_ablation)
            run_actx_module racs_ablation
            ;;
        racs_increment_figures)
            run_actx_module racs_increment_figures
            ;;
        racs_dispersion)
            run_actx_module racs_dispersion
            ;;
        racs_dispersion_noise)
            run_actx_module racs_dispersion_noise
            ;;
        racs_dispersion_figures)
            run_actx_module racs_dispersion_figures
            ;;
        racs_broadening)
            run_actx_module racs_broadening
            ;;
        racs_broadening_transfer)
            run_actx_module racs_broadening_transfer
            ;;
        racs_broadening_sim)
            run_actx_module racs_broadening_sim
            ;;
        racs_broadening_figures)
            run_actx_module racs_broadening_figures
            ;;
        racs_field_moment)
            run_actx_module racs_field_moment
            ;;
        racs_field_moment_sim)
            run_actx_module racs_field_moment_sim
            ;;
        racs_field_moment_figures)
            run_actx_module racs_field_moment_figures
            ;;
        racs_survivor_data)
            run_actx_module racs_survivor_data
            ;;
        racs_survivor_rebuild)
            run_actx_module racs_survivor_data --rebuild
            ;;
        racs_survivor)
            run_actx_module racs_survivor
            ;;
        racs_survivor_spectrum)
            run_actx_module racs_survivor_spectrum
            ;;
        racs_survivor_score)
            run_actx_module racs_survivor_score
            ;;
        racs_survivor_pivot)
            run_actx_module racs_survivor_pivot
            ;;
        racs_survivor_figures)
            run_actx_module racs_survivor_figures
            ;;
        racs_survivor_predict)
            run_actx_module racs_survivor_predict
            ;;
        racs_survivor_score_fields)
            run_actx_module racs_survivor_score_fields
            ;;
        racs_survivor_predict_figures)
            run_actx_module racs_survivor_predict_figures
            ;;
        racs_modes)
            run_actx_module racs_modes
            ;;
        racs_modes_data)
            run_actx_module racs_modes_data
            ;;
        racs_modes_rebuild)
            run_actx_module racs_modes_data --rebuild
            ;;
        racs_modes_fit)
            run_actx_module racs_modes_fit
            ;;
        racs_modes_figures)
            run_actx_module racs_modes_figures
            ;;
        racs_mode_transfer)
            run_actx_module racs_mode_transfer
            ;;
        racs_mode_ratio)
            run_actx_module racs_mode_ratio
            ;;
        racs_mode_transfer_figures)
            run_actx_module racs_mode_transfer_figures
            ;;
        racs_resolved_data)
            run_actx_module racs_resolved_data
            ;;
        racs_resolved_rebuild)
            run_actx_module racs_resolved_data --rebuild
            ;;
        racs_resolved)
            run_actx_module racs_resolved
            ;;
        racs_resolved_transfer)
            run_actx_module racs_resolved_transfer
            ;;
        racs_resolution_balance)
            run_actx_module racs_resolution_balance
            ;;
        racs_resolved_figures)
            run_actx_module racs_resolved_figures
            ;;
        racs_resolution_cells)
            run_actx_module racs_resolution_cells
            ;;
        racs_resolution_figures)
            run_actx_module racs_resolution_figures
            ;;
        racs_mid)
            run_actx_module racs_mid
            ;;
        racs_mid_sample)
            run_actx_module racs_mid_sample
            ;;
        racs_mid_replication)
            run_actx_module racs_mid_replication
            ;;
        racs_mid_figures)
            run_actx_module racs_mid_figures
            ;;
        racs_mid_odds)
            run_actx_module racs_mid_odds
            ;;
        racs_mid_odds_figures)
            run_actx_module racs_mid_odds_figures
            ;;
        racs_boundary_radio)
            run_actx_module racs_boundary_radio
            ;;
        racs_boundary)
            run_actx_module racs_boundary
            ;;
        racs_boundary_forecast)
            run_actx_module racs_boundary_forecast
            ;;
        racs_boundary_figures)
            run_actx_module racs_boundary_figures
            ;;
        racs_width_transfer)
            run_actx_module racs_width_transfer
            ;;
        racs_width_transfer_figures)
            run_actx_module racs_width_transfer_figures
            ;;
        at20_inputs)
            run_actx_module at20_inputs
            ;;
        racs_at20_sample)
            run_actx_module racs_at20_sample
            ;;
        racs_at20)
            run_actx_module racs_at20
            ;;
        racs_at20_figures)
            run_actx_module racs_at20_figures
            ;;
        racs_pair_data)
            run_actx_module racs_pair_data
            ;;
        racs_pair_geometry)
            run_actx_module racs_pair_geometry
            ;;
        racs_pair_sensitivity)
            run_actx_module racs_pair_sensitivity
            ;;
        racs_pair_axes)
            run_actx_module racs_pair_axes
            ;;
        racs_pair_geometry_figures)
            run_actx_module racs_pair_geometry_figures
            ;;
        racs_tile_sample)
            run_actx_module racs_tile_sample
            ;;
        racs_tile_axes)
            run_actx_module racs_tile_axes
            ;;
        racs_tile_controls)
            run_actx_module racs_tile_controls
            ;;
        racs_tile_axes_figures)
            run_actx_module racs_tile_axes_figures
            ;;
        racs_axis_split)
            run_actx_module racs_axis_split
            ;;
        racs_axis_split_regions)
            run_actx_module racs_axis_split_regions
            ;;
        racs_axis_window)
            run_actx_module racs_axis_window
            ;;
        racs_axis_sky)
            run_actx_module racs_axis_sky
            ;;
        racs_axis_split_figures)
            run_actx_module racs_axis_split_figures
            ;;
        racs_shape_input)
            run_actx_module racs_shape_input
            ;;
        racs_repeat_sample)
            run_actx_module racs_repeat_sample
            ;;
        racs_repeat_axes)
            run_actx_module racs_repeat_axes
            ;;
        racs_repeat_exchange)
            run_actx_module racs_repeat_exchange
            ;;
        racs_repeat_figures)
            run_actx_module racs_repeat_figures
            ;;
        racs_repeat_center)
            run_actx_module racs_repeat_center
            ;;
        racs_repeat_act)
            run_actx_module racs_repeat_act
            ;;
        racs_repeat_controls)
            run_actx_module racs_repeat_controls
            ;;
        racs_repeat_act_figures)
            run_actx_module racs_repeat_act_figures
            ;;
        racs_anisotropy)
            run_actx_module racs_anisotropy
            ;;
        racs_rotation)
            run_actx_module racs_rotation
            ;;
        racs_rotation_checks)
            run_actx_module racs_rotation_checks
            ;;
        racs_rotation_bootstrap)
            run_actx_module racs_rotation_bootstrap
            ;;
        racs_anisotropy_figures)
            run_actx_module racs_anisotropy_figures
            ;;
        racs_peak_data)
            run_actx_module racs_peak_data
            ;;
        racs_peak_forecast)
            run_actx_module racs_peak_forecast
            ;;
        racs_peak_checks)
            run_actx_module racs_peak_checks
            ;;
        racs_peak_restrictions)
            run_actx_module racs_peak_restrictions
            ;;
        racs_peak_figures)
            run_actx_module racs_peak_figures
            ;;
        racs_peak_bands)
            run_actx_module racs_peak_bands
            ;;
        racs_peak_surface)
            run_actx_module racs_peak_surface
            ;;
        racs_peak_legacy)
            run_actx_module racs_peak_legacy
            ;;
        racs_peak_transfer)
            run_actx_module racs_peak_transfer
            ;;
        racs_peak_band_figures)
            run_actx_module racs_peak_band_figures
            ;;
        racs_gaussian)
            run_actx_module racs_gaussian
            ;;
        racs_gaussian_refit)
            run_actx_module racs_gaussian_refit
            ;;
        racs_gaussian_retry)
            run_actx_module racs_gaussian_retry
            ;;
        racs_gaussian_envelope)
            run_actx_module racs_gaussian_envelope
            ;;
        racs_gaussian_figures)
            run_actx_module racs_gaussian_figures
            ;;
        racs_prediction_noise)
            run_actx_module racs_prediction_noise
            ;;
        racs_noise_population)
            run_actx_module racs_noise_population
            ;;
        racs_noise_forecast)
            run_actx_module racs_noise_forecast
            ;;
        racs_noise_weights)
            run_actx_module racs_noise_weights
            ;;
        racs_noise_gpu)
            run_actx_module racs_noise_gpu
            ;;
        racs_noise_figures)
            run_actx_module racs_noise_figures
            ;;
        racs_affine_sample)
            run_actx_module racs_affine_sample
            ;;
        racs_affine)
            run_actx_module racs_affine
            ;;
        racs_affine_forecast)
            run_actx_module racs_affine_forecast
            ;;
        racs_affine_calibration)
            run_actx_module racs_affine_calibration
            ;;
        racs_affine_figures)
            run_actx_module racs_affine_figures
            ;;
        act_filter_native)
            run_actx_module act_filter_native
            ;;
        act_filter)
            run_actx_module act_filter
            ;;
        act_filter_response)
            run_actx_module act_filter_response
            ;;
        act_filter_figures)
            run_actx_module act_filter_figures
            ;;
        act_filter_band_kernel)
            run_actx_module act_filter_band_kernel
            ;;
        act_filter_band)
            run_actx_module act_filter_band
            ;;
        act_filter_strips)
            run_actx_module act_filter_strips
            ;;
        act_filter_signed)
            run_actx_module act_filter_signed
            ;;
        act_filter_phase)
            run_actx_module act_filter_phase
            ;;
        act_filter_band_figures)
            run_actx_module act_filter_band_figures
            ;;
        act_filter_alias)
            run_actx_module act_filter_alias
            ;;
        act_filter_alias_spacing)
            run_actx_module act_filter_alias_spacing
            ;;
        act_filter_alias_power)
            run_actx_module act_filter_alias_power
            ;;
        act_filter_translate)
            run_actx_module act_filter_translate
            ;;
        act_filter_translate_score)
            run_actx_module act_filter_translate_score
            ;;
        act_filter_alias_figures)
            run_actx_module act_filter_alias_figures
            ;;
        act_filter_paper)
            run_actx_module papers act_filter_paper
            ;;
        radio_scales_sums)
            run_actx_module radio_scales_sums
            ;;
        radio_scales)
            run_actx_module radio_scales
            ;;
        radio_retained)
            run_actx_module radio_retained
            ;;
        radio_scales_figures)
            run_actx_module radio_scales_figures
            ;;
        radio_scales_audit)
            run_actx_module radio_scales_audit
            ;;
        radio_veto_paper)
            run_actx_module papers radio_veto_paper
            ;;
        radio_symmetric_sums)
            run_actx_module radio_symmetric_sums
            ;;
        radio_symmetric)
            run_actx_module radio_symmetric
            ;;
        radio_symmetric_figures)
            run_actx_module radio_symmetric_figures
            ;;
        act_filter_envelope)
            run_actx_module act_filter_envelope
            ;;
        act_filter_robust)
            run_actx_module act_filter_robust
            ;;
        act_filter_robust_signal)
            run_actx_module act_filter_robust_signal
            ;;
        act_filter_robust_figures)
            run_actx_module act_filter_robust_figures
            ;;
        act_filter_robust_gap)
            run_actx_module act_filter_robust_gap
            ;;
        act_filter_stack_kernel)
            run_actx_module act_filter_stack_kernel
            ;;
        act_filter_stack)
            run_actx_module act_filter_stack
            ;;
        act_filter_stack_delete)
            run_actx_module act_filter_stack_delete
            ;;
        act_filter_stack_signal)
            run_actx_module act_filter_stack_signal
            ;;
        act_filter_tail)
            run_actx_module act_filter_tail
            ;;
        act_filter_tail_transform)
            run_actx_module act_filter_tail_transform
            ;;
        act_filter_tail_bands)
            run_actx_module act_filter_tail_bands
            ;;
        act_filter_tail_smooth)
            run_actx_module act_filter_tail_smooth
            ;;
        act_filter_tail_sharp)
            run_actx_module act_filter_tail_sharp
            ;;
        act_filter_stack_figures)
            run_actx_module act_filter_stack_figures
            ;;
        act_filter_interpolation)
            run_actx_module act_filter_interpolation
            ;;
        act_filter_rowcheck)
            run_actx_module act_filter_rowcheck
            ;;
        act_filter_precision_kernel)
            run_actx_module act_filter_precision_kernel
            ;;
        act_filter_precision_band)
            run_actx_module act_filter_precision_band
            ;;
        act_filter_precision_audit)
            run_actx_module act_filter_precision_audit
            ;;
        act_filter_precision_carrier)
            run_actx_module act_filter_precision_carrier
            ;;
        act_filter_precision_local)
            run_actx_module act_filter_precision_local
            ;;
        act_filter_precision_figures)
            run_actx_module act_filter_precision_figures
            ;;
        radio_central_sums)
            run_actx_module radio_central_sums
            ;;
        radio_central)
            run_actx_module radio_central
            ;;
        radio_central_figures)
            run_actx_module radio_central_figures
            ;;
        radio_transport)
            run_actx_module radio_transport
            ;;
        radio_transport_audit)
            run_actx_module radio_transport_audit
            ;;
        radio_transport_figures)
            run_actx_module radio_transport_figures
            ;;
        radio_marks_sums)
            run_actx_module radio_marks_sums
            ;;
        radio_marks)
            run_actx_module radio_marks
            ;;
        radio_marks_shape)
            run_actx_module radio_marks_shape
            ;;
        radio_marks_figures)
            run_actx_module radio_marks_figures
            ;;
        radio_populations_sums)
            run_actx_module radio_populations_sums
            ;;
        radio_populations)
            run_actx_module radio_populations
            ;;
        radio_populations_coincident)
            run_actx_module radio_populations_coincident
            ;;
        radio_populations_figures)
            run_actx_module radio_populations_figures
            ;;
        radio_incidence)
            run_actx_module radio_incidence
            ;;
        radio_incidence_offsets_sums)
            run_actx_module radio_incidence_offsets_sums
            ;;
        radio_incidence_offsets)
            run_actx_module radio_incidence_offsets
            ;;
        radio_incidence_depth)
            run_actx_module radio_incidence_depth
            ;;
        radio_incidence_figures)
            run_actx_module radio_incidence_figures
            ;;
        radio_completeness_sums)
            run_actx_module radio_completeness_sums
            ;;
        radio_completeness)
            run_actx_module radio_completeness
            ;;
        radio_completeness_levels)
            run_actx_module radio_completeness_levels
            ;;
        radio_completeness_figures)
            run_actx_module radio_completeness_figures
            ;;
        radio_redistribution)
            run_actx_module radio_redistribution
            ;;
        radio_redistribution_figures)
            run_actx_module radio_redistribution_figures
            ;;
        radio_increment)
            run_actx_module radio_increment
            ;;
        radio_increment_figures)
            run_actx_module radio_increment_figures
            ;;
        radio_tail)
            run_actx_module radio_tail
            ;;
        radio_tail_figures)
            run_actx_module radio_tail_figures
            ;;
        tail_lensing_sums)
            run_actx_module tail_lensing_sums
            ;;
        tail_lensing)
            run_actx_module tail_lensing
            ;;
        tail_lensing_figures)
            run_actx_module tail_lensing_figures
            ;;
        tail_shape_sums)
            run_actx_module tail_shape_sums
            ;;
        tail_shape_simulation)
            run_actx_module tail_shape_simulation
            ;;
        tail_shape)
            run_actx_module tail_shape
            ;;
        tail_shape_figures)
            run_actx_module tail_shape_figures
            ;;
        tail_regions)
            run_actx_module tail_regions
            ;;
        tail_signs)
            run_actx_module tail_signs
            ;;
        tail_regions_figures)
            run_actx_module tail_regions_figures
            ;;
        tail_window)
            run_actx_module tail_window
            ;;
        tail_window_sums)
            run_actx_module tail_window_sums
            ;;
        tail_window_test)
            run_actx_module tail_window_test
            ;;
        tail_window_figures)
            run_actx_module tail_window_figures
            ;;
        tail_scale)
            run_actx_module tail_scale
            ;;
        tail_transfer_bands)
            run_actx_module tail_transfer_bands
            ;;
        tail_transfer_sums)
            run_actx_module tail_transfer_sums
            ;;
        tail_transfer)
            run_actx_module tail_transfer
            ;;
        tail_transfer_figures)
            run_actx_module tail_transfer_figures
            ;;
        tail_matched_sums)
            run_actx_module tail_matched_sums
            ;;
        tail_matched)
            run_actx_module tail_matched
            ;;
        tail_matched_figures)
            run_actx_module tail_matched_figures
            ;;
        tail_composition)
            run_actx_module tail_composition
            ;;
        completeness_paper)
            run_actx_module papers completeness_paper
            ;;
        lrg_parent_sums)
            run_actx_module lrg_parent_sums
            ;;
        lrg_parent)
            run_actx_module lrg_parent
            ;;
        lrg_cells)
            run_actx_module lrg_cells
            ;;
        measurement_check)
            run_actx_module measurement_check
            ;;
        lrg_parent_figures)
            run_actx_module lrg_parent_figures
            ;;
        lrg_alignment_sums)
            run_actx_module lrg_alignment_sums
            ;;
        lrg_alignment)
            run_actx_module lrg_alignment
            ;;
        lrg_alignment_figures)
            run_actx_module lrg_alignment_figures
            ;;
        lrg_xray_sums)
            run_actx_module lrg_xray_sums
            ;;
        lrg_xray)
            run_actx_module lrg_xray
            ;;
        lrg_xray_figures)
            run_actx_module lrg_xray_figures
            ;;
        lrg_relative)
            run_actx_module lrg_relative
            ;;
        lrg_relative_figures)
            run_actx_module lrg_relative_figures
            ;;
        lrg_orbit_sums)
            run_actx_module lrg_orbit_sums
            ;;
        lrg_orbit)
            run_actx_module lrg_orbit
            ;;
        lrg_orbit_figures)
            run_actx_module lrg_orbit_figures
            ;;
        lrg_forecast)
            run_actx_module lrg_forecast
            ;;
        lrg_forecast_figures)
            run_actx_module lrg_forecast_figures
            ;;
        lrg_amplitude)
            run_actx_module lrg_amplitude
            ;;
        lrg_amplitude_figures)
            run_actx_module lrg_amplitude_figures
            ;;
        lrg_spectral_sums)
            run_actx_module lrg_spectral_sums
            ;;
        lrg_spectral)
            run_actx_module lrg_spectral
            ;;
        lrg_redshift)
            run_actx_module lrg_redshift
            ;;
        lrg_example)
            run_actx_module lrg_example
            ;;
        lrg_boss_sums)
            run_actx_module lrg_boss_sums
            ;;
        lrg_boss)
            run_actx_module lrg_boss
            ;;
        lrg_boss_pairs)
            run_actx_module lrg_boss_pairs
            ;;
        paper_figures)
            run_actx_module paper_figures
            ;;
        act_handout)
            run_actx_module papers act_handout
            ;;
        talk)
            run_actx_module talk
            ;;
        width_figures)
            run_actx_module width_figures
            ;;
        width_union)
            run_actx_module width_union_stats
            ;;
        width_xray)
            run_actx_module width_xray_stats
            ;;
        companion_width)
            run_actx_module width_stats
            ;;
        cluster_partition)
            run_actx_module cluster_contributions
            run_actx_module cluster_partition_figure
            ;;
        coherence_figures)
            run_actx_module coherence_figures
            ;;
        companion)
            run_actx_module companion
            ;;
        coherence)
            run_actx_module coherence_stats
            ;;
        thinning)
            run_actx_module thin_stats
            run_actx_module thin_figure
            ;;
        alias_slice)
            run_actx_module alias_slice
            ;;
        cmass_sky)
            run_actx_module cmass_sky
            ;;
        cmass_projection)
            run_actx_module cmass_projection_sim
            run_actx_module cmass_projection_stats
            ;;
        cmass_prediction)
            run_actx_module cmass_stats
            ;;
        weight_transfer)
            run_actx_module transfer_stats
            run_actx_module transfer_figure
            ;;
        depth_contrast)
            run_actx_module depth_contrast
            ;;
        random_lensing)
            run_actx_module random_lensing_stats
            ;;
        completeness_figures)
            run_actx_module completeness_figures
            ;;
        foreground_pairs)
            run_actx_module foreground_stats
            run_actx_module foreground_depth
            ;;
        selection_optical)
            run_actx_module selection_optical
            ;;
        selection_planck)
            run_actx_module selection_planck_stats
            ;;
        dipole_diagnostics)
            run_actx_module dipole_diagnostics
            run_actx_module dipole_mass_stats
            run_actx_module dipole_weights
            ;;
        dipole_resume)
            run_actx_module gradient_stats
            run_actx_module gradient_resume --workers 4
            run_actx_module shift_stream --workers 4
            ;;
        plots)
            run_actx_module figures
            run_actx_module stress_figures
            run_actx_module photon_figures
            run_actx_module bridge_figures
            run_actx_module window_figures
            run_actx_module edge_figures
            run_actx_module aperture_figures
            run_actx_module rank_figures
            run_actx_module planck_figures
            ;;
        offline)
            for s in tests maps primary closure pairs photons higher bridges catalog_model window outer neighbors radius mark_maps mark_tests members optical_index angular source_masks redshift line_of_sight background membership_edge edge_marks joint_thresholds first_aperture redistribution constrained transferred spectral exact_count balance tracers scales tomography zframe conditional planck transfer_sky tracer_ratio pair_covariance proximity dual_graph redshift_space repeat selection_stress selection_mc clustered signed_weights signed_test blackbody ilc_cal ilc_stack ilc_bounds ilc_window ilc_inject plots; do reproduce_stage "$s"; done
            ;;
        *) printf 'Unknown stage %s\n' "$stage" >&2; return 2 ;;
    esac
}
if (($# == 0)); then set -- offline; fi
for arg in "$@"; do reproduce_stage "$arg"; done
