function config = defaultConfig()
%DEFAULTCONFIG Create the default SignalAlign configuration structure.
%
% config = signalalign.defaultConfig() returns a structure containing the
% default parameters used by the SignalAlign alignment workflow.
%
% The configuration structure defines the main settings used by the toolbox:
%
%   1. General input/output and diagnostic options
%   2. Peak detection preprocessing
%   3. Peak detection parameters
%   4. Anchor candidate selection
%   5. Reference selection and affine prewarp geometry
%   6. Affine candidate screening, safety checks and rescue options
%   7. Cohort-wide selection of the NPTW regularization parameter
%   8. NPTW refinement options
%   9. Identity competition options
%
% SignalAlign follows a two-stage alignment strategy. The affine prewarp
% stage provides a constrained global initialization based on a selected
% reference signal, fixed anchor peaks and geometric restrictions. The NPTW
% stage then performs a local non-parametric refinement whose smoothness is
% controlled by the regularization parameter λ2.
%
% The default configuration provides a stable starting point
% for routine use. In many examples, only config.input_file and
% config.output_folder need to be modified.
%
% Output:
%   config - Configuration structure used by signalalign.runTwoStageAlignment.
%
% See also:
%   signalalign.runTwoStageAlignment

%% General input/output options

config.input_file = '';
config.output_folder = fullfile('results', 'default_run');

config.verbose = true;
config.debug = false;

config.show_plots = true;

% Advanced diagnostic figures. The standard pipeline displays only the
% raw/affine/final curve and map overviews when config.show_plots is true.
% These additional figures are disabled by default and are generated only
% when both config.show_plots and config.diagnostics.enable are true.
config.diagnostics.enable = false;
config.diagnostics.show_lambda_selection = false;
config.diagnostics.show_identity_competition = false;

%% Peak detection preprocessing

config.anchor.preprocessing.enable = true;

config.anchor.preprocessing.baseline_correction_enable = true;
config.anchor.preprocessing.baseline_method = "movmedian";
config.anchor.preprocessing.baseline_window = 301;

config.anchor.preprocessing.rectify_enable = true;
config.anchor.preprocessing.lower_percentile = 5;

config.anchor.preprocessing.smoothing_enable = true;
config.anchor.preprocessing.smoothing_method = "movmean";
config.anchor.preprocessing.smooth_window = 7;

% Optional Savitzky-Golay settings. These are only used when the smoothing
% method is set accordingly by downstream preprocessing code.
config.anchor.preprocessing.sgolay_order = 3;
config.anchor.preprocessing.sgolay_min_window = 15;
config.anchor.preprocessing.sgolay_window_factor = 2.0;

%% Peak detection

config.anchor.min_peak_prominence_rel = 0.005;
config.anchor.min_peak_distance = 10;
config.anchor.min_peak_width = 2;

%% Anchor candidate selection

config.anchor.candidate_policy = "prominent_edge";

config.anchor.candidate_pool_size_early = 12;
config.anchor.candidate_pool_size_late  = 12;

config.anchor.n_early_peaks = 4;
config.anchor.n_late_peaks  = 4;

config.anchor.early_candidate_max_idx_fraction = 0.55;
config.anchor.late_candidate_min_idx_fraction  = 0.45;

config.anchor.candidate_temporal_stratification_enable = false;
config.anchor.candidate_temporal_stratification_bins = 4;

% Candidate filtering.
config.anchor.candidate_min_prominence_rel_to_max = 0.01;
config.anchor.candidate_min_width = 4;

% Edge handling for anchor candidates.
% Valid modes are expected to include: "none", "signal", "peak_range".
config.anchor.ignore_edge_mode = "signal";
config.anchor.ignore_edge_fraction = 0.02;

% Candidate ranking.
config.anchor.candidate_score_prominence_weight = 1.0;
config.anchor.candidate_score_edge_weight = 0.25;

% Minimum allowed local warp slope.
config.anchor.min_warp_slope = 1e-6;

%% Reference selection and affine prewarp geometry

config.geometry.verbose = false;

config.geometry.n_training_samples = 20;
config.geometry.n_reference_candidates = 12;

config.geometry.n_ref_blocks = 12;
config.geometry.n_eval_blocks = 12;

config.geometry.min_ref_anchor_separation = [];
config.geometry.min_ref_anchor_separation_fraction = 0.25;

config.geometry.min_affine_slope_absolute = 0.40;
config.geometry.max_affine_slope_absolute = 2.50;

config.geometry.max_anchor_shift_fraction = 0.45;

config.geometry.bad_block_nrmse_threshold = 1.50;
config.geometry.max_bad_block_fraction = 0.40;

config.geometry.slope_band_quantile_low = 0.25;
config.geometry.slope_band_quantile_high = 0.75;
config.geometry.slope_band_iqr_factor = 1.50;

%% Anchor consensus

config.geometry.anchor_consensus_enable = true;
config.geometry.anchor_consensus_tol_fraction = 0.03;
config.geometry.anchor_consensus_min_tol = 80;
config.geometry.anchor_consensus_use_in_sorting = true;

%% Cohort-geometry reference-anchor pair selection

% "cohort_geometry" evaluates all valid early/late candidate combinations
% using affine-prewarp stability, cohort activity-ridge coherence and
% active-domain coverage. "legacy" preserves the previous ranking.
config.geometry.reference_anchor_pair_selection_method = "cohort_geometry";

% Non-saturated activity-profile construction.
config.geometry.cohort_geometry_activity_baseline_fraction = 0.03;
config.geometry.cohort_geometry_activity_smooth_fraction = 0.003;
config.geometry.cohort_geometry_activity_scale_percentile = 90;

% Active-domain and consensus-ridge estimation.
config.geometry.cohort_geometry_active_mass_limits = [0.01 0.99];
config.geometry.cohort_geometry_ridge_min_prominence_relative = 0.05;
config.geometry.cohort_geometry_ridge_spacing_divisor = 30;
config.geometry.cohort_geometry_ridge_min_half_width = 8;

%% Identity candidate screening

config.geometry.identity_candidate_max_global_nrmse = 0.60;
config.geometry.identity_candidate_min_global_corr = 0.80;
config.geometry.identity_candidate_max_block_nrmse = 1.20;

%% Identity safety during affine prewarp selection

config.geometry.identity_safety_enable = true;

config.geometry.identity_safety_logic = 'either';
config.geometry.identity_safety_nrmse_factor = 1.00;
config.geometry.identity_safety_corr_drop = 0.00;

config.geometry.identity_safety_max_global_nrmse = 0.45;
config.geometry.identity_safety_min_global_corr = 0.90;
config.geometry.identity_safety_max_block_nrmse = 1.00;

%% Soft affine candidate selection

config.geometry.soft_selection_enable = true;
config.geometry.soft_generate_absolute_band_only = true;

config.geometry.soft_weight_block_nrmse = 1.00;
config.geometry.soft_weight_global_nrmse = 0.35;

config.geometry.soft_penalty_slope_band = 0.10;
config.geometry.soft_penalty_max_shift = 0.10;
config.geometry.soft_penalty_bad_blocks = 0.25;
config.geometry.soft_penalty_worse_than_identity = 0.25;

config.geometry.soft_accept_nrmse_factor_vs_identity = 0.98;
config.geometry.soft_accept_corr_gain_vs_identity = 0.005;
config.geometry.soft_accept_block_factor_vs_identity = 0.90;

config.geometry.soft_accept_nrmse_factor_vs_legacy = 0.98;
config.geometry.soft_accept_corr_gain_vs_legacy = 0.005;
config.geometry.soft_accept_block_factor_vs_legacy = 0.90;

%% Affine rescue search

config.geometry.rescue_enable = true;
config.geometry.rescue_apply  = true;

config.geometry.rescue_bad_identity_corr_threshold  = 0.80;
config.geometry.rescue_bad_identity_nrmse_threshold = 0.60;

config.geometry.rescue_n_ref_late_candidates = 4;

config.geometry.rescue_min_ref_late_fraction = 0.35;
config.geometry.rescue_max_ref_late_fraction = 0.85;

config.geometry.rescue_min_ref_anchor_separation = 300;

config.geometry.rescue_accept_corr_gain = 0.05;
config.geometry.rescue_accept_nrmse_factor = 0.90;

%% Early-rescue diagnostics

% Diagnostic only by default. These settings allow early-anchor rescue
% candidates to be evaluated without modifying the selected affine warp.
config.geometry.early_rescue_enable = true;
config.geometry.early_rescue_apply  = false;

config.geometry.early_rescue_n_ref_candidates = 3;

config.geometry.early_rescue_min_ref_fraction = 0.05;
config.geometry.early_rescue_max_ref_fraction = 0.45;

config.geometry.early_rescue_min_ref_anchor_separation = 300;

config.geometry.early_rescue_accept_corr_gain = 0.05;
config.geometry.early_rescue_accept_nrmse_factor = 0.90;

%% Cohort-wide λ2 selection

% By default, SignalAlign selects one global λ2 from a cohort-wide
% sweep. Set enable to false to bypass the sweep and use config.nptw.lambda2
% directly for reproducibility, debugging or advanced manual control. The
% statistical options below are consumed by the cohort-geometry selector.
config.lambda_selection.enable = true;
config.lambda_selection.lambda_values = logspace(-4, 7, 12);
config.lambda_selection.alpha = 0.05;
config.lambda_selection.n_bootstrap = 3000;
config.lambda_selection.random_seed = 1;

%% NPTW refinement

% Manual value used only when config.lambda_selection.enable is false.
config.nptw.lambda2 = 10;

config.nptw.max_it = 200;
config.nptw.tol_rel_rms = 1e-6;
config.nptw.max_step = 5;
config.nptw.damping = true;

%% Identity competition after NPTW refinement

config.identity_competition.enable = true;
config.identity_competition.n_alternatives = 2;

end