function [w, info] = nptw(x, y, lambda2, opts)
%NPTW Non-parametric time warping with second-difference regularization.
%
% [w, info] = signalalign.nptw(x, y, lambda2, opts) estimates a smooth
% non-parametric warping function between a reference signal and a sample
% signal.
%
% This function implements the low-level NPTW optimization routine used by
% SignalAlign. It estimates a warp w(t) that maps each sample-time index t
% onto a reference-time index w(t), so that the reference signal evaluated
% at the warped locations, x(w(t)), approximates the sample signal y(t).
%
% In the SignalAlign pipeline:
%
%   x = reference chromatogram
%   y = sample chromatogram to be aligned
%
% The estimated warp is later used by signalalign.apply_inverse_warp to
% place the sample chromatogram onto the reference grid.
%
% This function only performs the NPTW optimization. Higher-level workflow
% decisions, such as affine prewarping, λ2 selection, final
% acceptance/rejection and diagnostic reporting, are handled outside this
% function.
%
% Optimization problem:
%
% At each iteration, a Gauss-Newton approximation is used to minimize
%
%   sum_t data_weights(t) * [ y(t) - x(w(t)) ]^2
%   +
%   lambda2 * || D2 * (w - w0_reg) ||^2
%
% where:
%
%   D2      - second-difference operator
%   w0      - initial warp used to start the optimization
%   w0_reg  - warp around which the second-difference regularization is
%             centered
%
% The regularization term penalizes the curvature of w relative to w0_reg.
% Therefore, the code regularizes D2*(w - w0_reg), not simply D2*w, except
% in the special case where w0_reg is zero.
%
% In the current SignalAlign workflow, opts.w0 is typically the affine
% prewarp obtained from the global initialization stage, whereas opts.w0_reg
% may be set to the identity grid. In that case, NPTW starts from the affine
% prewarp but the curvature penalty favours locally smooth deformations
% relative to identity.
%
% Inputs:
%   x       - Reference signal.
%
%   y       - Sample signal to be aligned.
%
%   lambda2 - Strength of the second-difference regularization. Larger
%             values penalize warp curvature more strongly and produce
%             smoother local deformations.
%
%   opts    - Optional configuration structure.
%
% Optional fields in opts:
%   opts.w0           Initial warp. Default: identity.
%   opts.w0_reg       Regularization centre. Default: opts.w0.
%   opts.max_it       Maximum number of Gauss-Newton iterations.
%                     Default: 200.
%   opts.tol_rel_rms  Relative RMS-change tolerance. Default: 1e-6.
%   opts.max_step     Maximum absolute warp update per iteration.
%                     Default: 5.
%   opts.damping      Use line-search damping. Default: true.
%   opts.w_min        Lower bound for the warp. Default: 1.
%   opts.w_max        Upper bound for the warp. Default: signal length.
%   opts.verbose      Print non-convergence message. Default: false.
%   opts.data_weights Non-negative weights for the data term. Default:
%                     ones.
%
% Outputs:
%   w    - Estimated warp.
%
%   info - Structure containing the RMS trace, step norm, number of
%          iterations, convergence flag and exit flag.
%
% Exit flags:
%    1   Converged by relative RMS-change criterion.
%    0   Reached max_it without convergence.
%   -1   Too few valid points.
%   -2   Non-finite Newton/Gauss-Newton update.
%
% See also:
%   signalalign.runNPTWStage, signalalign.apply_inverse_warp,
%   signalalign.interpol

if nargin < 4 || isempty(opts)
    opts = struct();
end

%% Ensure column vectors and equal length

x = x(:);
y = y(:);

% Work on the longest input length. The shorter signal is padded with NaN.
% NaNs are later ignored through the finite-value checks.
m = max(length(x), length(y));

if length(x) < m
    x(end+1:m) = NaN;
end

if length(y) < m
    y(end+1:m) = NaN;
end

%% Read options

max_it      = get_opt(opts, 'max_it', 200);
tol_rel_rms = get_opt(opts, 'tol_rel_rms', 1e-6);
max_step    = get_opt(opts, 'max_step', 5);
use_damping = get_opt(opts, 'damping', true);
w_min       = get_opt(opts, 'w_min', 1);
w_max       = get_opt(opts, 'w_max', m);
verbose     = get_opt(opts, 'verbose', false);

% Identity time/index grid.
t = (1:m)';

% Initial warp. In the current two-stage pipeline, this is usually the
% affine prewarp returned by the global initialization stage.
w0 = get_opt(opts, 'w0', t);
w0 = w0(:);

if numel(w0) ~= m
    error('opts.w0 must have length m.');
end

% Regularization centre used inside D2*(w - w0_reg). If not supplied, the
% regularization is centered on the initial warp w0.
w0_reg = get_opt(opts, 'w0_reg', w0);
w0_reg = w0_reg(:);

if numel(w0_reg) ~= m
    error('opts.w0_reg must have length m.');
end

% Data weights define the contribution of each time point to the data term.
% Zero-weight points are ignored during warp estimation.
data_weights = get_opt(opts, 'data_weights', ones(m, 1));
data_weights = data_weights(:);

if numel(data_weights) ~= m
    error('opts.data_weights must have length m.');
end

data_weights(~isfinite(data_weights)) = 0;
data_weights = max(data_weights, 0);

% Bound the starting warp.
w = min(max(w0, w_min), w_max);

%% Normalize signals

% The data term is computed after centering and norm-scaling each signal.
% This reduces the influence of global intensity differences.
xw = center_scale(x);
yw = center_scale(y);

%% Build second-difference operator

% D2 is an (m-2)-by-m sparse matrix. Applying D2 to a vector produces its
% discrete second derivative/curvature.
I = speye(m);
D2 = diff(I, 2);

%% Initialize diagnostics

rms_old = Inf;

info.rms = nan(max_it, 1);
info.step_norm = nan(max_it, 1);
info.n_iter = 0;
info.converged = false;
info.exitflag = 0;

%% Main Gauss-Newton loop

for it = 1:max_it

    % Interpolate the reference signal at the current warped positions.
    %
    % z  ~= x(w)
    % dz ~= derivative of interpolated x with respect to w
    %
    % sel is the subset of indices for which interpolation is valid.
    [z, sel, dz] = signalalign.interpol(w, xw);
    sel = sel(:);

    % r stores residuals y(t) - x(w(t)).
    % g stores local derivative dx(w)/dw.
    r = zeros(m, 1);
    g = zeros(m, 1);

    valid = sel( ...
        isfinite(yw(sel)) & ...
        isfinite(z(:)) & ...
        isfinite(dz(:)) & ...
        data_weights(sel) > 0);

    if numel(valid) < 5
        info.exitflag = -1;
        break
    end

    [~, loc] = ismember(valid, sel);

    r(valid) = yw(valid) - z(loc);
    g(valid) = dz(loc);

    % G is the Jacobian of the data residual with respect to the warp.
    % The square-root weighting makes G'*G equivalent to weighted least
    % squares for the data term.
    G = spdiags(sqrt(data_weights) .* g, 0, m, m);

    % Gauss-Newton system:
    %
    %   A * dw = b
    %
    % with:
    %
    %   A = G'G + lambda2 * D2'D2
    %
    % and the regularization gradient:
    %
    %   lambda2 * D2' * D2 * (w - w0_reg)
    %
    % The negative of this gradient appears in b. Thus, the regularization
    % term acts on D2*(w - w0_reg), not only on D2*w.
    A = G' * G + lambda2 * (D2' * D2);

    b = g .* (data_weights .* r) ...
        - lambda2 * D2' * (D2 * (w - w0_reg));

    % Small ridge term to avoid numerical singularity.
    ridge = 1e-10 * max(1, full(mean(abs(diag(A)))));
    A = A + ridge * speye(m);

    % Solve for the warp update.
    dw = A \ b;

    if any(~isfinite(dw))
        info.exitflag = -2;
        break
    end

    step_norm = norm(dw) / sqrt(m);

    % Limit overly large updates. This is not a curvature constraint; it is
    % only a numerical safeguard for each iteration.
    if max(abs(dw)) > max_step
        dw = dw * (max_step / max(abs(dw)));
    end

    %% Optional damping / line search

    alpha = 1;
    w_candidate = w;
    rms_candidate = Inf;

    for ls = 1:10

        wc = w + alpha * dw;
        wc = min(max(wc, w_min), w_max);

        [zc, selc] = signalalign.interpol(wc, xw);
        selc = selc(:);

        valid_c = selc( ...
            isfinite(yw(selc)) & ...
            isfinite(zc(:)) & ...
            data_weights(selc) > 0);

        if isempty(valid_c)
            rms_c = Inf;
        else
            [~, locc] = ismember(valid_c, selc);
            rc = yw(valid_c) - zc(locc);
            ww = data_weights(valid_c);
            rms_c = sqrt(sum(ww .* rc.^2) / max(sum(ww), eps));
        end

        % Accept the full or damped step if it improves the weighted RMS, or
        % if damping is disabled.
        if ~use_damping || rms_c <= rms_old || ~isfinite(rms_old)
            w_candidate = wc;
            rms_candidate = rms_c;
            break
        end

        alpha = alpha / 2;
    end

    w = w_candidate;

    info.rms(it) = rms_candidate;
    info.step_norm(it) = step_norm;
    info.n_iter = it;

    %% Convergence check

    if isfinite(rms_old) && isfinite(rms_candidate)
        rel_change = abs(rms_old - rms_candidate) / max(rms_candidate, eps);

        if rel_change < tol_rel_rms
            info.converged = true;
            info.exitflag = 1;
            break
        end
    end

    rms_old = rms_candidate;
end

%% Trim diagnostics

info.rms = info.rms(1:info.n_iter);
info.step_norm = info.step_norm(1:info.n_iter);

if verbose && ~info.converged
    fprintf('NPTW-D2 stopped after %d iterations. exitflag = %d\n', ...
        info.n_iter, info.exitflag);
end

end

%% Local helper functions

function z = center_scale(z)
%CENTER_SCALE Center and norm-scale a signal.
%
% NaNs are ignored when computing the mean and norm, and are replaced by
% zero after scaling.

z = z(:);
mu = mean(z, 'omitnan');
z = z - mu;

nz = norm(z(isfinite(z)));

if nz > 0
    z = z / nz;
end

z(~isfinite(z)) = 0;

end

function value = get_opt(opts, field, default_value)
%GET_OPT Read a field from a structure, or return a default value.

if isfield(opts, field) && ~isempty(opts.(field))
    value = opts.(field);
else
    value = default_value;
end

end