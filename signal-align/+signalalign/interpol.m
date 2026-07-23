function [f, s, g] = interpol(t, y)
%INTERPOL Linearly interpolate a signal on the implicit grid 1:m.
%
% [f, s, g] = signalalign.interpol(t, y) evaluates the signal y at the
% positions t using linear interpolation.
%
% The signal y is assumed to be defined on the implicit integer grid:
%
%   1, 2, ..., m
%
% where m = numel(y). Only query points strictly inside the interpolation
% range, 1 < t < m, are evaluated.
%
% Inputs:
%   t  - Query positions where y should be interpolated.
%
%   y  - Signal values defined on the implicit grid 1:m.
%
% Outputs:
%   f  - Interpolated signal values at the valid query positions t(s).
%
%   s  - Indices of the query positions satisfying 1 < t < m.
%
%   g  - Local linear interpolation slopes, computed as
%        y(floor(t(s)) + 1) - y(floor(t(s))).
%
% Notes:
%   This function is a low-level utility used by NPTW. It returns only the
%   interpolated values corresponding to valid interior query points. Points
%   outside the interval 1 < t < m are excluded.
%
%   The output g is the local first difference of y at each interpolation
%   interval and can be used as the derivative of the interpolated signal
%   with respect to t.
%
% Based on:
%   Paul Eilers, 2002.
%
% See also:
%   signalalign.nptw,
%   interp1

t = t(:);
y = y(:);

m = length(y);

s = find(1 < t & t < m);
s = s(:);

ti = floor(t(s));
ti = ti(:);

tr = t(s) - ti;
tr = tr(:);

g = y(ti + 1) - y(ti);
g = g(:);

f = y(ti) + tr .* g;
f = f(:);

end