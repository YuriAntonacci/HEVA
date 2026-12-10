function m = meanFiniteLog(d)
% meanFiniteLog  mean of log(d) along each column, leaving out the non-finite
% values: a zero distance (repeated values) gives log = -Inf, a ratio 0/0 gives NaN.
%
%   d : n x L
%   m : 1 x L (NaN if a column has no finite value)

v = log(d);
v(~isfinite(v)) = NaN;
m = mean(v, 1, 'omitnan');
end
