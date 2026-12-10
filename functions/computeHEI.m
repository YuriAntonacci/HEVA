function [Entropy, Cross, KL] = computeHEI(y, x, k, direction)
% computeHEI  k-NN estimates (Wang-Kulkarni-Verdu, 1-D) of entropy, cross-entropy
% and KL divergence, computed separately at each time sample.
%
%   y         : M x L epochs locked to the R-peaks (Y)
%   x         : Nr x 1 cell, each cell M x L (regenerations X_r)
%   k         : number of nearest neighbours (k < M)
%   direction : 1 -> D(Y || X_r), H(Y),   H(Y, X_r)
%               2 -> D(X_r || Y), H(X_r), H(X_r, Y)
%
%   Entropy, Cross, KL : Nr x L, one row per regeneration X_r
%
% For D(P || Q), with rho = distance of each point of P from its k-th neighbour
% in P (itself excluded) and nu = distance from its k-th neighbour in Q:
%   H(P)     = -psi(k) + log(M-1) + log(c_1) + mean(log(rho))
%   H(P, Q)  = -psi(k) + log(M)   + log(c_1) + mean(log(nu))
%   D(P||Q)  = mean(log(nu ./ rho)) + log(M/(M-1))
% c_1 = pi^(1/2) / Gamma(1/2 + 1) = 2 is the volume of the unit ball in 1-D, the
% interval [-1, 1], so log(c_1) = log(2). In D(P||Q) = H(P, Q) - H(P) the terms
% psi(k) and log(c_1) cancel.
%
% Reference: Q. Wang, S. R. Kulkarni, S. Verdu, IEEE Trans. Inf. Theory 55(5),
% 2392-2405, 2009.
%
% Uses knnDistSelf, knnDistCross and meanFiniteLog.

[M, L] = size(y);
Nr = numel(x);
Entropy = nan(Nr, L);  Cross = Entropy;  KL = Entropy;

ys = sort(double(y), 1);
for r = 1:Nr
    xs = sort(double(x{r}), 1);
    if direction == 1
        P = ys;  Q = xs;
    else
        P = xs;  Q = ys;
    end
    rho = knnDistSelf(P, k);              % k-th neighbour of P in P, itself excluded
    nu  = knnDistCross(Q, P, k);          % k-th neighbour of P in Q

    Entropy(r, :) = -psi(k) + log(M-1) + log(2) + meanFiniteLog(rho);    % log(2) = log(c_1)
    Cross(r, :)   = -psi(k) + log(M)   + log(2) + meanFiniteLog(nu);
    KL(r, :)      = meanFiniteLog(nu ./ rho) + log(M/(M-1));
end
end
