function d = knnDistCross(S, V, k)
% knnDistCross  distance of each V(i,l) from its k-th neighbour in S(:,l).
%
%   S : n x L, sorted by column
%   V : m x L, sorted by column
%   k : number of nearest-neighbours (k <= n)
%   d : m x L
%
% S is sorted, so the k neighbours are consecutive points around the position where
% V(i,l) would be inserted: the k+1 possible groups are checked and the closest kept.

[n, L] = size(S);
m = size(V, 1);
[~, ord] = sort([S; V], 1);       % joint sort, column by column
isV = ord > n;
cs  = cumsum(~isV, 1);
c   = reshape(cs(isV), m, L);     % c(i,l) = number of S(:,l) <= V(i,l)

P = [-inf(k, L); S; inf(k, L)];   % padding with -Inf/+Inf: groups past the edges get an infinite distance, so min never chooses them
off = (0:L-1) * (n + 2*k);        % column offsets for linear indexing into P
d = inf(m, L);
for j = 0:k
    d = min(d, max(P(c + k + j + off) - V, V - P(c + j + 1 + off)));
end
end
