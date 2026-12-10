function d = knnDistSelf(S, k)
% knnDistSelf  distance of each S(i,l) from its k-th neighbour in S(:,l),
% itself excluded.
%
%   S : n x L, sorted by column
%   k : number of nearest-neighbours (k <= n)
%   d : n x L
%
% S is sorted, so the k neighbours are consecutive: the k+1 groups of k+1 points
% containing S(i,l) are checked and the closest kept.

[n, L] = size(S);
P = [-inf(k, L); S; inf(k, L)];   % padding with -Inf/+Inf: groups past the edges get an infinite distance, so min never chooses them
d = inf(n, L);
for j = 0:k
    d = min(d, max(P(k+1+j : k+n+j, :) - S, S - P(1+j : n+j, :)));
end
end
