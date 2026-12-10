%% Example: HEP and HEI for one subject, one channel and one condition
% Y    : M windows [-100, 600] ms locked to the R-peaks (inside the recording and
%        not overlapping the previous one)
% X_r  : Nr regenerations of the reference, each made of M windows locked to random
%        instants; every window lies inside one of the intervals seg, i.e. in the
%        same task as the heartbeats
% X'_q : Ns surrogate sets drawn like the X_r, excluding also the X_r instants
% HEI  = mean over the X_r of D(X_r || Y); significant where it exceeds the
%        100(1-alpha) percentile of the surrogate values HEI(X || X'_q)
% HEP  = mean of the Y windows; significant where it falls outside the alpha/2 and
%        1-alpha/2 percentiles of the means of the X_r, after baseline correction
%        on the 100 ms before the R-peak
%
% Requires the toolbox folder on the path. Example data: see README.txt.

clear; close all;

addpath("data\");
addpath("functions\");
%% Data
load('example_data.mat', 'eeg', 'labels', 'rpeaks', 'seg', 'fs');
channel = 'F4';
s  = double(eeg(strcmp(labels, channel), :)).';   % signal, N x 1
nh = sort(double(rpeaks(:)));                      % R-peaks [samples]
N  = numel(s);                                     % seg: K x 2, [start end] in samples

%% Parameters
Ht    = [-100 600];   % window [ms] around the R-peak
k     = 10;           % number of nearest neighbours
Nr    = 100;          % regenerations X_r
Ns    = 100;          % surrogate sets X'_q
alpha = 0.05;

%% Windows
Lpre  = round(-Ht(1) * fs / 1000);    % samples before the R-peak
Lpost = round( Ht(2) * fs / 1000);    % samples after the R-peak
L     = Lpre + Lpost + 1;             % samples per window
lag   = 0:L-1;                        % offset of each sample from the window start
txy   = (-Lpre:Lpost) / fs * 1000;    % time [ms], 0 = R-peak

% start of the Y windows: inside the recording and not overlapping the previous one
start   = nh - Lpre;
start   = start(start >= 1 & start + L - 1 <= N);
keep    = false(size(start));
lastEnd = -inf;
for b = 1:numel(start)
    keep(b) = start(b) > lastEnd;
    if keep(b), lastEnd = start(b) + L - 1; end
end
startY = start(keep);                 % M x 1
M      = numel(startY);
if M < 100
    warning('Only %d heartbeats: below about 100 the estimates are not recommended.', M);
end

% start of the random windows: the whole window inside one interval of seg;
% X_r excludes the Y starts, X'_q also the X_r starts
inside = false(1, N - L + 1);
for i = 1:size(seg, 1)
    inside(max(1, seg(i, 1)) : min(N, seg(i, 2)) - L + 1) = true;
end
allowed = setdiff(find(inside), startY);
startX  = zeros(M, Nr);
for r = 1:Nr
    startX(:, r) = allowed(randperm(numel(allowed), M));
end
allowedSurr = setdiff(allowed, startX(:));
startSurr   = zeros(M, Ns);
for q = 1:Ns
    startSurr(:, q) = allowedSurr(randperm(numel(allowedSurr), M));
end

% M x L matrices, one row per window
y   = s(startY + lag);
x   = cell(Nr, 1);
mxr = zeros(Nr, L);                   % means of the X_r, for the HEP test
for r = 1:Nr
    x{r}      = s(startX(:, r) + lag);
    mxr(r, :) = mean(x{r}, 1);
end

%% HEI
direction = 2;                        % 2 = D(X_r || Y), as in the paper
[Entropy, Cross, KL] = computeHEI(y, x, k, direction);   % Nr x L each
HEI = mean(KL, 1);

% surrogate distribution: each X'_q takes the place of Y
HEIsurr = zeros(Ns, L);
parfor q = 1:Ns                       % in parallel with the Parallel Computing Toolbox, otherwise a normal for loop
    [~, ~, KLq] = computeHEI(s(startSurr(:, q) + lag), x, k, direction);
    HEIsurr(q, :) = mean(KLq, 1);
end
thrHEI = prctile(HEIsurr, 100*(1 - alpha), 1);
sigHEI = HEI > thrHEI;

%% HEP
pre    = txy < 0;                     % baseline: 100 ms before the R-peak
my     = mean(y, 1);
my_bc  = my  - mean(my(pre));
mxr_bc = mxr - mean(mxr(:, pre), 2);
lo = prctile(mxr_bc, 100*alpha/2,     1);
hi = prctile(mxr_bc, 100*(1-alpha/2), 1);
sigHEP = my_bc < lo | my_bc > hi;

%% Summary
% results in the workspace: my_bc, lo, hi, sigHEP (HEP); HEI, thrHEI, sigHEI (HEI);
% Entropy, Cross, KL (per regeneration); txy (time axis [ms])
fprintf('%d heartbeats, channel %s\n', M, channel);
fprintf('HEP significant at %d of %d time samples\n', sum(sigHEP), L);
fprintf('HEI significant at %d of %d time samples\n', sum(sigHEI), L);

%% Figure (colours of the HEI paper; dots on the bottom = significant time samples)
blue = [0 0.447 0.741];  grey = [0.41 0.41 0.41];     % MATLAB blue and grey
subplot(2, 1, 1);  hold on
fill([txy fliplr(txy)], [lo fliplr(hi)], grey, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(txy, my_bc, 'Color', blue, 'LineWidth', 1.5);
plot(txy(sigHEP), min(ylim) + 0*txy(sigHEP), '.', 'Color', blue);
ylabel('HEP');  legend('reference 2.5-97.5 pct.', 'HEP', 'significant');
subplot(2, 1, 2);  hold on
plot(txy, thrHEI, ':', 'Color', grey, 'LineWidth', 1);
plot(txy, HEI, 'Color', blue, 'LineWidth', 1.5);
plot(txy(sigHEI), min(ylim) + 0*txy(sigHEI), '.', 'Color', blue);
ylabel('HEI');  legend('surrogates 95th pct.', 'HEI(X||Y)', 'significant');
xlabel('time from the R-peak [ms]');