HEP AND HEI WITH A SURROGATE TEST
=================================

MATLAB code to compute, for one EEG channel, the heartbeat-evoked potential (HEP)
and the heartbeat-evoked information (HEI), and to test both against surrogate
windows locked to random instants.


CONTENTS
--------

  example_HEP_HEI.m    example: one subject, one channel, one condition
  example_data.mat     example data (see EXAMPLE DATA)
  computeHEI.m         k-NN entropy, cross-entropy and KL divergence per time sample
  knnDistSelf.m        distance from the k-th neighbour in the same sample
  knnDistCross.m       distance from the k-th neighbour in the other sample
  meanFiniteLog.m      mean of log(d), leaving out non-finite values

knnDistSelf, knnDistCross and meanFiniteLog are used by computeHEI.



EXAMPLE FILE
------------

Run example_HEP_HEI.m from the toolbox folder (or add the folder to the MATLAB
path). The script ends with a figure of HEP and HEI, with the significant time
points marked.
 
The example file contains only channel F4. With your own data, set the channel
at the top of the script (variable channel).



EXAMPLE DATA
------------

example_data.mat contains channel F4 of one participant, recorded during the
cardiac interoceptive (heartbeat counting) task of the study by Zaccaro et al.
(2024), see REFERENCES. The pre-processed data of that study are available on
Zenodo (https://doi.org/10.5281/zenodo.10829954, licence CC BY 4.0).

Variables:

  eeg      channels x samples   EEG signals
  labels   1 x channels         channel names
  rpeaks   vector               R-peak positions, in samples
  seg      K x 2                intervals [start end], in samples, from which the
                                random windows are drawn (here: the heartbeat
                                counting trials)
  fs       scalar               sampling frequency [Hz]

To use your own data, save the same five variables in a .mat file and change
the file name in the Data section of the script. seg should cover the same task
or state as the R-peaks; use seg = [1 N] if the whole recording is one
condition. Split the intervals wherever the recording is discontinuous.


METHOD
------

Windows. Each window covers [-100, 600] ms around its anchor point (Ht,
L samples).

  Y      M windows locked to the R-peaks. A window is kept if it lies inside the
         recording and does not overlap the previous one kept.
  X_r    r = 1...Nr, sets of M windows locked to random instants, drawn without
         replacement and excluding the Y instants. Each window lies entirely
         inside one of the intervals seg, so that the reference comes from the
         same task as the heartbeats.
  X'_q   q = 1...Ns, null sets drawn like the X_r, excluding also the X_r
         instants.

HEI. At each time sample, HEI = mean over r of D(X_r || Y). The null
distribution is HEI(X || X'_q), obtained by putting each X'_q in place of Y.
The test is one-tailed at the 100(1 - alpha) percentile.

HEP. HEP = mean of the Y windows. After baseline correction on the 100 ms
before the anchor point, it is compared with the means of the X_r (two-tailed
test at the alpha/2 and 1 - alpha/2 percentiles).


computeHEI
----------

  [Entropy, Cross, KL] = computeHEI(y, x, k, direction)

  y           M x L windows of Y
  x           Nr x 1 cell, each M x L (the X_r)
  k           number of nearest-neighbours, k < M
  direction   1: D(Y || X_r), H(Y), H(Y, X_r)
              2: D(X_r || Y), H(X_r), H(X_r, Y)

All outputs are Nr x L, one row per X_r. The example uses direction = 2.

The estimators are the first k-NN estimators of Wang, Kulkarni and Verdu
(2009), computed separately at each time sample (1-D). For D(P || Q), with rho
the distance of each point of P from its k-th neighbour in P (itself excluded)
and nu the distance from its k-th neighbour in Q:

  H(P)     = -psi(k) + log(M-1) + log(2) + mean(log(rho))
  H(P, Q)  = -psi(k) + log(M)   + log(2) + mean(log(nu))
  D(P||Q)  = mean(log(nu ./ rho)) + log(M/(M-1))

log(2) = log(c_1), with c_1 = pi^(1/2) / Gamma(1/2 + 1) = 2 the volume of the
unit ball in 1-D (the interval [-1, 1]). Zero distances, which occur when
windows share exactly the same value, give non-finite logarithms and are left
out of the means.


REFERENCES
----------

  Q. Wang, S. R. Kulkarni, S. Verdu, "Divergence estimation for
  multidimensional densities via k-nearest-neighbor distances," IEEE
  Transactions on Information Theory, 55(5), 2392-2405, 2009.

  HEI paper: V. R. Vergara, L. Faes, A. Zaccaro, F. Ferri, Y. Antonacci,
 "Heartbeat-Evoked Information: A New Tool to Assess the Electroencephalographic
 Response to Cardiac Activity", IEEE Transactions on Biomedical Engineering,
 submitted, 2026

  Example data (study):
  A. Zaccaro, F. della Penna, E. Mussini, E. Parrotta, M. G. Perrucci,
  M. Costantini, F. Ferri, "Attention to cardiac sensations enhances the
  heartbeat-evoked potential during exhalation," iScience, 27(4), 109586, 2024.
  https://doi.org/10.1016/j.isci.2024.109586
 
  Example data (dataset):
  A. Zaccaro, "Analysed ERP - HEP data across tasks and respiratory phases"
  (v1) [Dataset], Zenodo, 2024. https://doi.org/10.5281/zenodo.10829954

