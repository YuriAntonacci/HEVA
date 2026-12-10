# HEVA: Heartbeat-Evoked Validation and Analysis

This repository contains MATLAB codes implementing the framework for the estimation and statistical validation of the heartbeat-evoked potential (HEP) and heartbeat-evoked information (HEI) described in the manuscript:

**Heartbeat-Evoked Information: A New Tool to Assess the Electroencephalographic Response to Cardiac Activity**  
Valeria Rosalia Vergara, Luca Faes, Andrea Zaccaro, Francesca Ferri and Yuri Antonacci.  
*IEEE Transactions on Biomedical Engineering*, submitted, 2026.

The framework provides a statistical assessment of heartbeat-associated EEG activity at the individual-subject level, even when only one experimental condition is available. The included example illustrates the estimation of HEP and HEI and their validation against empirical null distributions for one subject, one EEG channel and one experimental condition.

## Overview

Conventional HEP analysis characterizes heartbeat-locked EEG activity through its average waveform. HEI complements this approach by quantifying differences between EEG amplitude distributions obtained from heartbeat-locked and randomly anchored reference windows, using the Kullback–Leibler (KL) divergence in a time-resolved fashion.

Let $Y_j$ denote the EEG amplitude at latency $j$ across $M$ heartbeat-locked windows, and $X_j$ the corresponding amplitude across $M$ randomly anchored reference windows. The HEP is estimated as:

$$
\widehat{m}_{Y_j}=\frac{1}{M}\sum_{i=1}^{M}y_{i,j}.
$$

HEI is obtained by averaging the KL divergence estimates over $N_r$ independent selections of the reference windows, while keeping the heartbeat-locked windows fixed:

$$
\mathrm{HEI}_j(X \Vert Y)=\frac{1}{N_r}\sum_{r=1}^{N_r}\widehat{D}_{\mathrm{KL}}^{(r)}(P_{X_j} \Vert P_{Y_j}).
$$

The reverse direction, $\mathrm{HEI}_j(Y \Vert X)$, is defined analogously. The KL divergence is estimated with a nonparametric $k$-nearest-neighbor (k-NN) estimator [1]. Both HEP and HEI are statistically validated against their respective empirical null distributions.

HEI quantifies heartbeat-associated changes in EEG amplitude distributions. It does not identify their specific statistical or physiological origin, nor distinguish neural activity from residual cardiac or other non-neural contributions.

## Repository structure

```text
HEVA/
├── data/
│   └── example_data.mat
├── functions/
│   ├── computeHEI.m
│   ├── knnDistCross.m
│   ├── knnDistSelf.m
│   └── meanFiniteLog.m
├── example_HEP_HEI.m
└── README.md
```

## Core functions

### `computeHEI.m`

Estimates differential entropy, cross-entropy and KL divergence at each latency for each regeneration of the reference windows:

```matlab
[Entropy, Cross, KL] = computeHEI(y, x, k, direction);
```

**Inputs**

| Variable | Description |
| --- | --- |
| `y` | `M × L` matrix of heartbeat-locked EEG windows (one window per row). |
| `x` | Cell array of `Nr` reference sets, each an `M × L` matrix. |
| `k` | Number of nearest neighbors, with `1 <= k < M`. |
| `direction` | `1`: $D_{\mathrm{KL}}(P_Y \Vert P_X)$; `2`: $D_{\mathrm{KL}}(P_X \Vert P_Y)$. |

**Outputs**

All three outputs are `Nr × L` matrices (one row per reference regeneration). Natural logarithms are used; values are expressed in nats.

| Output | `direction = 1` | `direction = 2` |
| --- | --- | --- |
| `Entropy` | $H(P_Y)$ | $H(P_X)$ |
| `Cross` | $H(P_Y,P_X)$ | $H(P_X,P_Y)$ |
| `KL` | $D_{\mathrm{KL}}(P_Y \Vert P_X)$ | $D_{\mathrm{KL}}(P_X \Vert P_Y)$ |

The HEI profile is obtained with:

```matlab
HEI = mean(KL, 1);
```

The estimates are computed separately at each time sample, without explicit reconstruction of the probability density functions. For two samples of equal size $M$, let $\rho_{k,i}$ be the distance from the $i$-th point of $P$ to its $k$-th nearest neighbor within $P$ (excluding itself), and $\nu_{k,i}$ the corresponding distance to its $k$-th nearest neighbor within $Q$:

$$
\widehat H(P)=-\psi(k)+\log(M-1)+\log(2)+\frac{1}{M}\sum_{i=1}^{M}\log\rho_{k,i}
$$

$$
\widehat H(P,Q)=-\psi(k)+\log M+\log(2)+\frac{1}{M}\sum_{i=1}^{M}\log\nu_{k,i}
$$

$$
\widehat D_{\mathrm{KL}}(P \Vert Q)=\log\frac{M}{M-1}+\frac{1}{M}\sum_{i=1}^{M}\log\frac{\nu_{k,i}}{\rho_{k,i}}.
$$

Here $\psi$ is the digamma function and 2 is the volume (length) of the one-dimensional unit ball. The implementation excludes non-finite logarithms separately for each estimate; an all-invalid column returns `NaN`. When these exclusions differ, the reported KL estimate need not equal `Cross - Entropy` exactly. Finite-sample KL estimates can be negative even though the theoretical divergence is nonnegative.

### Auxiliary functions

| Function | Description |
| --- | --- |
| `knnDistSelf.m` | Computes within-sample k-NN distances, excluding each point itself. |
| `knnDistCross.m` | Computes k-NN distances from points in one sample to points in another. |
| `meanFiniteLog.m` | Computes column-wise means of natural logarithms, excluding non-finite values. |

These functions are called internally by `computeHEI.m`.

## Example: HEP and HEI with surrogate-based validation

The script `example_HEP_HEI.m` illustrates the complete workflow using channel F4 of one participant during the heartbeat counting task of the study by Zaccaro et al. [2].

### Getting started

1. Download or clone the repository.
2. Open MATLAB and navigate to the `HEVA` folder.
3. Run:

```matlab
example_HEP_HEI
```

The script resolves the `data` and `functions` folders relative to its own location. It uses MATLAB matrix operations, implicit expansion, `psi`, `prctile` and `mean(...,'omitnan')`. A MATLAB release supporting these features is required (R2016b or newer for implicit expansion; `prctile` may require Statistics and Machine Learning Toolbox in older releases). The surrogate loop uses `parfor`; Parallel Computing Toolbox enables parallel execution. For explicitly serial execution, replace `parfor q = 1:Ns` with `for q = 1:Ns`.

The default settings are:

| Parameter | Value | Description |
| --- | ---: | --- |
| `Ht` | `[-100 600]` ms | Window around the anchor. |
| `k` | 10 | Number of nearest neighbors. |
| `Nr` | 100 | Reference regenerations. |
| `Ns` | 100 | HEI surrogate sets. |
| `alpha` | 0.05 | Nominal pointwise significance level. |
| `direction` | 2 | $D_{\mathrm{KL}}(P_X \Vert P_Y)$. |

For reproducible random selections, add `rng(1)` before the window sampling section. The default script does not fix a random seed. Computation time depends on the number of windows, latencies, reference regenerations and surrogate sets.

### Statistical validation

- **Heartbeat-locked windows ($Y$):** the script selects full-length EEG windows anchored to R-peaks, in chronological order, retaining only non-overlapping windows within the recording.
- **Reference windows ($X_r$):** for each regeneration, $M$ starting points are sampled without replacement from the eligible task intervals in `seg`, excluding starts selected for $Y$.
- **Surrogate windows ($X'_q$):** each surrogate set is sampled in the same way, additionally excluding all starting points selected for the reference sets. The reference sets are reused for all HEI surrogate estimates.

Random anchoring does not alter the EEG signal or remove heartbeat-associated activity; it avoids systematic alignment to heartbeat timing. The script does not impose the original RR-interval structure on the random anchors.

For HEP, the baseline-corrected mean waveform of $Y$ is compared with the lower and upper percentiles of the baseline-corrected reference means. The baseline is the pre-anchor portion of the window (100 ms by default).

For HEI, the empirical null distribution at latency $j$ is constructed by replacing $Y$ with each surrogate set $X'_q$:

$$
\mathrm{HEI}_j(X \Vert X'_q)=\frac{1}{N_r}\sum_{r=1}^{N_r}\widehat D_{\mathrm{KL}}^{(r)}(P_{X_j} \Vert P_{X'_{q,j}}).
$$

The observed HEI is considered significant when it exceeds the $100(1-\alpha)$-th percentile of the surrogate distribution. Unlike HEP, HEI is not baseline-corrected.

The example evaluates significance at every sample of the extracted window, including pre-anchor samples. To restrict reported results to post-R-peak latencies, as in the manuscript, use `txy >= 0`. The tests are pointwise and do not correct for multiple comparisons across latencies. The example is an illustration of the method, not a reproduction of the complete group-level or simulation analyses in the manuscript.

### Example output

The script displays a two-panel figure:

- **HEP:** baseline-corrected average waveform, reference percentile interval and significant samples.
- **HEI:** time-resolved KL divergence, upper surrogate threshold and significant samples.

The following variables remain available in the MATLAB workspace:

| Variable | Description |
| --- | --- |
| `txy` | Time relative to the anchor, in ms. |
| `my_bc`, `lo`, `hi`, `sigHEP` | Baseline-corrected HEP, lower/upper reference thresholds and significance mask. |
| `HEI`, `thrHEI`, `sigHEI` | HEI, surrogate threshold and significance mask. |
| `HEIsurr` | `Ns × L` surrogate HEI values. |
| `Entropy`, `Cross`, `KL` | `Nr × L` estimates for individual reference regenerations. |
| `M`, `startY`, `startX`, `startSurr` | Number of selected heartbeats and the window starting indices. |

## Example data and use with your own recordings

`data/example_data.mat` contains the EEG channel F4, sampled at 512 Hz, together with R-peak positions and task intervals. The example is supplied for illustrating the method. Related analyzed ERP data from the original study [2] are available on [Zenodo](https://doi.org/10.5281/zenodo.10829954) [3]; the continuous EEG example is a separate file.

The input MAT-file must contain these five variables:

| Variable | Dimensions | Description |
| --- | --- | --- |
| `eeg` | `channels × samples` | Preprocessed continuous EEG. |
| `labels` | `1 × channels` | Channel names. |
| `rpeaks` | Vector | R-peak positions in samples (MATLAB 1-based indices). |
| `seg` | `K × 2` | Inclusive start/end sample indices of eligible intervals for random window sampling. |
| `fs` | Scalar | Sampling frequency in Hz. |

To analyze your own data, replace the MAT-file path and select the desired channel in the Data section of `example_HEP_HEI.m`. Set `seg` to the task or state corresponding to `rpeaks`. For an uninterrupted single-condition recording, use `seg = [1 size(eeg,2)]`.

EEG preprocessing, artifact correction and R-peak detection must be performed before running the example. For discontinuous recordings, split `seg` at discontinuities and check that all heartbeat-locked windows also lie entirely within valid continuous intervals: the current script enforces the `seg` constraint for random and surrogate windows, but only recording bounds and non-overlap for heartbeat-locked windows. Ensure that enough distinct eligible starts remain after the exclusions to draw all sets of size `M`.

## Cite our work

If you use HEVA, please cite the following manuscript (publication details will be updated upon acceptance):

```bibtex
@article{Vergara2026HEI,
  title   = {Heartbeat-Evoked Information: A New Tool to Assess the Electroencephalographic Response to Cardiac Activity},
  author  = {Vergara, Valeria Rosalia and Faes, Luca and Zaccaro, Andrea and Ferri, Francesca and Antonacci, Yuri},
  journal = {IEEE Transactions on Biomedical Engineering},
  year    = {2026},
  note    = {Submitted}
}
```

The preliminary conference contribution was presented at EMBC 2026:

V. R. Vergara, A. Zaccaro, R. Saputo, F. Ferri, L. Faes and Y. Antonacci, *An Information-Theoretic Framework for the Characterization of Heartbeat-Evoked Responses*, 48th Annual International Conference of the IEEE Engineering in Medicine and Biology Society (EMBC), 2026.

## References

1. Q. Wang, S. R. Kulkarni and S. Verdú, “Divergence estimation for multidimensional densities via k-nearest-neighbor distances,” *IEEE Transactions on Information Theory*, 55(5), 2392–2405, 2009.
2. A. Zaccaro, F. della Penna, E. Mussini, E. Parrotta, M. G. Perrucci, M. Costantini and F. Ferri, “Attention to cardiac sensations enhances the heartbeat-evoked potential during exhalation,” *iScience*, 27(4), 109586, 2024. [DOI](https://doi.org/10.1016/j.isci.2024.109586)
3. A. Zaccaro, *Analysed ERP - HEP data across tasks and respiratory phases* (v1), Zenodo, 2024. [DOI](https://doi.org/10.5281/zenodo.10829954)

## Contact

For questions about the toolbox, please contact [yuri.antonacci@unipa.it](mailto:yuri.antonacci@unipa.it).

Yuri Antonacci  
Biosignals and Information Theory Laboratory  
Department of Engineering, University of Palermo, Italy  
GitHub: [@YuriAntonacci](https://github.com/YuriAntonacci)

## License

The software license and redistribution terms for the continuous EEG example should be confirmed by the authors before public release. The related Zenodo ERP dataset has its own licensing terms; these do not automatically apply to the separately supplied example MAT-file.
