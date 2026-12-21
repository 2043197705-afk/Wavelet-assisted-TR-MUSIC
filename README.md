# TR-MUSIC with wavelet subband fusion for weak-layer localization in digital holography

A weak object layer can be difficult to detect in the full-band TR-MUSIC pseudospectrum yet produce a distinct peak in a wavelet subband. This repository provides the MATLAB function that combines complementary subband responses into a single axial curve. The goal is to make weak peaks easier to identify while preserving their axial locations.

| File | Contents |
| --- | --- |
| [adaptive_cross_scale_fusion.m](./adaptive_cross_scale_fusion.m) | MATLAB implementation of adaptive fusion and diagnostic outputs |
| [Adaptive_Fusion_Derivation.pdf](./Adaptive_Fusion_Derivation.pdf) | Derivation of the fusion weights, default parameters, and a worked numerical example |

## Quick start

Save the MATLAB function in the current folder or add its folder to the MATLAB path. The following example uses four synthetic curves with 20 depth samples each. It reproduces the numerical check in Sections 5 and 6 of the [derivation](./Adaptive_Fusion_Derivation.pdf) without requiring a hologram.

```matlab
b = [0.04; 0.02; 0.08; 0.10];
m = [0.01; 0.006; 0.02; 0.035];
u = [0.16; 0.027; 0.12; 0.14];
v = [0.72; 0.22; 0.50; 0.20];

% Each row contains one subband response on the same depth grid.
R = [repmat([b-m, b+m], 1, 6), repmat(b, 1, 5), u, v, ones(4, 1)];
P = [10; 2; 5; 1] .* R;

[fused_curve, info] = adaptive_cross_scale_fusion(P);
assert(abs(fused_curve(19) - 0.57941451) < 1e-7)

plot(1:size(P, 2), fused_curve, 'LineWidth', 1.5)
xlabel('Depth sample index')
ylabel('Normalized fused response')
```

With the default parameters, the normalized response at sample 19 is approximately **0.579415**. This example checks the fusion calculation only. The experimental hologram and the code for generating subband pseudospectra are outside the scope of this repository.

## Using your own TR-MUSIC curves

Supply the **unnormalized** subband pseudospectra as a numeric matrix with one row per subband and one column per candidate depth. All rows must use the same depth grid in the same order, with at least two depth samples. The function uses the original amplitudes to estimate subband reliability and performs peak normalization internally.

The study uses four directional subbands from two scales of the Daubechies-4 (db4) wavelet. After computing the TR-MUSIC pseudospectrum for each subband, assemble the curves in the order used in the derivation.

```matlab
% z contains the candidate depths used for all four TR-MUSIC scans.
P = [P_L1_LH(:).'; P_L1_HL(:).'; P_L2_LH(:).'; P_L2_HL(:).'];
assert(size(P, 2) == numel(z))
[fused_curve, info] = adaptive_cross_scale_fusion(P);
plot(z, fused_curve)
xlabel('Axial depth')
ylabel('Normalized fused response')
```

The output `fused_curve` is a row vector with one value per input depth. A peak at index `k` corresponds to `z(k)`. The function leaves peak selection and image reconstruction to the caller.

## How fusion works

The algorithm estimates each subband's overall reliability from its log-transformed response. At each depth, it measures how strongly each normalized response stands out from its own background using the median and median absolute deviation. It then blends a reliability-weighted average of all subbands with the two strongest confidence-weighted responses.

To inspect a result, use the fields in `info`.

| Field | Meaning |
| --- | --- |
| `global_reliability` | One reliability weight per subband |
| `confidence` | Relative peak prominence for each subband and depth |
| `top1_subband_index`, `top2_subband_index` | Subbands selected at each depth |
| `adaptive_mix` | Fraction assigned to the local enhancement at each depth |
| `final_curve_raw` | Fused response before final peak normalization |
| `options` | Parameter values used for the call |

To override a default, pass an options structure as the second argument, for example `adaptive_cross_scale_fusion(P, opts)`. Both smoothing stages are disabled by default. Section 6 of the derivation lists all options.

Confidence measures how prominent a response is relative to its background. A strong noise peak can also receive a high score. When interpreting experimental data, check candidate layers against reconstructions at the corresponding depths.
