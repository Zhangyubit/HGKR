# Conventional G versus Hermitian H on complex images

This is the implementation matching the intended paper statement:

- A conventional real-domain G method can accept a complex graph signal in
  the final linear system, but its real metric is constructed from magnitude
  guidance and does not model phase.
- The proposed H method directly models the unified complex gradient and its
  Hermitian covariance.
- For real images with real noise, the H implementation reduces
  exactly to the G implementation.

No function computes `G = real(H)`.

## Run

Open this folder in MATLAB R2024a and run:

```matlab
self_test % structural checks plus exact real-data H=G check
main1     % self-related synthetic complex image
main2     % acquired complex M4Raw MRI
main3     % acquired complex UAVSAR interferogram
```

`main2` and `main3` download their public data on first use. Numerical output,
PNG figures, and editable FIG figures are saved under `results/`.

## Conventional real G with a complex graph signal

For a real image, conventional G uses the image itself as its real-valued
guidance. For a complex input, the same construction needs a real
ordering/similarity variable; the minimal conventional extension used here is

```text
guidance = abs(f).
```

Patch matching, real gradients, the isotropic real Gaussian posterior, and
the optimal metric therefore remain real:

```text
G* = g_tilde g_tilde^T + (sigma_tilde^2 + mu) I.
```

Only the guidance discards phase. The graph signal being restored is never
converted to its real part. The solver receives the unchanged complex
observation:

```text
(I + lambda (L_G + delta I)) f_G = y,   y in C^N.
```

Consequently, G can run on a complex image, but it cannot adapt its smoothing
geometry to phase or to complex horizontal-vertical gradient coupling. This
is the limitation that the experiment is intended to test. Poorer complex
performance must emerge from the data; the code does not deliberately weaken
G through unequal iterations or parameter candidates.

## Proposed Hermitian H

For genuinely complex input, H uses

```text
g = [Dx f, Dy f]^T in C^2,
H* = g_tilde g_tilde^H + C_tilde + mu I,
```

where `C_tilde` is a full Hermitian posterior covariance. Its complex
off-diagonal entry retains relative phase between the two spatial derivatives.
The resulting tensor and regularizer are

```text
A_H = det(H*)^(eta-1/2) inv(H*),
L_H = D_gradient^H A_H D_gradient.
```

The kernel `K_H = inv(L_H + delta I)` is used implicitly through the
equivalent sparse primal solve; a dense inverse is not formed.

## Exact real-data reduction

If the observed image is real, G uses the original signed real samples and the
H posterior automatically enters its real-data limit, where the complex mean becomes real
and the full covariance becomes `sigma_tilde^2 I`. The H builder then produces
the same metric as G. With identical parameters and initialization,

```text
L_H = L_G,   f_H = f_G
```

up to numerical precision. `self_test.m` verifies this property automatically.
This branch is not used for genuinely complex MRI, radar, or synthetic data.

## Fair experimental settings

- Both methods receive the same observation and noise realization.
- Both perform ten metric-update iterations.
- Both have the same patch/search sizes, lambda candidates, stopping rule,
  data fidelity term, solver, and metrics.
- Each method independently re-estimates its own metric from its own current
  reconstruction; the data term stays anchored to the original observation.
- Lambda and best-iteration selection currently use the reference only for
  development. Freeze both using separate validation data before publication.

Historical results, macOS metadata, `oglr1.m`, separated real/imaginary
restoration, the old multi-mode builder, `shared_g`, obsolete diagnostics, and
the unused Teddy image are intentionally excluded.
