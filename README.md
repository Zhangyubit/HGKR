# Hermitian Graph Kernel Regularization for Complex-Valued Image Restoration

**Yu Zhang, Linyu Peng, and Bing-Zhao Li**

This repository contains the MATLAB implementation of Hermitian graph kernel regularization (HGKR) for denoising complex-valued images and reconstructing them from incomplete samples. HGKR estimates a local Hermitian metric from phase-aligned patches. Its off-diagonal entry captures the relative phase between horizontal and vertical image derivatives. The resulting graph regularizer induces a kernel for image restoration.

The experiments compare HGKR with optimal graph Laplacian regularization (OGLR) and gradient graph Laplacian regularization (GGLR). All three methods operate on the same complex observations.

## Getting started

Open the repository root in MATLAB R2024a. The image experiments use Image Processing Toolbox. Parallel processing is enabled by default with four workers and requires Parallel Computing Toolbox. For serial execution, set `opts.use_parallel = false` in [the default options](methods/default_hogkr_options.m).

Run the structural checks first, then select an experiment:

```matlab
self_test   % Check the regularizers and the reduction to the real-valued case
main1       % Denoise four synthetic complex images
main2       % Denoise a complex MRI image from M4Raw
main3       % Reconstruct a UAVSAR interferogram from incomplete samples
```

## Experiments

| Script | Data and task | Default settings |
| --- | --- | --- |
| [main1.m](main1.m) | Complex images constructed from Camera, Teddy, Peppers, and Coins. Each grayscale image supplies the magnitude, and its intensity and gradients determine the phase. | Five noise levels (10, 15, 20, 25, 30), five noise realizations per level, ten iterations. |
| [main2.m](main2.m) | Three repeated M4Raw acquisitions are phase-aligned and averaged to form the original complex image. Proper complex Gaussian noise is then added for denoising. | Noise level 20, random seed 0, ten iterations. |
| [main3.m](main3.m) | Missing-sample reconstruction of an HH-polarized UAVSAR interferogram. The full acquisition serves as the reconstruction target and retains its measurement noise. | 2,000 to 16,000 observed pixels in steps of 2,000. The script defaults to ten trials and five iterations. |

All experiments use 128 × 128 images. For the two denoising experiments, a noise level of 20 corresponds to a complex noise standard deviation of 20/255 on the normalized image. In the UAVSAR experiment, this value is used only for metric estimation.

## Data and outputs

The repository includes the Camera and Teddy input images in `data/`. For Peppers and Coins, place `peppers.png` and `coins.png` in `data/` or make them available on the MATLAB path. The MRI and UAVSAR scripts download missing data on first use and reuse the files in `data/m4raw_cache/` and `data/uavsar_cache/`, respectively. See [Data sources](DATA_LICENSES.md) for dataset information.

The synthetic and MRI scripts save results in `results/experiment1/` and `results/experiment2/`, respectively. The UAVSAR script writes directly to `results/`.

## Implementation notes

- [Default parameters](methods/default_hogkr_options.m) include 5 × 5 patches, a 13 × 13 search window, 12 similar patches, and a covariance shrinkage coefficient of 0.25.
- [Parameter selection](methods/development_select_lambda.m) uses the original image to evaluate candidate regularization weights. The experimental grid is 0.5, 1, 2, 4, 8, 16, and 32.
- [Quality metrics](methods/complex_quality_metrics.m) include complex PSNR, NMSE, and phase RMSE. Phase differences are wrapped to [−π, π]. Phase RMSE is evaluated over pixels whose original magnitude exceeds 5% of its peak.
- [Theory to code](THEORY_TO_CODE.md) relates the mathematical formulation to the MATLAB functions.
