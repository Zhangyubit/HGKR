close all;
clear;
clc;

% Quick structural test before running the full 128-by-128 experiments.
script_root = fileparts(mfilename('fullpath'));
addpath(fullfile(script_root, 'methods'));
rng(7, 'twister');

image_size = [16, 16];
[xx, yy] = meshgrid(linspace(-1, 1, image_size(2)), ...
    linspace(-1, 1, image_size(1)));
img_reference = exp(-2 * (xx.^2 + yy.^2)) .* ...
    exp(1i * pi * (0.6 * xx.^2 - 0.4 * yy + 0.2 * xx .* yy));
noise_std = 10 / 255;
img_noisy = img_reference + noise_std / sqrt(2) * ...
    (randn(image_size) + 1i * randn(image_size));

opts = default_hogkr_options(noise_std);
opts.patch_radius = 1;
opts.search_radius = 2;
opts.num_similar = 4;
opts.lambda_values = 1;
opts.use_parallel = false;
opts.select_best_iteration = false;

g_stats = estimate_real_g_statistics(img_noisy, noise_std, opts);
[L_G, model_G] = build_real_g_regularizer(g_stats, opts.eta);
h_stats = estimate_hermitian_h_statistics(img_noisy, noise_std, opts);
[L_H, model_H] = build_hermitian_h_regularizer(h_stats, opts.eta);
[L_GGLR, model_GGLR] = build_gglr_regularizer(img_noisy);
img_G = solve_complex_denoising(img_noisy, L_G, 1, opts.delta);
img_H = solve_complex_denoising(img_noisy, L_H, 1, opts.delta);
img_GGLR = solve_complex_denoising(img_noisy, L_GGLR, 1, opts.delta);

assert(isreal(L_G), 'Real-G operator must be real.');
assert(model_G.uses_full_complex_rhs, ...
    'G must report complete complex right-hand-side usage.');
assert(norm(L_G - L_G', 'fro') / max(norm(L_G, 'fro'), eps) < 1e-10, ...
    'Real-G operator is not symmetric/Hermitian.');
assert(norm(L_H - L_H', 'fro') / max(norm(L_H, 'fro'), eps) < 1e-10, ...
    'Hermitian-H operator is not Hermitian.');
assert(isreal(L_GGLR) && model_GGLR.uses_full_complex_rhs, ...
    'GGLR must use a real operator with the full complex right-hand side.');
assert(norm(L_GGLR - L_GGLR', 'fro') / ...
    max(norm(L_GGLR, 'fro'), eps) < 1e-10, ...
    'GGLR operator is not symmetric/Hermitian.');
assert(~isreal(img_G) && ~isreal(img_GGLR) && ~isreal(img_H), ...
    'All outputs must retain complex values.');
assert(all(isfinite(real(img_G(:)))) && all(isfinite(imag(img_G(:)))), ...
    'Real-G output contains nonfinite values.');
assert(all(isfinite(real(img_H(:)))) && all(isfinite(imag(img_H(:)))), ...
    'Hermitian-H output contains nonfinite values.');
assert(all(isfinite(real(img_GGLR(:)))) && ...
    all(isfinite(imag(img_GGLR(:)))), ...
    'GGLR output contains nonfinite values.');

fprintf('G imaginary-operator ratio: %.3e\n', ...
    model_G.max_imaginary_operator_ratio);
fprintf('H imaginary-operator ratio: %.3e\n', ...
    model_H.max_imaginary_operator_ratio);

% Exact real-data reduction, including signed/noisy real samples.
real_reference = abs(img_reference);
real_noisy = real_reference + 0.01 * randn(image_size);
[real_G, metrics_real_G] = run_iterative_g_denoising( ...
    real_noisy, real_reference, noise_std, opts, 1);
[real_H, metrics_real_H] = run_iterative_h_denoising( ...
    real_noisy, real_reference, noise_std, opts, 1);
relative_real_reduction_error = norm(real_G(:) - real_H(:)) / ...
    max(norm(real_G(:)), eps);
assert(relative_real_reduction_error < 1e-12, ...
    'H does not reduce exactly to G for real-valued data.');
assert(abs(metrics_real_G.complex_psnr - ...
    metrics_real_H.complex_psnr) < 1e-12, ...
    'Real-data G/H metrics are inconsistent.');
fprintf('Real-data H-to-G reduction error: %.3e\n', ...
    relative_real_reduction_error);
fprintf('HGKR structural and real-reduction self-tests passed.\n');
