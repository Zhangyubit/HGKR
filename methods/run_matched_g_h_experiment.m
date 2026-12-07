function output = run_matched_g_h_experiment( ...
    img_noisy, img_reference, noise_std, opts, num_iterations)
%RUN_MATCHED_G_H_EXPERIMENT 公平运行独立 Real-G 与 Hermitian-H。

if ~isreal(img_noisy)
    imaginary_input_ratio = norm(imag(img_noisy(:))) / ...
        max(norm(img_noisy(:)), eps);
else
    imaginary_input_ratio = 0;
end
fprintf('Complex-input imaginary-energy ratio: %.3e\n', ...
    imaginary_input_ratio);
fprintf(['Conventional G estimates a real metric from abs(y), while both ', ...
    'solvers receive the unchanged complex y.\n']);

fprintf('\n---------- Conventional real-domain G on complex signal ----------\n');
[img_G, metrics_G, lambda_G, time_G, history_G, model_G] = ...
    run_iterative_g_denoising(img_noisy, img_reference, noise_std, ...
    opts, num_iterations);
print_complex_metrics('Iterative-G', metrics_G, time_G, lambda_G);
fprintf('Selected G iteration: %d/%d\n', ...
    history_G.best_iteration, num_iterations);

fprintf('\n---------- Proposed Hermitian H ----------\n');
[img_H, metrics_H, lambda_H, time_H, history_H, model_H] = ...
    run_iterative_h_denoising(img_noisy, img_reference, noise_std, ...
    opts, num_iterations);
print_complex_metrics('Iterative-H', metrics_H, time_H, lambda_H);
fprintf('Selected H iteration: %d/%d\n', ...
    history_H.best_iteration, num_iterations);

fprintf('\n---------- Matched G/H conclusion ----------\n');
fprintf('H minus G C-PSNR:      %+7.3f dB\n', ...
    metrics_H.complex_psnr - metrics_G.complex_psnr);
fprintf('H minus G Mag-PSNR:    %+7.3f dB\n', ...
    metrics_H.magnitude_psnr - metrics_G.magnitude_psnr);
fprintf('H minus G Phase-RMSE: %+7.4f rad (negative is better)\n', ...
    metrics_H.phase_rmse - metrics_G.phase_rmse);
fprintf('Runtime ratio H/G: %.3f\n', time_H / time_G);
fprintf('G/H Hermitian errors: %.3e / %.3e\n', ...
    model_G.max_hermitian_error, model_H.max_hermitian_error);
fprintf('G/H imaginary-operator ratios: %.3e / %.3e\n', ...
    model_G.max_imaginary_operator_ratio, ...
    model_H.max_imaginary_operator_ratio);

output.img_G = img_G;
output.img_H = img_H;
output.metrics_G = metrics_G;
output.metrics_H = metrics_H;
output.lambda_G = lambda_G;
output.lambda_H = lambda_H;
output.time_G = time_G;
output.time_H = time_H;
output.history_G = history_G;
output.history_H = history_H;
output.model_G = model_G;
output.model_H = model_H;
output.imaginary_input_ratio = imaginary_input_ratio;
end
