function [img_output, metrics_output, lambda_output, total_time, ...
    history, model_output] = run_iterative_h_denoising( ...
    img_noisy, img_reference, noise_std, opts, num_iterations)
%RUN_ITERATIVE_H_DENOISING 独立 Hermitian-H 后验与整体复数求解。

img_current = img_noisy;
total_time = 0;
best_score = -inf;
best_iteration = 1;
history = initialize_history(num_iterations);

for iteration_idx = 1:num_iterations
    iteration_timer = tic;
    h_stats = estimate_hermitian_h_statistics( ...
        img_current, noise_std, opts);
    [L_H, model_current] = build_hermitian_h_regularizer( ...
        h_stats, opts.eta);
    [img_current, metrics_current, lambda_current] = ...
        development_select_lambda(img_noisy, img_reference, L_H, ...
        opts.lambda_values, opts.delta);
    iteration_time = toc(iteration_timer);
    total_time = total_time + iteration_time;
    history = store_history(history, iteration_idx, metrics_current, ...
        lambda_current, iteration_time, total_time, model_current);

    if metrics_current.complex_psnr > best_score
        best_score = metrics_current.complex_psnr;
        best_image = img_current;
        best_metrics = metrics_current;
        best_lambda = lambda_current;
        best_model = model_current;
        best_iteration = iteration_idx;
    end

    fprintf(['HGKR iteration %2d/%2d | PSNR: %6.2f dB | ', ...
        'NMSE: %7.3f dB | lambda: %.4g | time: %.2f s\n'], ...
        iteration_idx, num_iterations, metrics_current.complex_psnr, ...
        metrics_current.nmse_db, lambda_current, iteration_time);
end

history.best_iteration = best_iteration;
history.best_complex_psnr = best_score;
if opts.select_best_iteration
    img_output = best_image;
    metrics_output = best_metrics;
    lambda_output = best_lambda;
    model_output = best_model;
else
    img_output = img_current;
    metrics_output = metrics_current;
    lambda_output = lambda_current;
    model_output = model_current;
end
end

function history = initialize_history(num_iterations)
history.complex_psnr = zeros(num_iterations, 1);
history.nmse_db = zeros(num_iterations, 1);
history.magnitude_psnr = zeros(num_iterations, 1);
history.phase_rmse = zeros(num_iterations, 1);
history.lambda = zeros(num_iterations, 1);
history.iteration_time = zeros(num_iterations, 1);
history.cumulative_time = zeros(num_iterations, 1);
history.imaginary_operator_ratio = zeros(num_iterations, 1);
history.hermitian_error = zeros(num_iterations, 1);
end

function history = store_history(history, index, metrics, lambda, ...
    iteration_time, cumulative_time, model)
history.complex_psnr(index) = metrics.complex_psnr;
history.nmse_db(index) = metrics.nmse_db;
history.magnitude_psnr(index) = metrics.magnitude_psnr;
history.phase_rmse(index) = metrics.phase_rmse;
history.lambda(index) = lambda;
history.iteration_time(index) = iteration_time;
history.cumulative_time(index) = cumulative_time;
history.imaginary_operator_ratio(index) = ...
    model.max_imaginary_operator_ratio;
history.hermitian_error(index) = model.max_hermitian_error;
end
