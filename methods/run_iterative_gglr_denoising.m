function [img_output, metrics_output, lambda_output, total_time, ...
    history, model_output] = run_iterative_gglr_denoising( ...
    img_noisy, img_reference, opts, num_iterations)
%RUN_ITERATIVE_GGLR_DENOISING GGLR with an unchanged complex right-hand side.

img_current = img_noisy;
total_time = 0;
best_score = -inf;
best_iteration = 1;

history.complex_psnr = zeros(num_iterations, 1);
history.nmse_db = zeros(num_iterations, 1);
history.magnitude_psnr = zeros(num_iterations, 1);
history.phase_rmse = zeros(num_iterations, 1);
history.lambda = zeros(num_iterations, 1);
history.iteration_time = zeros(num_iterations, 1);
history.cumulative_time = zeros(num_iterations, 1);

for iteration_idx = 1:num_iterations
    iteration_timer = tic;
    [L_GGLR, model_current] = build_gglr_regularizer(img_current);
    [img_current, metrics_current, lambda_current] = ...
        development_select_lambda(img_noisy, img_reference, ...
        L_GGLR, opts.lambda_values, opts.delta);
    iteration_time = toc(iteration_timer);
    total_time = total_time + iteration_time;

    history.complex_psnr(iteration_idx) = metrics_current.complex_psnr;
    history.nmse_db(iteration_idx) = metrics_current.nmse_db;
    history.magnitude_psnr(iteration_idx) = ...
        metrics_current.magnitude_psnr;
    history.phase_rmse(iteration_idx) = metrics_current.phase_rmse;
    history.lambda(iteration_idx) = lambda_current;
    history.iteration_time(iteration_idx) = iteration_time;
    history.cumulative_time(iteration_idx) = total_time;

    if metrics_current.complex_psnr > best_score
        best_score = metrics_current.complex_psnr;
        best_image = img_current;
        best_metrics = metrics_current;
        best_lambda = lambda_current;
        best_model = model_current;
        best_iteration = iteration_idx;
    end

    fprintf(['GGLR iteration %2d/%2d | PSNR: %6.2f dB | ', ...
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
