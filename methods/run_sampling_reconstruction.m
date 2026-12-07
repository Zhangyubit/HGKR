function [img_output, result] = run_sampling_reconstruction( ...
    method_name, sampled_observation, sampling_mask, img_initial, ...
    img_reference, noise_std, opts, lambda_values, num_iterations)
%RUN_SAMPLING_RECONSTRUCTION 运行一种方法的迭代采样重构。
%
% 为了与旧run_matched_g_h_experiment保持一致，当前开发版本在每次
% 迭代中利用完整参考信号选择lambda，并在全部迭代中保留最低MSE结果。
% 论文最终实验应在独立验证数据上选择并冻结lambda和迭代次数。

img_current = img_initial;
best_mse = inf;
best_psnr = -inf;
best_lambda = lambda_values(1);
best_iteration = 1;
best_image = img_initial;

history.mse = zeros(num_iterations, 1);
history.psnr = zeros(num_iterations, 1);
history.lambda = zeros(num_iterations, 1);

for iteration_idx = 1:num_iterations
    switch upper(method_name)
        case 'OGLR'
            stats = estimate_real_g_statistics( ...
                img_current, noise_std, opts);
            [regularizer, ~] = ...
                build_real_g_regularizer(stats, opts.eta);

        case 'GGLR'
            regularizer = build_complex_gglr_regularizer( ...
                img_current, size(img_current));

        case 'HGKR'
            stats = estimate_hermitian_h_statistics( ...
                img_current, noise_std, opts);
            [regularizer, ~] = ...
                build_hermitian_h_regularizer(stats, opts.eta);

        otherwise
            error('未知方法：%s', method_name);
    end

    iteration_best_mse = inf;
    iteration_best_image = img_current;
    iteration_best_lambda = lambda_values(1);

    for lambda_idx = 1:numel(lambda_values)
        lambda = lambda_values(lambda_idx);

        candidate = solve_complex_sampling( ...
            sampled_observation, sampling_mask, regularizer, ...
            lambda, opts.delta, size(img_current));

        error_vector = candidate(:) - img_reference(:);
        candidate_mse = mean(abs(error_vector).^2);

        if candidate_mse < iteration_best_mse
            iteration_best_mse = candidate_mse;
            iteration_best_image = candidate;
            iteration_best_lambda = lambda;
        end
    end

    img_current = iteration_best_image;
    iteration_psnr = 10 * log10(1 / max(iteration_best_mse, eps));

    history.mse(iteration_idx) = iteration_best_mse;
    history.psnr(iteration_idx) = iteration_psnr;
    history.lambda(iteration_idx) = iteration_best_lambda;

    if iteration_best_mse < best_mse
        best_mse = iteration_best_mse;
        best_psnr = iteration_psnr;
        best_lambda = iteration_best_lambda;
        best_iteration = iteration_idx;
        best_image = iteration_best_image;
    end
end

img_output = best_image;
result.mse = best_mse;
result.psnr = best_psnr;
result.lambda = best_lambda;
result.iteration = best_iteration;
result.history = history;
end
