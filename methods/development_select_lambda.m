function [best_img, best_metrics, best_lambda, solve_time] = ...
    development_select_lambda(img_noisy, img_clean, regularizer, ...
    lambda_values, delta)
%DEVELOPMENT_SELECT_LAMBDA 仅用于复值实验开发阶段的参考图像参数选择。
% 正式论文实验必须用独立验证集固定 lambda，不能在测试真值上选择。

best_score = -inf;
best_img = [];
best_metrics = [];
best_lambda = NaN;
solve_time = 0;

for lambda_idx = 1:numel(lambda_values)
    lambda = lambda_values(lambda_idx);
    solve_timer = tic;
    img_candidate = solve_complex_denoising( ...
        img_noisy, regularizer, lambda, delta);
    solve_time = solve_time + toc(solve_timer);

    candidate_metrics = complex_quality_metrics(img_clean, img_candidate);
    score = candidate_metrics.complex_psnr;

    if score > best_score
        best_score = score;
        best_img = img_candidate;
        best_metrics = candidate_metrics;
        best_lambda = lambda;
    end
end
end
