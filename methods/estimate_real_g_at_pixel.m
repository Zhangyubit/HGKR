function [posterior_mean, posterior_variance] = ...
    estimate_real_g_at_pixel(guidance_pad, grad_x, grad_y, ...
    row_idx, col_idx, noise_std, opts)
%ESTIMATE_REAL_G_AT_PIXEL 传统实值、各向同性 Gaussian 梯度后验。

patch_radius = opts.patch_radius;
search_radius = opts.search_radius;
[height, width] = size(grad_x);
reference_patch = guidance_pad( ...
    row_idx:row_idx + 2 * patch_radius, ...
    col_idx:col_idx + 2 * patch_radius);
row_min = max(1, row_idx - search_radius);
row_max = min(height, row_idx + search_radius);
col_min = max(1, col_idx - search_radius);
col_max = min(width, col_idx + search_radius);
[candidate_rows, candidate_cols] = ndgrid(row_min:row_max, col_min:col_max);
candidate_rows = candidate_rows(:);
candidate_cols = candidate_cols(:);
distances = zeros(numel(candidate_rows), 1);

for candidate_idx = 1:numel(candidate_rows)
    rr = candidate_rows(candidate_idx);
    cc = candidate_cols(candidate_idx);
    candidate_patch = guidance_pad(rr:rr + 2 * patch_radius, ...
        cc:cc + 2 * patch_radius);
    difference = candidate_patch - reference_patch;
    distances(candidate_idx) = mean(difference(:).^2);
end

num_selected = min(opts.num_similar, numel(candidate_rows));
[~, selected_idx] = mink(distances, num_selected);
linear_idx = sub2ind([height, width], ...
    candidate_rows(selected_idx), candidate_cols(selected_idx));
gradient_samples = [grad_x(linear_idx).'; grad_y(linear_idx).'];
sample_mean = mean(gradient_samples, 2);
centered = gradient_samples - sample_mean;
if num_selected > 1
    sample_variance = sum(centered(:).^2) / (2 * (num_selected - 1));
else
    sample_variance = 0;
end

% 实 OGLR 型各向同性梯度噪声近似。
theoretical_gradient_variance = 2 * noise_std^2;
rho = opts.covariance_shrinkage;
error_variance = (1 - rho) * sample_variance + ...
    rho * theoretical_gradient_variance;
variance_floor = max(opts.covariance_floor, ...
    1e-3 * theoretical_gradient_variance);
error_variance = max(error_variance, variance_floor);
posterior_variance = 1 / (1 / opts.prior_variance + ...
    num_selected / error_variance);
posterior_mean = (posterior_variance / error_variance) * ...
    sum(gradient_samples, 2);
end

