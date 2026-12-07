function [posterior_mean, posterior_covariance] = ...
    estimate_hermitian_h_at_pixel(img_pad, grad_x, grad_y, ...
    row_idx, col_idx, noise_std, opts)
%ESTIMATE_HERMITIAN_H_AT_PIXEL 完整复梯度后验及 Hermitian 协方差。

patch_radius = opts.patch_radius;
search_radius = opts.search_radius;
[height, width] = size(grad_x);
reference_patch = img_pad(row_idx:row_idx + 2 * patch_radius, ...
    col_idx:col_idx + 2 * patch_radius);
row_min = max(1, row_idx - search_radius);
row_max = min(height, row_idx + search_radius);
col_min = max(1, col_idx - search_radius);
col_max = min(width, col_idx + search_radius);
[candidate_rows, candidate_cols] = ndgrid(row_min:row_max, col_min:col_max);
candidate_rows = candidate_rows(:);
candidate_cols = candidate_cols(:);
distances = zeros(numel(candidate_rows), 1);
phase_factors = complex(ones(numel(candidate_rows), 1));

for candidate_idx = 1:numel(candidate_rows)
    rr = candidate_rows(candidate_idx);
    cc = candidate_cols(candidate_idx);
    candidate_patch = img_pad(rr:rr + 2 * patch_radius, ...
        cc:cc + 2 * patch_radius);
    if opts.phase_align
        correlation = candidate_patch(:)' * reference_patch(:);
        if abs(correlation) > eps
            phase_factors(candidate_idx) = correlation / abs(correlation);
        end
    end
    aligned_patch = phase_factors(candidate_idx) * candidate_patch;
    difference = aligned_patch - reference_patch;
    distances(candidate_idx) = mean(abs(difference(:)).^2);
end

num_selected = min(opts.num_similar, numel(candidate_rows));
[~, selected_idx] = mink(distances, num_selected);
linear_idx = sub2ind([height, width], ...
    candidate_rows(selected_idx), candidate_cols(selected_idx));
selected_phase = phase_factors(selected_idx);
samples = [grad_x(linear_idx).'; grad_y(linear_idx).'];
samples = samples .* repmat(selected_phase.', [2, 1]);
sample_mean = mean(samples, 2);
centered = samples - sample_mean;
if num_selected > 1
    sample_covariance = centered * centered' / (num_selected - 1);
else
    sample_covariance = zeros(2);
end

theoretical_noise_covariance = noise_std^2 * [2, 1; 1, 2];
rho = opts.covariance_shrinkage;
error_covariance = (1 - rho) * sample_covariance + ...
    rho * theoretical_noise_covariance;
error_covariance = project_hermitian_positive_definite( ...
    error_covariance, noise_std, opts.covariance_floor);
prior_precision = eye(2) / opts.prior_variance;
error_precision = error_covariance \ eye(2);
posterior_covariance = (prior_precision + ...
    num_selected * error_precision) \ eye(2);
posterior_covariance = (posterior_covariance + ...
    posterior_covariance') / 2;
posterior_mean = posterior_covariance * error_precision * sum(samples, 2);
end

function matrix_pd = project_hermitian_positive_definite( ...
    matrix_in, noise_std, user_floor)
matrix_in = (matrix_in + matrix_in') / 2;
[vectors, values] = eig(matrix_in);
values = real(diag(values));
floor_value = max(user_floor, 1e-3 * noise_std^2);
values = max(values, floor_value);
matrix_pd = vectors * diag(values) * vectors';
matrix_pd = (matrix_pd + matrix_pd') / 2;
end

