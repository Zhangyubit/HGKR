function stats = estimate_hermitian_h_statistics(img_complex, noise_std, opts)
%ESTIMATE_HERMITIAN_H_STATISTICS 估计 proper-complex 梯度后验。

% 任意实值图像是 Hermitian 模型的严格特例：复均值退化为实均值，
% full covariance 退化为 sigma_tilde^2 I，因而 H*=G*。
if isreal(img_complex)
    real_stats = estimate_real_g_statistics(img_complex, noise_std, opts);
    stats.height = real_stats.height;
    stats.width = real_stats.width;
    stats.mean_grad_x = complex(real_stats.mean_grad_x);
    stats.mean_grad_y = complex(real_stats.mean_grad_y);
    stats.cov_11 = real_stats.posterior_variance;
    stats.cov_22 = real_stats.posterior_variance;
    stats.cov_12 = complex(zeros(numel(real_stats.mean_grad_x), 1));
    stats.mu = real_stats.mu;
    stats.model = 'Hermitian posterior in its exact real-valued limit';
    stats.input_is_complex = false;
    return;
end

[height, width] = size(img_complex);
num_pixels = height * width;
[grad_x, grad_y] = complex_forward_gradients(img_complex);
img_pad = padarray(img_complex, ...
    [opts.patch_radius, opts.patch_radius], 'symmetric', 'both');
mean_grad_x = complex(zeros(num_pixels, 1));
mean_grad_y = complex(zeros(num_pixels, 1));
cov_11 = zeros(num_pixels, 1);
cov_22 = zeros(num_pixels, 1);
cov_12 = complex(zeros(num_pixels, 1));

if opts.use_parallel
    parfor pixel_idx = 1:num_pixels
        [row_idx, col_idx] = ind2sub([height, width], pixel_idx);
        [posterior_mean, posterior_covariance] = ...
            estimate_hermitian_h_at_pixel(img_pad, grad_x, grad_y, ...
            row_idx, col_idx, noise_std, opts);
        mean_grad_x(pixel_idx) = posterior_mean(1);
        mean_grad_y(pixel_idx) = posterior_mean(2);
        cov_11(pixel_idx) = real(posterior_covariance(1, 1));
        cov_22(pixel_idx) = real(posterior_covariance(2, 2));
        cov_12(pixel_idx) = posterior_covariance(1, 2);
    end
else
    for pixel_idx = 1:num_pixels
        [row_idx, col_idx] = ind2sub([height, width], pixel_idx);
        [posterior_mean, posterior_covariance] = ...
            estimate_hermitian_h_at_pixel(img_pad, grad_x, grad_y, ...
            row_idx, col_idx, noise_std, opts);
        mean_grad_x(pixel_idx) = posterior_mean(1);
        mean_grad_y(pixel_idx) = posterior_mean(2);
        cov_11(pixel_idx) = real(posterior_covariance(1, 1));
        cov_22(pixel_idx) = real(posterior_covariance(2, 2));
        cov_12(pixel_idx) = posterior_covariance(1, 2);
    end
end

stats.height = height;
stats.width = width;
stats.mean_grad_x = mean_grad_x;
stats.mean_grad_y = mean_grad_y;
stats.cov_11 = cov_11;
stats.cov_22 = cov_22;
stats.cov_12 = cov_12;
stats.mu = opts.mu;
stats.model = 'proper complex Gaussian posterior with full covariance';
stats.input_is_complex = ~isreal(img_complex);
end
