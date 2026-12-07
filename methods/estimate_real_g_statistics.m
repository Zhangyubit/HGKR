function stats = estimate_real_g_statistics(img_complex, noise_std, opts)
%ESTIMATE_REAL_G_STATISTICS 按传统实值模型独立估计 G。
% 对实输入，G 直接使用原实图；对复输入，G 使用 magnitude=abs(img_complex)
% 作为实值引导，因此相位不参与 G 的度量估计。最终恢复仍对原复数观测
% 一次性求解，既不取 real(img_complex)，也不拆分实部和虚部。

[height, width] = size(img_complex);
num_pixels = height * width;
if isreal(img_complex)
    guidance = real(img_complex);
    guidance_description = 'the original real input';
else
    guidance = abs(img_complex);
    guidance_description = 'abs(complex input)';
end
[grad_x, grad_y] = complex_forward_gradients(guidance);
grad_x = real(grad_x);
grad_y = real(grad_y);
guidance_pad = padarray(guidance, ...
    [opts.patch_radius, opts.patch_radius], 'symmetric', 'both');
mean_grad_x = zeros(num_pixels, 1);
mean_grad_y = zeros(num_pixels, 1);
posterior_variance = zeros(num_pixels, 1);

if opts.use_parallel
    parfor pixel_idx = 1:num_pixels
        [row_idx, col_idx] = ind2sub([height, width], pixel_idx);
        [posterior_mean, variance_value] = estimate_real_g_at_pixel( ...
            guidance_pad, grad_x, grad_y, row_idx, col_idx, ...
            noise_std, opts);
        mean_grad_x(pixel_idx) = posterior_mean(1);
        mean_grad_y(pixel_idx) = posterior_mean(2);
        posterior_variance(pixel_idx) = variance_value;
    end
else
    for pixel_idx = 1:num_pixels
        [row_idx, col_idx] = ind2sub([height, width], pixel_idx);
        [posterior_mean, variance_value] = estimate_real_g_at_pixel( ...
            guidance_pad, grad_x, grad_y, row_idx, col_idx, ...
            noise_std, opts);
        mean_grad_x(pixel_idx) = posterior_mean(1);
        mean_grad_y(pixel_idx) = posterior_mean(2);
        posterior_variance(pixel_idx) = variance_value;
    end
end

stats.height = height;
stats.width = width;
stats.mean_grad_x = mean_grad_x;
stats.mean_grad_y = mean_grad_y;
stats.posterior_variance = posterior_variance;
stats.mu = opts.mu;
stats.model = 'real OGLR-type posterior estimated from magnitude guidance';
stats.guidance = guidance_description;
stats.input_is_complex = ~isreal(img_complex);
end
