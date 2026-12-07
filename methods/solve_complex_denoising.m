function img_restored = solve_complex_denoising( ...
    img_noisy, regularizer, lambda, delta)
%SOLVE_COMPLEX_DENOISING 对完整复图信号执行一次线性求解。

[height, width] = size(img_noisy);
num_pixels = height * width;
system_matrix = speye(num_pixels) + ...
    lambda * (regularizer + delta * speye(num_pixels));
img_restored = reshape(system_matrix \ img_noisy(:), height, width);
end

