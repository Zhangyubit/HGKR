function img_output = solve_complex_sampling( ...
    sampled_observation, sampling_mask, regularizer, ...
    lambda, delta, image_size)
%SOLVE_COMPLEX_SAMPLING 求解带像素选择采样的数据保真正则化模型。
%
% (Phi^H Phi + lambda*R + delta*I) f_hat = Phi^H y。
% 对选择采样，Phi^H Phi等于由sampling_mask构成的对角矩阵，
% Phi^H y等于sampled_observation。

N = prod(image_size);
P = spdiags(double(sampling_mask), 0, N, N);
A = P + lambda * regularizer + delta * speye(N);

img_output = reshape(A \ sampled_observation, image_size);
end
