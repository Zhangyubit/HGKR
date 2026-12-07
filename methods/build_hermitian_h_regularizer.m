function [L_H, model] = build_hermitian_h_regularizer(stats, eta)
%BUILD_HERMITIAN_H_REGULARIZER 构造完整最优 Hermitian H 正则算子。

h11 = abs(stats.mean_grad_x).^2 + stats.cov_11 + stats.mu;
h22 = abs(stats.mean_grad_y).^2 + stats.cov_22 + stats.mu;
h12 = stats.mean_grad_x .* conj(stats.mean_grad_y) + stats.cov_12;
[L_H, model] = assemble_metric_regularizer( ...
    stats.height, stats.width, h11, h22, h12, eta);
model.method = 'Hermitian-H';
model.metric_is_real = false;
model.uses_full_complex_input = true;
model.estimation = stats.model;
model.max_imaginary_operator_ratio = norm(imag(L_H), 'fro') / ...
    max(norm(L_H, 'fro'), eps);
end

