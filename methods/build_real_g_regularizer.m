function [L_G, model] = build_real_g_regularizer(stats, eta)
%BUILD_REAL_G_REGULARIZER 构造传统实值最优度量及其实正则算子。
% G*=g_tilde*g_tilde^T+(sigma_tilde^2+mu)I.

isotropic_term = stats.posterior_variance + stats.mu;
g11 = stats.mean_grad_x.^2 + isotropic_term;
g22 = stats.mean_grad_y.^2 + isotropic_term;
g12 = stats.mean_grad_x .* stats.mean_grad_y;
[L_G, model] = assemble_metric_regularizer( ...
    stats.height, stats.width, g11, g22, g12, eta);
model.method = 'Conventional-Real-G';
model.metric_is_real = true;
model.uses_full_complex_rhs = true;
model.guidance = stats.guidance;
model.estimation = stats.model;
model.max_imaginary_operator_ratio = norm(imag(L_G), 'fro') / ...
    max(norm(L_G, 'fro'), eps);
end

