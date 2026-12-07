function [L, model] = assemble_metric_regularizer( ...
    height, width, m11, m22, m12, eta)
%ASSEMBLE_METRIC_REGULARIZER Discretize det(M)^(eta-1/2) M^(-1).

num_pixels = height * width;
det_metric = real(m11 .* m22 - abs(m12).^2);
positive_det = det_metric(det_metric > 0);
if isempty(positive_det)
    determinant_floor = 1e-14;
else
    determinant_floor = max(1e-14, 1e-10 * median(positive_det));
end
det_metric = max(det_metric, determinant_floor);
normalization = det_metric.^(eta - 0.5);
a11 = normalization .* m22 ./ det_metric;
a22 = normalization .* m11 ./ det_metric;
a12 = -normalization .* m12 ./ det_metric;
a21 = conj(a12);

tensor_scale = max(mean(real(a11 + a22)) / 2, eps);
a11 = a11 / tensor_scale;
a22 = a22 / tensor_scale;
a12 = a12 / tensor_scale;
a21 = a21 / tensor_scale;

horizontal_idx = (1:height * (width - 1)).';
D_x = sparse([horizontal_idx; horizontal_idx], ...
    [horizontal_idx; horizontal_idx + height], ...
    [-ones(numel(horizontal_idx), 1); ones(numel(horizontal_idx), 1)], ...
    num_pixels, num_pixels);
index_grid = reshape(1:num_pixels, height, width);
vertical_idx = index_grid(1:height-1, :);
vertical_idx = vertical_idx(:);
D_y = sparse([vertical_idx; vertical_idx], ...
    [vertical_idx; vertical_idx + 1], ...
    [-ones(numel(vertical_idx), 1); ones(numel(vertical_idx), 1)], ...
    num_pixels, num_pixels);
D_gradient = [D_x; D_y];

A = [spdiags(real(a11), 0, num_pixels, num_pixels), ...
    spdiags(a12, 0, num_pixels, num_pixels); ...
    spdiags(a21, 0, num_pixels, num_pixels), ...
    spdiags(real(a22), 0, num_pixels, num_pixels)];
L = D_gradient' * A * D_gradient;
L = (L + L') / 2;
laplacian_scale = max(mean(real(diag(L))), eps);
L = L / laplacian_scale;

model.tensor_scale = tensor_scale;
model.laplacian_scale = laplacian_scale;
model.min_metric_determinant = min(det_metric);
model.max_hermitian_error = norm(L - L', 'fro') / ...
    max(norm(L, 'fro'), eps);
end

