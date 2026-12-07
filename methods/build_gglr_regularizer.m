function [L_GGLR, model] = build_gglr_regularizer(img_guidance)
%BUILD_GGLR_REGULARIZER Build GGLR from magnitude guidance.
% The real symmetric operator acts on the unchanged complex observation.

guidance = abs(img_guidance);
[height, width] = size(guidance);
num_pixels = height * width;
index_grid = reshape(1:num_pixels, height, width);

left = index_grid(:, 1:end-1);
right = index_grid(:, 2:end);
top = index_grid(1:end-1, :);
bottom = index_grid(2:end, :);
edge_i = [left(:); top(:)];
edge_j = [right(:); bottom(:)];

D_x = sparse([left(:); left(:)], [left(:); right(:)], ...
    [-ones(numel(left), 1); ones(numel(left), 1)], ...
    num_pixels, num_pixels);
D_y = sparse([top(:); top(:)], [top(:); bottom(:)], ...
    [-ones(numel(top), 1); ones(numel(top), 1)], ...
    num_pixels, num_pixels);

alpha_x = D_x * guidance(:);
alpha_y = D_y * guidance(:);
difference_x = alpha_x(edge_i) - alpha_x(edge_j);
difference_y = alpha_y(edge_i) - alpha_y(edge_j);

sigma_x_sq = max(mean(abs(difference_x))^2, eps);
sigma_y_sq = max(mean(abs(difference_y))^2, eps);
edge_distance = difference_x.^2 ./ sigma_x_sq + ...
    difference_y.^2 ./ sigma_y_sq;
edge_weight = exp(-edge_distance);

W_gradient = sparse([edge_i; edge_j], [edge_j; edge_i], ...
    [edge_weight; edge_weight], num_pixels, num_pixels);
L_gradient = spdiags(sum(W_gradient, 2), 0, ...
    num_pixels, num_pixels) - W_gradient;

L_GGLR = D_x' * L_gradient * D_x + ...
    D_y' * L_gradient * D_y;
L_GGLR = (L_GGLR + L_GGLR') / 2;
operator_scale = max(mean(real(diag(L_GGLR))), eps);
L_GGLR = L_GGLR / operator_scale;

model.method = 'GGLR';
model.guidance = 'magnitude of complete complex estimate';
model.uses_full_complex_rhs = true;
model.operator_scale = operator_scale;
model.max_hermitian_error = norm(L_GGLR - L_GGLR', 'fro') / ...
    max(norm(L_GGLR, 'fro'), eps);
model.max_imaginary_operator_ratio = norm(imag(L_GGLR), 'fro') / ...
    max(norm(L_GGLR, 'fro'), eps);
end

