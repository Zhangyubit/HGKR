function regularizer = build_complex_gglr_regularizer( ...
    img_complex, image_size)
%BUILD_COMPLEX_GGLR_REGULARIZER 构造复值梯度图拉普拉斯正则算子。
% 权重使用复梯度差的模平方，不对实部和虚部分别处理。

height = image_size(1);
width = image_size(2);
N = height * width;
index_grid = reshape(1:N, height, width);

horizontal_a = index_grid(:, 1:end-1);
horizontal_b = index_grid(:, 2:end);
D_x = sparse([horizontal_a(:); horizontal_a(:)], ...
    [horizontal_a(:); horizontal_b(:)], ...
    [-ones(numel(horizontal_a), 1); ones(numel(horizontal_a), 1)], ...
    N, N);

vertical_a = index_grid(1:end-1, :);
vertical_b = index_grid(2:end, :);
D_y = sparse([vertical_a(:); vertical_a(:)], ...
    [vertical_a(:); vertical_b(:)], ...
    [-ones(numel(vertical_a), 1); ones(numel(vertical_a), 1)], ...
    N, N);

neighbor_a = [vertical_a(:); horizontal_a(:)];
neighbor_b = [vertical_b(:); horizontal_b(:)];

f = img_complex(:);
gradient_x = D_x * f;
gradient_y = D_y * f;

distance = ...
    abs(gradient_x(neighbor_a) - gradient_x(neighbor_b)).^2 + ...
    abs(gradient_y(neighbor_a) - gradient_y(neighbor_b)).^2;

positive_distance = distance(distance > 0);
if isempty(positive_distance)
    bandwidth = 1;
else
    bandwidth = max(median(positive_distance), eps);
end

weight = exp(-distance / bandwidth);
W = sparse([neighbor_a; neighbor_b], [neighbor_b; neighbor_a], ...
    [weight; weight], N, N);
L_gradient = spdiags(sum(W, 2), 0, N, N) - W;

regularizer = D_x' * L_gradient * D_x + ...
    D_y' * L_gradient * D_y;
regularizer = (regularizer + regularizer') / 2;

% 统一平均对角尺度，减小lambda量纲差异。
regularizer_scale = mean(real(diag(regularizer)));
regularizer = regularizer / max(regularizer_scale, eps);
end
