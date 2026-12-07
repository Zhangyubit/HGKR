function img_initial = initialize_complex_sampling( ...
    sampled_observation, sampling_mask, image_size, delta)
%INITIALIZE_COMPLEX_SAMPLING 三种方法共用的复值图调和初始化。

height = image_size(1);
width = image_size(2);
N = height * width;
index_grid = reshape(1:N, height, width);

vertical_a = index_grid(1:end-1, :);
vertical_b = index_grid(2:end, :);
horizontal_a = index_grid(:, 1:end-1);
horizontal_b = index_grid(:, 2:end);

edge_a = [vertical_a(:); horizontal_a(:)];
edge_b = [vertical_b(:); horizontal_b(:)];
W = sparse([edge_a; edge_b], [edge_b; edge_a], 1, N, N);
L0 = spdiags(sum(W, 2), 0, N, N) - W;

P = spdiags(double(sampling_mask), 0, N, N);
initial_weight = 1e-2;
A = P + initial_weight * L0 + delta * speye(N);

% MATLAB反斜杠可以直接求解复值线性系统，无需拆分实部和虚部。
img_initial = reshape(A \ sampled_observation, image_size);
end
