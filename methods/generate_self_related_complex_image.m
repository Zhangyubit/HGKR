function [img_complex, magnitude_img, phase_img, info] = ...
    generate_self_related_complex_image(magnitude_path, image_size, ...
    phase_range)
%GENERATE_SELF_RELATED_COMPLEX_IMAGE 构造幅相相关的复值图像。
%
% 幅度 m 来自 camera 图像，相位也完全由 camera 自身生成：
%
%   m_s = G_sigma1 * m,
%
%   q_d = G_sigma2 * (partial_x m_s - partial_y m_s) / sqrt(2),
%
%   q = q_0 + beta q_d,
%
%   phi = phase_range * q / max(abs(q)),
%
%   f = m .* exp(1i * phi).
%
% q_0 描述对象的低频幅度结构，q_d 描述同一对象的平滑方向结构。
% 方向分量使幅度梯度和相位梯度不再处处平行，从而产生可估计的
% Hermitian 复梯度耦合，但不引入任何外部相位图像。

magnitude_img = im2double(imread(magnitude_path));

if size(magnitude_img, 3) > 1
    magnitude_img = rgb2gray(magnitude_img);
end

magnitude_img = imresize(magnitude_img, image_size, 'bicubic');
magnitude_img = magnitude_img - min(magnitude_img(:));
magnitude_img = magnitude_img / max(max(magnitude_img(:)), eps);

%% 参数

sigma_base = 2.5;
sigma_direction = 2.5;
direction_weight = 0.2;

valid_mask = magnitude_img > ...
    0.05 * max(magnitude_img(:));

%% 1. camera 的低频对象结构

smooth_magnitude = imgaussfilt( ...
    magnitude_img, sigma_base, 'Padding', 'symmetric');

base_component = smooth_magnitude;

if any(valid_mask(:))
    base_component = base_component - ...
        mean(base_component(valid_mask));
else
    base_component = base_component - ...
        mean(base_component(:));
end

%% 2. camera 自身的方向结构

% central difference，避免引入额外工具箱函数。
kernel_x = 0.5 * [-1, 0, 1];
kernel_y = kernel_x.';

gradient_x = imfilter( ...
    smooth_magnitude, kernel_x, ...
    'symmetric', 'conv');

gradient_y = imfilter( ...
    smooth_magnitude, kernel_y, ...
    'symmetric', 'conv');

direction_component = ...
    (gradient_x - gradient_y) / sqrt(2);

direction_component = imgaussfilt( ...
    direction_component, sigma_direction, ...
    'Padding', 'symmetric');

if any(valid_mask(:))
    direction_component = direction_component - ...
        mean(direction_component(valid_mask));
else
    direction_component = direction_component - ...
        mean(direction_component(:));
end

%% 3. 对两个分量进行尺度匹配

if any(valid_mask(:))
    base_scale = std(base_component(valid_mask));
    direction_scale = std(direction_component(valid_mask));
else
    base_scale = std(base_component(:));
    direction_scale = std(direction_component(:));
end

direction_component = direction_component * ...
    base_scale / max(direction_scale, eps);

%% 4. 构造幅相相关的平滑相位

phase_feature = base_component + ...
    direction_weight * direction_component;

phase_feature = phase_feature / ...
    max(max(abs(phase_feature(:))), eps);

phase_img = phase_range * phase_feature;

%% 5. 构造整体复值图信号

img_complex = magnitude_img .* exp(1i * phase_img);

%% 保存相位模型信息

info.description = ...
    sprintf(['phi=phase_range*normalize[G_{%.1f}*m+', ...
    '%.2f*G_{%.1f}*(partial_x-partial_y)(G_{%.1f}*m)/sqrt(2)]'], ...
    sigma_base, direction_weight, sigma_direction, sigma_base);

info.phase_range = phase_range;
info.base_smoothing_sigma = sigma_base;
info.direction_smoothing_sigma = sigma_direction;
info.direction_weight = direction_weight;


end
