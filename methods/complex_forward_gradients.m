function [grad_x, grad_y] = complex_forward_gradients(img)
%COMPLEX_FORWARD_GRADIENTS 计算复值图像的一阶前向差分。

[height, width] = size(img);
grad_x = complex(zeros(height, width));
grad_y = complex(zeros(height, width));

grad_x(:, 1:width-1) = img(:, 2:width) - img(:, 1:width-1);
grad_y(1:height-1, :) = img(2:height, :) - img(1:height-1, :);

% 边界采用相邻有效差分，避免产生人为的零梯度。
if width > 1
    grad_x(:, width) = grad_x(:, width-1);
end
if height > 1
    grad_y(height, :) = grad_y(height-1, :);
end
end

