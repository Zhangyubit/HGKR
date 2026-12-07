function save_complex_experiment_figures(output_dir, prefix, ...
    img_reference, img_noisy, img_G, img_H, history_G, history_H)
%SAVE_COMPLEX_EXPERIMENT_FIGURES 保存幅度、相位、误差、ROI 与收敛图。

images = {img_reference, img_noisy, img_G, img_H};
names = {'Reference', 'Noisy', 'Conventional G', 'Hermitian H'};
reference_magnitude = abs(img_reference);
phase_mask = reference_magnitude > 0.05 * max(reference_magnitude(:));

fig = figure('Color', 'w', 'Visible', 'on', ...
    'Position', [80, 100, 1500, 720]);
tiledlayout(2, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
for image_idx = 1:4
    ax = nexttile;
    imshow(abs(images{image_idx}), [0, 1], 'Parent', ax);
    colormap(ax, gray(256));
    title([names{image_idx}, ' magnitude']);
end
for image_idx = 1:4
    ax = nexttile;
    phase_view = angle(images{image_idx});
    phase_view(~phase_mask) = 0;
    imagesc(ax, phase_view, [-pi, pi]);
    axis(ax, 'image'); axis(ax, 'off');
    colormap(ax, hsv(256));
    title([names{image_idx}, ' wrapped phase']);
end
safe_export_figure(fig, fullfile(output_dir, ...
    [prefix, '_comparison.png']), 250);
savefig(fig, fullfile(output_dir, [prefix, '_comparison.fig']));

error_images = {img_noisy - img_reference, img_G - img_reference, ...
    img_H - img_reference};
error_names = {'Noisy', 'Conventional G', 'Hermitian H'};
complex_error_max = max([abs(error_images{1}(:)); ...
    abs(error_images{2}(:)); abs(error_images{3}(:))]);
fig_error = figure('Color', 'w', 'Visible', 'on', ...
    'Position', [100, 120, 1200, 720]);
tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
for image_idx = 1:3
    ax = nexttile;
    imagesc(ax, abs(error_images{image_idx}), [0, complex_error_max]);
    axis(ax, 'image'); axis(ax, 'off');
    colormap(ax, turbo(256)); colorbar(ax);
    title([error_names{image_idx}, ' complex error']);
end
for image_idx = 1:3
    ax = nexttile;
    phase_error = abs(angle(exp(1i * ...
        (angle(images{image_idx + 1}) - angle(img_reference)))));
    phase_error(~phase_mask) = 0;
    imagesc(ax, phase_error, [0, pi]);
    axis(ax, 'image'); axis(ax, 'off');
    colormap(ax, turbo(256)); colorbar(ax);
    title([error_names{image_idx}, ' phase error']);
end
safe_export_figure(fig_error, fullfile(output_dir, ...
    [prefix, '_errors.png']), 250);
savefig(fig_error, fullfile(output_dir, [prefix, '_errors.fig']));

[height, width] = size(img_reference);
roi_rows = floor(0.25 * height) + 1:floor(0.75 * height);
roi_cols = floor(0.25 * width) + 1:floor(0.75 * width);
fig_detail = figure('Color', 'w', 'Visible', 'on', ...
    'Position', [120, 140, 1500, 720]);
tiledlayout(2, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
for image_idx = 1:4
    ax = nexttile;
    imshow(abs(images{image_idx}(roi_rows, roi_cols)), [0, 1], ...
        'Parent', ax, 'InitialMagnification', 'fit');
    colormap(ax, gray(256));
    title([names{image_idx}, ' magnitude ROI']);
end
for image_idx = 1:4
    ax = nexttile;
    phase_roi = angle(images{image_idx}(roi_rows, roi_cols));
    mask_roi = phase_mask(roi_rows, roi_cols);
    phase_roi(~mask_roi) = 0;
    imagesc(ax, phase_roi, [-pi, pi]);
    axis(ax, 'image'); axis(ax, 'off');
    colormap(ax, hsv(256));
    title([names{image_idx}, ' phase ROI']);
end
safe_export_figure(fig_detail, fullfile(output_dir, ...
    [prefix, '_detail.png']), 300);
savefig(fig_detail, fullfile(output_dir, [prefix, '_detail.fig']));

num_iterations = numel(history_G.complex_psnr);
iteration_axis = 1:num_iterations;
fig_convergence = figure('Color', 'w', 'Visible', 'on', ...
    'Position', [140, 160, 1100, 430]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
ax = nexttile;
plot(ax, iteration_axis, history_G.complex_psnr, '-o', ...
    'LineWidth', 1.5, 'DisplayName', 'Conventional G'); hold(ax, 'on');
plot(ax, iteration_axis, history_H.complex_psnr, '-s', ...
    'LineWidth', 1.5, 'DisplayName', 'Hermitian H');
xlabel(ax, 'Iteration'); ylabel(ax, 'Complex PSNR (dB)');
grid(ax, 'on'); legend(ax, 'Location', 'best');
ax = nexttile;
plot(ax, iteration_axis, history_G.phase_rmse, '-o', ...
    'LineWidth', 1.5, 'DisplayName', 'Conventional G'); hold(ax, 'on');
plot(ax, iteration_axis, history_H.phase_rmse, '-s', ...
    'LineWidth', 1.5, 'DisplayName', 'Hermitian H');
xlabel(ax, 'Iteration'); ylabel(ax, 'Phase RMSE (rad)');
grid(ax, 'on'); legend(ax, 'Location', 'best');
safe_export_figure(fig_convergence, fullfile(output_dir, ...
    [prefix, '_convergence.png']), 250);
savefig(fig_convergence, fullfile(output_dir, ...
    [prefix, '_convergence.fig']));
end
