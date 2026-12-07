function save_mri_individual_figures(output_dir, images, image_names, ...
    img_reference, method_names, nmse_values)
%SAVE_MRI_INDIVIDUAL_FIGURES 分别保存MRI幅度图、相位图和NMSE对比图。

if numel(images) ~= numel(image_names)
    error('images与image_names的数量必须相同。');
end

reference_magnitude = abs(img_reference);
phase_mask = reference_magnitude > ...
    0.05 * max(reference_magnitude(:));

% 所有幅度图使用相同显示范围，保证视觉比较公平。
magnitude_max = max(cellfun(@(img) max(abs(img(:))), images));

for image_idx = 1:numel(images)
    current_image = images{image_idx};
    current_name = lower(image_names{image_idx});

    % 单独保存幅度图。
    fig_magnitude = figure('Color', 'w', 'Visible', 'off', ...
        'Position', [100, 100, 560, 500]);
    ax = axes(fig_magnitude);
    imagesc(ax, abs(current_image), [0, magnitude_max]);
    axis(ax, 'image');
    axis(ax, 'off');
    colormap(ax, gray(256));
    safe_export_figure(fig_magnitude, fullfile(output_dir, ...
        ['experiment2_', current_name, '_magnitude.png']), 300);
    close(fig_magnitude);

    % 单独保存包裹相位图；参考幅度很低处的相位不参与显示。
    phase_view = angle(current_image);
    phase_view(~phase_mask) = 0;

    fig_phase = figure('Color', 'w', 'Visible', 'off', ...
        'Position', [100, 100, 560, 500]);
    ax = axes(fig_phase);
    imagesc(ax, phase_view, [-pi, pi]);
    axis(ax, 'image');
    axis(ax, 'off');
    colormap(ax, hsv(256));
    safe_export_figure(fig_phase, fullfile(output_dir, ...
        ['experiment2_', current_name, '_phase.png']), 300);
    close(fig_phase);
end

% NMSE柱状图：数值越低、越负表示误差越小。
fig_nmse = figure('Color', 'w', 'Visible', 'off', ...
    'Position', [100, 100, 700, 500]);
ax = axes(fig_nmse);
bar_handle = bar(ax, nmse_values, 0.68, ...
    'FaceColor', 'flat', 'EdgeColor', 'none');
bar_handle.CData = [0.55, 0.55, 0.55; ...
    0.20, 0.45, 0.75; ...
    0.85, 0.45, 0.15; ...
    0.25, 0.65, 0.35];
set(ax, 'XTick', 1:numel(method_names), ...
    'XTickLabel', method_names, ...
    'FontName', 'Times New Roman', 'FontSize', 11);
ylabel(ax, 'NMSE (dB)');
grid(ax, 'on');
box(ax, 'on');

value_span = max(nmse_values) - min(nmse_values);
vertical_offset = 0.025 * max(value_span, 1);
for value_idx = 1:numel(nmse_values)
    text(ax, value_idx, nmse_values(value_idx) + vertical_offset, ...
        sprintf('%.2f', nmse_values(value_idx)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontName', 'Times New Roman', 'FontSize', 10);
end

safe_export_figure(fig_nmse, fullfile(output_dir, ...
    'experiment2_nmse_comparison.png'), 300);
savefig(fig_nmse, fullfile(output_dir, ...
    'experiment2_nmse_comparison.fig'));
close(fig_nmse);
end
