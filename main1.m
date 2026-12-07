close all;
clear;
clc;

% Experiment 1: four complex images, three methods, and five noise levels.
% All methods receive and reconstruct the unchanged complex observation.

script_root = fileparts(mfilename('fullpath'));
addpath(fullfile(script_root, 'methods'));
output_dir = fullfile(script_root, 'results', 'experiment1');
if ~exist(output_dir, 'dir'), mkdir(output_dir); end

image_size = [128, 128];
phase_range = 4 * pi;
sigma_n_values = [10, 15, 20, 25, 30];
random_seed = 0;
num_iterations = 10;
num_trials = 5; % Set to 5 for the final paper.

image_specs(1) = struct('name', 'CC0', ...
    'file', fullfile(script_root, 'data', 'camera_cc0.png'));
image_specs(2) = struct('name', 'Teddy', ...
    'file', fullfile(script_root, 'data', ...
    'teddy_disparity_middlebury.png'));
image_specs(3) = struct('name', 'Peppers', ...
    'file', locate_image(script_root, 'peppers.png'));
image_specs(4) = struct('name', 'Coins', ...
    'file', locate_image(script_root, 'coins.png'));

method_names = {'OGLR', 'GGLR', 'HGKR'};
num_images = numel(image_specs);
num_methods = numel(method_names);
num_sigmas = numel(sigma_n_values);
metric_fields = {'complex_psnr', 'magnitude_psnr', ...
    'phase_rmse', 'nmse_db', 'runtime'};

for field_idx = 1:numel(metric_fields)
    raw_metrics.(metric_fields{field_idx}) = nan( ...
        num_images, num_methods, num_sigmas, num_trials);
end

opts_probe = default_hogkr_options(sigma_n_values(1) / 255);
if opts_probe.use_parallel && isempty(gcp('nocreate'))
    parpool('Processes', opts_probe.num_workers);
end

for image_idx = 1:num_images
    [img_reference, magnitude_reference, phase_reference, phase_info] = ...
        generate_self_related_complex_image( ...
        image_specs(image_idx).file, image_size, phase_range);

    for sigma_idx = 1:num_sigmas
        sigma_n = sigma_n_values(sigma_idx);
        noise_std = sigma_n / 255;

        for trial_idx = 1:num_trials
            rng(random_seed + 10000 * image_idx + ...
                100 * sigma_idx + trial_idx, 'twister');

            complex_noise = noise_std / sqrt(2) * ...
                (randn(size(img_reference)) + ...
                1i * randn(size(img_reference)));
            img_noisy = img_reference + complex_noise;
            opts = default_hogkr_options(noise_std);

            fprintf(['\n%s | sigma_n=%d | trial %d/%d\n'], ...
                image_specs(image_idx).name, sigma_n, ...
                trial_idx, num_trials);
            fprintf(['All methods use the same complete complex ', ...
                'observation without real/imaginary separation.\n']);

            % Existing OGLR-type conventional G in the original main1.
            [img_oglr, metrics_oglr, lambda_oglr, time_oglr, ...
                history_oglr, model_oglr] = run_iterative_g_denoising( ...
                img_noisy, img_reference, noise_std, opts, num_iterations);

            % GGLR: magnitude-guided real regularizer, full complex solve.
            [img_gglr, metrics_gglr, lambda_gglr, time_gglr, ...
                history_gglr, model_gglr] = ...
                run_iterative_gglr_denoising( ...
                img_noisy, img_reference, opts, num_iterations);

            % Proposed HGKR: Hermitian regularizer, full complex solve.
            [img_hogkr, metrics_hogkr, lambda_hogkr, time_hogkr, ...
                history_hogkr, model_hogkr] = ...
                run_iterative_h_denoising( ...
                img_noisy, img_reference, noise_std, opts, num_iterations);

            metric_set = {metrics_oglr, metrics_gglr, metrics_hogkr};
            runtime_set = [time_oglr, time_gglr, time_hogkr];
            for method_idx = 1:num_methods
                current = metric_set{method_idx};
                raw_metrics.complex_psnr(image_idx, method_idx, ...
                    sigma_idx, trial_idx) = current.complex_psnr;
                raw_metrics.magnitude_psnr(image_idx, method_idx, ...
                    sigma_idx, trial_idx) = current.magnitude_psnr;
                raw_metrics.phase_rmse(image_idx, method_idx, ...
                    sigma_idx, trial_idx) = current.phase_rmse;
                raw_metrics.nmse_db(image_idx, method_idx, ...
                    sigma_idx, trial_idx) = current.nmse_db;
                raw_metrics.runtime(image_idx, method_idx, ...
                    sigma_idx, trial_idx) = runtime_set(method_idx);
            end

            fprintf('OGLR  C-PSNR: %6.2f dB | lambda: %.4g\n', ...
                metrics_oglr.complex_psnr, lambda_oglr);
            fprintf('GGLR  C-PSNR: %6.2f dB | lambda: %.4g\n', ...
                metrics_gglr.complex_psnr, lambda_gglr);
            fprintf('HGKR  C-PSNR: %6.2f dB | lambda: %.4g\n', ...
                metrics_hogkr.complex_psnr, lambda_hogkr);

            if sigma_n == 25 && trial_idx == 1
                images = {img_reference, img_noisy, img_oglr, ...
                    img_gglr, img_hogkr};
                save_comparison(output_dir, image_specs(image_idx).name, ...
                    images, magnitude_reference);
            end

            if trial_idx == 1
                details(image_idx, sigma_idx).phase_reference = ...
                    phase_reference;
                details(image_idx, sigma_idx).phase_info = phase_info;
                details(image_idx, sigma_idx).history_oglr = history_oglr;
                details(image_idx, sigma_idx).history_gglr = history_gglr;
                details(image_idx, sigma_idx).history_hogkr = history_hogkr;
                details(image_idx, sigma_idx).model_oglr = model_oglr;
                details(image_idx, sigma_idx).model_gglr = model_gglr;
                details(image_idx, sigma_idx).model_hogkr = model_hogkr;
            end
        end
    end
end

for field_idx = 1:numel(metric_fields)
    field_name = metric_fields{field_idx};
    mean_metrics.(field_name) = mean( ...
        raw_metrics.(field_name), 4, 'omitnan');
end

table_cells = cell(num_images * num_methods, 2 + num_sigmas);
row_idx = 0;
for image_idx = 1:num_images
    for method_idx = 1:num_methods
        row_idx = row_idx + 1;
        table_cells{row_idx, 1} = image_specs(image_idx).name;
        table_cells{row_idx, 2} = method_names{method_idx};
        for sigma_idx = 1:num_sigmas
            table_cells{row_idx, sigma_idx + 2} = ...
                mean_metrics.complex_psnr( ...
                image_idx, method_idx, sigma_idx);
        end
    end
end

variable_names = [{'Image', 'Method'}, arrayfun( ...
    @(value) sprintf('sigma_%d', value), sigma_n_values, ...
    'UniformOutput', false)];
complex_psnr_table = cell2table(table_cells, ...
    'VariableNames', variable_names);
disp(complex_psnr_table);
writetable(complex_psnr_table, fullfile(output_dir, ...
    'experiment1_complex_psnr.csv'));

results.image_specs = image_specs;
results.method_names = method_names;
results.sigma_n_values = sigma_n_values;
results.noise_std_values = sigma_n_values / 255;
results.noise_model = ...
    'proper complex AWGN with E|n|^2=(sigma_n/255)^2';
results.num_iterations = num_iterations;
results.num_trials = num_trials;
results.random_seed = random_seed;
results.phase_range = phase_range;
results.raw_metrics = raw_metrics;
results.mean_metrics = mean_metrics;
results.complex_psnr_table = complex_psnr_table;
results.details = details;
save(fullfile(output_dir, 'experiment1_results.mat'), ...
    'results', '-v7.3');
fprintf('\nExperiment 1 results saved in results/experiment1/.\n');

function image_path = locate_image(script_root, filename)
candidates = {fullfile(script_root, 'data', filename), which(filename)};
image_path = '';
for idx = 1:numel(candidates)
    if ~isempty(candidates{idx}) && exist(candidates{idx}, 'file')
        image_path = candidates{idx};
        return;
    end
end
error(['Cannot find %s. Put it in data/ or on the MATLAB path.'], ...
    filename);
end

function save_comparison(output_dir, image_name, images, magnitude_reference)
% 将参考图、含噪图和三种方法的结果分别保存为独立图像
%
% 输出内容：
%   Reference、Noisy、OGLR、GGLR、HGKR
%   每个结果分别保存幅度图和相位图，共 10 张 PNG
%
% 幅度图统一显示在 [0,1] 范围内；
% 相位图统一显示在 [-pi,pi] 范围内；
% 低幅度区域的相位设为黑色，以避免显示无意义的相位。

names = {'reference', 'noisy', 'oglr', 'gglr', 'hgkr'};

% 将图像名称转换为适合文件名的格式
safe_name = lower(regexprep(image_name, '[^A-Za-z0-9]+', '_'));

% 使用参考图像定义统一的有效相位区域
phase_mask = magnitude_reference > ...
    0.05 * max(magnitude_reference(:));

% 相位颜色映射
phase_colormap = hsv(256);

for idx = 1:numel(images)

    current_image = images{idx};

    %% 保存幅度图

    magnitude_view = abs(current_image);

    % 所有方法采用相同的 [0,1] 显示范围
    magnitude_view = min(max(magnitude_view, 0), 1);

    magnitude_filename = fullfile(output_dir, ...
        sprintf('experiment1_%s_sigma25_%s_magnitude.png', ...
        safe_name, names{idx}));

    % 直接保存灰度图，不包含坐标轴、标题或白边
    imwrite(magnitude_view, magnitude_filename);

    %% 保存相位图

    phase_view = angle(current_image);

    % 将 [-pi,pi] 线性映射到颜色索引 [1,256]
    phase_index = round( ...
        (phase_view + pi) / (2 * pi) * 255) + 1;

    phase_index = min(max(phase_index, 1), 256);

    % 将相位转换为 HSV 彩色图像
    phase_rgb = ind2rgb(phase_index, phase_colormap);

    % 参考图低幅度区域的相位不可靠，统一显示为黑色
    invalid_mask = repmat(~phase_mask, [1, 1, 3]);
    phase_rgb(invalid_mask) = 0;

    phase_filename = fullfile(output_dir, ...
        sprintf('experiment1_%s_sigma25_%s_phase.png', ...
        safe_name, names{idx}));

    % 直接保存相位图，不包含坐标轴、标题或白边
    imwrite(phase_rgb, phase_filename);
end

fprintf('已分别保存 %s 在 sigma_n=25 时的 10 张结果图。\n', ...
    image_name);
end

% function save_comparison(output_dir, image_name, images, magnitude_reference)
% names = {'Reference', 'Noisy', 'OGLR', 'GGLR', 'HGKR'};
% phase_mask = magnitude_reference > ...
%     0.05 * max(magnitude_reference(:));
% safe_name = lower(regexprep(image_name, '[^A-Za-z0-9]+', '_'));
% 
% fig = figure('Color', 'w', 'Visible', 'on', ...
%     'Position', [50, 100, 1650, 650]);
% tiledlayout(2, 5, 'Padding', 'compact', 'TileSpacing', 'compact');
% for idx = 1:5
%     ax = nexttile;
%     imshow(abs(images{idx}), [0, 1], 'Parent', ax);
%     colormap(ax, gray(256));
%     title([names{idx}, ' magnitude']);
% end
% for idx = 1:5
%     ax = nexttile;
%     phase_view = angle(images{idx});
%     phase_view(~phase_mask) = 0;
%     imagesc(ax, phase_view, [-pi, pi]);
%     axis(ax, 'image');
%     axis(ax, 'off');
%     colormap(ax, hsv(256));
%     title([names{idx}, ' phase']);
% end
% safe_export_figure(fig, fullfile(output_dir, ...
%     ['experiment1_', safe_name, '_sigma25.png']), 300);
% savefig(fig, fullfile(output_dir, ...
%     ['experiment1_', safe_name, '_sigma25.fig']));
% end
