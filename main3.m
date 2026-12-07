close all;
clear;
clc;

% 实验3：真实含噪UAVSAR复信号的缺失样本重构
%
% 完整采集信号本身含有真实测量噪声，本文将它作为待重构的目标信号。
% 程序不会再向该信号叠加任何人工噪声。
% OGLR、GGLR和HGKR均由相同的M个采样点恢复完整复值信号。

script_root = fileparts(mfilename('fullpath'));
addpath(fullfile(script_root, 'methods'));

output_dir = fullfile(script_root, 'results');
data_dir = fullfile(script_root, 'data', 'uavsar_cache');
if ~exist(output_dir, 'dir'), mkdir(output_dir); end

%% 实验参数

image_size = [128, 128];
N = prod(image_size);
sample_sizes = 2000:2000:16000;
num_trials = 10;
num_iterations = 5;
random_seed = 0;
representative_M = 16000;

% 该参数仅供OGLR/HGKR的统计度量估计器使用，不会用于生成噪声。
metric_sigma = 20;
metric_noise_std = metric_sigma / 255;

%% 读取并归一化完整UAVSAR复值信号

[img_original, dataset_info] = ...
    load_uavsar_complex_interferogram(data_dir, image_size);

normalization_factor = max(abs(img_original(:)));
img_original = img_original / max(normalization_factor, eps);
f_original = img_original(:);

opts = default_hogkr_options(metric_noise_std);
opts.select_best_iteration = true;

% 沿用旧实验的候选集合。当前程序与旧代码相同，利用完整参考信号
% 选择lambda和最佳迭代，仅适合算法开发。论文最终结果应使用独立
% 验证数据冻结这些参数。
lambda_values = opts.lambda_values;

if opts.use_parallel && isempty(gcp('nocreate'))
    parpool('Processes', opts.num_workers);
end

fprintf('实验3：真实含噪UAVSAR复信号的缺失样本重构\n');
fprintf('图像尺寸：%d x %d，N=%d\n', ...
    image_size(1), image_size(2), N);
fprintf('产品：%s，极化：%s\n', ...
    dataset_info.product_name, dataset_info.polarization);
fprintf('没有添加任何人工噪声。\n');
fprintf('度量估计参数sigma=%.1f，迭代次数=%d。\n\n', ...
    metric_sigma, num_iterations);

%% 预分配实验结果

method_names = {'OGLR', 'GGLR', 'HGKR'};
num_methods = numel(method_names);
num_M = numel(sample_sizes);

mse_trials = zeros(num_trials, num_M, num_methods);
psnr_trials = zeros(num_trials, num_M, num_methods);
lambda_trials = zeros(num_trials, num_M, num_methods);
iteration_trials = zeros(num_trials, num_M, num_methods);

representative_mask = [];
representative_images = cell(1, num_methods);

%% 不同采样点数下的重构实验

for trial_idx = 1:num_trials
    rng(random_seed + trial_idx - 1, 'twister');

    % 使用同一随机排列构造嵌套采样集：M增加时保留之前的采样点。
    sampling_order = randperm(N);

    fprintf('---------- 第 %d/%d 次随机实验 ----------\n', ...
        trial_idx, num_trials);

    for m_idx = 1:num_M
        M = sample_sizes(m_idx);

        sampling_mask = false(N, 1);
        sampling_mask(sampling_order(1:M)) = true;

        % Phi^H y在像素选择采样下可写成N维向量：
        % 采样位置保留观测值，未采样位置为0。
        sampled_observation = zeros(N, 1);
        sampled_observation(sampling_mask) = ...
            f_original(sampling_mask);

        % 三种方法必须使用完全相同的初始复值插值结果。
        img_initial = initialize_complex_sampling( ...
            sampled_observation, sampling_mask, ...
            image_size, opts.delta);

        for method_idx = 1:num_methods
            method_name = method_names{method_idx};

            [img_reconstructed, method_result] = ...
                run_sampling_reconstruction( ...
                method_name, sampled_observation, sampling_mask, ...
                img_initial, img_original, metric_noise_std, ...
                opts, lambda_values, num_iterations);

            mse_trials(trial_idx, m_idx, method_idx) = ...
                method_result.mse;
            psnr_trials(trial_idx, m_idx, method_idx) = ...
                method_result.psnr;
            lambda_trials(trial_idx, m_idx, method_idx) = ...
                method_result.lambda;
            iteration_trials(trial_idx, m_idx, method_idx) = ...
                method_result.iteration;

            if trial_idx == 1 && M == representative_M
                representative_images{method_idx} = ...
                    img_reconstructed;
            end
        end

        if trial_idx == 1 && M == representative_M
            representative_mask = sampling_mask;
        end

        fprintf(['M=%4d | MSE OGLR/GGLR/HGKR: ', ...
            '%.4e / %.4e / %.4e\n'], M, ...
            mse_trials(trial_idx, m_idx, 1), ...
            mse_trials(trial_idx, m_idx, 2), ...
            mse_trials(trial_idx, m_idx, 3));
    end
end

%% 统计均值和标准差

mse_mean = squeeze(mean(mse_trials, 1));
mse_std = squeeze(std(mse_trials, 0, 1));
psnr_mean = squeeze(mean(psnr_trials, 1));
psnr_std = squeeze(std(psnr_trials, 0, 1));

%% 绘制完整信号重构MSE曲线

fig_curve = figure('Color', 'w', 'Visible', 'on', ...
    'Position', [100, 100, 720, 500]);
markers = {'o', 's', '^'};
colors = lines(num_methods);

for method_idx = 1:num_methods
    errorbar(sample_sizes, mse_mean(:, method_idx), ...
        mse_std(:, method_idx), ['-' markers{method_idx}], ...
        'Color', colors(method_idx, :), 'LineWidth', 1.6, ...
        'MarkerSize', 6, 'CapSize', 5, ...
        'DisplayName', method_names{method_idx});
    hold on;
end

xlabel('Number of observed samples, M');
ylabel('Reconstruction MSE');
xticks(sample_sizes);
grid on;
legend('Location', 'northeast');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);

safe_export_figure(fig_curve, ...
    fullfile(output_dir, 'experiment3_mse_vs_M.png'), 300);
savefig(fig_curve, ...
    fullfile(output_dir, 'experiment3_mse_vs_M.fig'));

%% 绘制M=16000时的代表性复值重构结果

if ~isempty(representative_mask)
    sampled_view = zeros(N, 1);
    sampled_view(representative_mask) = ...
        f_original(representative_mask);

    images = {img_original, reshape(sampled_view, image_size), ...
        representative_images{1}, representative_images{2}, ...
        representative_images{3}};
    names = {'Original acquired signal', 'Observed samples', ...
        'OGLR', 'GGLR', 'HGKR'};

    phase_mask = abs(img_original) > ...
        0.05 * max(abs(img_original(:)));

    fig_images = figure('Color', 'w', 'Visible', 'on', ...
        'Position', [80, 100, 1500, 620]);
    tiledlayout(2, 5, 'Padding', 'compact', ...
        'TileSpacing', 'compact');

    for image_idx = 1:numel(images)
        ax = nexttile;
        imagesc(ax, abs(images{image_idx}), [0, 1]);
        axis(ax, 'image'); axis(ax, 'off');
        colormap(ax, gray(256));
        title(names{image_idx});
    end

    for image_idx = 1:numel(images)
        ax = nexttile;
        phase_view = angle(images{image_idx});
        if image_idx ~= 2
            phase_view(~phase_mask) = 0;
        end
        imagesc(ax, phase_view, [-pi, pi]);
        axis(ax, 'image'); axis(ax, 'off');
        colormap(ax, hsv(256));
        title([names{image_idx}, ' phase']);
    end

    safe_export_figure(fig_images, ...
        fullfile(output_dir, 'experiment3_reconstruction_M400.png'), 300);
    savefig(fig_images, ...
        fullfile(output_dir, 'experiment3_reconstruction_M400.fig'));
end

%% 输出并保存结果

results_table = table(sample_sizes(:), ...
    mse_mean(:, 1), mse_std(:, 1), ...
    mse_mean(:, 2), mse_std(:, 2), ...
    mse_mean(:, 3), mse_std(:, 3), ...
    psnr_mean(:, 1), psnr_mean(:, 2), psnr_mean(:, 3), ...
    'VariableNames', {'M', ...
    'OGLR_MSE', 'OGLR_MSE_STD', ...
    'GGLR_MSE', 'GGLR_MSE_STD', ...
    'HGKR_MSE', 'HGKR_MSE_STD', ...
    'OGLR_PSNR', 'GGLR_PSNR', 'HGKR_PSNR'});

disp(results_table);
writetable(results_table, ...
    fullfile(output_dir, 'experiment3_metrics.csv'));

results.dataset = dataset_info;
results.image_size = image_size;
results.sample_sizes = sample_sizes;
results.num_trials = num_trials;
results.num_iterations = num_iterations;
results.metric_sigma = metric_sigma;
results.img_original = img_original;
results.mse_trials = mse_trials;
results.mse_mean = mse_mean;
results.mse_std = mse_std;
results.psnr_trials = psnr_trials;
results.psnr_mean = psnr_mean;
results.psnr_std = psnr_std;
results.lambda_trials = lambda_trials;
results.iteration_trials = iteration_trials;
results.representative_M = representative_M;
results.representative_mask = representative_mask;
results.representative_images = representative_images;
results.table = results_table;

save(fullfile(output_dir, 'experiment3_sampling_results.mat'), ...
    'results', '-v7.3');

fprintf('\n实验完成，所有结果已保存到results文件夹。\n');
