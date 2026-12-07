close all;
clear;
clc;

% 实验2：真实复值MRI数据去噪。
%
% 三次重复采集经过全局相位对齐后进行复数平均，得到参考图像；
% 随后添加已知强度的proper complex Gaussian noise作为含噪输入。
% OGLR、GGLR和HGKR均直接处理同一个完整复值观测。

script_root = fileparts(mfilename('fullpath'));
addpath(fullfile(script_root, 'methods'));

output_dir = fullfile(script_root, 'results', 'experiment2');
data_dir = fullfile(script_root, 'data', 'm4raw_cache');
if ~exist(output_dir, 'dir'), mkdir(output_dir); end

%% 实验参数

image_size = [128, 128];
epsilon_n = 20;
noise_std = epsilon_n / 255;
random_seed = 0;
num_iterations = 10;
rng(random_seed, 'twister');

%% 读取真实MRI复值数据

[img_reference, dataset_info] = ...
    load_m4raw_complex_reference(data_dir, image_size);

% 为完整复值参考图添加proper complex Gaussian noise：
% E|e_i|^2 = (epsilon_n/255)^2。
complex_noise = noise_std / sqrt(2) * ...
    (randn(size(img_reference)) + 1i * randn(size(img_reference)));
img_noisy = img_reference + complex_noise;

opts = default_hogkr_options(noise_std);

fprintf('实验2：真实复值MRI数据去噪（M4Raw）\n');
fprintf('图像尺寸：%d x %d | 迭代次数：%d\n', ...
    image_size(1), image_size(2), num_iterations);
fprintf('线圈：%d | 切片：%d | 参考图重复采集数：%d\n', ...
    dataset_info.coil_index, dataset_info.slice_index, ...
    dataset_info.num_repetitions);
fprintf('添加的proper complex Gaussian noise水平 epsilon_n：%.1f\n', ...
    epsilon_n);
fprintf(['OGLR、GGLR和HGKR使用相同的完整复值观测、初始值、', ...
    '迭代次数和lambda候选集。\n\n']);

if opts.use_parallel && isempty(gcp('nocreate'))
    parpool('Processes', opts.num_workers);
end

%% 原始含噪观测的指标

noisy_metrics = complex_quality_metrics(img_reference, img_noisy);
print_psnr_nmse('Noisy', noisy_metrics, NaN, 0);

%% OGLR：实值度量构图，完整复值信号求解

[img_oglr, metrics_oglr, lambda_oglr, time_oglr, ...
    history_oglr, model_oglr] = run_iterative_g_denoising( ...
    img_noisy, img_reference, noise_std, opts, num_iterations);

print_psnr_nmse('OGLR', metrics_oglr, lambda_oglr, time_oglr);

%% GGLR：梯度图拉普拉斯构图，完整复值信号求解

[img_gglr, metrics_gglr, lambda_gglr, time_gglr, ...
    history_gglr, model_gglr] = run_iterative_gglr_denoising( ...
    img_noisy, img_reference, opts, num_iterations);

print_psnr_nmse('GGLR', metrics_gglr, lambda_gglr, time_gglr);

%% HGKR：Hermitian度量构图，完整复值信号求解

[img_hgkr, metrics_hgkr, lambda_hgkr, time_hgkr, ...
    history_hgkr, model_hgkr] = run_iterative_h_denoising( ...
    img_noisy, img_reference, noise_std, opts, num_iterations);

print_psnr_nmse('HGKR', metrics_hgkr, lambda_hgkr, time_hgkr);

%% 仅输出PSNR和NMSE汇总

method_names = {'Noisy'; 'OGLR'; 'GGLR'; 'HGKR'};
psnr_values = [noisy_metrics.complex_psnr; ...
    metrics_oglr.complex_psnr; ...
    metrics_gglr.complex_psnr; ...
    metrics_hgkr.complex_psnr];
nmse_values = [noisy_metrics.nmse_db; ...
    metrics_oglr.nmse_db; ...
    metrics_gglr.nmse_db; ...
    metrics_hgkr.nmse_db];

metrics_table = table(method_names, psnr_values, nmse_values, ...
    'VariableNames', {'Method', 'PSNR_dB', 'NMSE_dB'});

fprintf('\n---------- MRI去噪结果 ----------\n');
disp(metrics_table);

writetable(metrics_table, fullfile(output_dir, ...
    'experiment2_psnr_nmse.csv'));

%% 分别保存每一幅幅度图和相位图，并保存NMSE对比图

images = {img_reference, img_noisy, img_oglr, img_gglr, img_hgkr};
image_names = {'reference', 'noisy', 'oglr', 'gglr', 'hgkr'};

save_mri_individual_figures(output_dir, images, image_names, ...
    img_reference, method_names, nmse_values);

%% 保存实验结果

results.dataset = dataset_info;
results.options = opts;
results.epsilon_n = epsilon_n;
results.noise_std = noise_std;
results.random_seed = random_seed;
results.num_iterations = num_iterations;

results.img_reference = img_reference;
results.img_noisy = img_noisy;
results.img_oglr = img_oglr;
results.img_gglr = img_gglr;
results.img_hgkr = img_hgkr;

results.metrics_table = metrics_table;
results.lambda_oglr = lambda_oglr;
results.lambda_gglr = lambda_gglr;
results.lambda_hgkr = lambda_hgkr;

results.history_oglr = retain_psnr_nmse(history_oglr);
results.history_gglr = retain_psnr_nmse(history_gglr);
results.history_hgkr = retain_psnr_nmse(history_hgkr);

results.model_oglr = model_oglr;
results.model_gglr = model_gglr;
results.model_hgkr = model_hgkr;

results.runtime_oglr = time_oglr;
results.runtime_gglr = time_gglr;
results.runtime_hgkr = time_hgkr;

save(fullfile(output_dir, 'experiment2_results.mat'), ...
    'results', '-v7.3');

fprintf('\n实验2的数值结果和独立图像已保存至 results/experiment2/。\n');

%% 局部函数

function print_psnr_nmse(method_name, metrics, lambda, runtime)
fprintf('%-6s | PSNR: %7.3f dB | NMSE: %8.3f dB', ...
    method_name, metrics.complex_psnr, metrics.nmse_db);
if isfinite(lambda)
    fprintf(' | lambda: %.4g', lambda);
end
if runtime > 0
    fprintf(' | time: %.2f s', runtime);
end
fprintf('\n');
end

function reduced_history = retain_psnr_nmse(history)
reduced_history.psnr = history.complex_psnr;
reduced_history.nmse_db = history.nmse_db;
reduced_history.lambda = history.lambda;
if isfield(history, 'best_iteration')
    reduced_history.best_iteration = history.best_iteration;
end
end
