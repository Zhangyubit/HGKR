function [img_reference, info] = load_m4raw_complex_reference( ...
    data_dir, target_size)
%LOAD_M4RAW_COMPLEX_REFERENCE 从 M4Raw 原始 k-space 构造复值参考图像。
% 使用同一T1扫描的三个重复采集，做全局相位对齐后复数平均。

sample_url = ['https://ssd.mathworks.com/supportfiles/medical/', ...
    'M4Raw_sample.zip'];
zip_path = fullfile(data_dir, 'M4Raw_sample.zip');
repetition_names = {'2022061003_T101.h5', '2022061003_T102.h5', ...
    '2022061003_T103.h5'};

if ~exist(data_dir, 'dir')
    mkdir(data_dir);
end

files = locate_m4raw_repetitions(data_dir, repetition_names);
if any(cellfun(@isempty, files))
    if ~exist(zip_path, 'file')
        fprintf('Downloading M4Raw sample (about 100 MB)...\n');
        websave(zip_path, sample_url);
    end
    fprintf('Extracting M4Raw sample...\n');
    unzip(zip_path, data_dir);
    files = locate_m4raw_repetitions(data_dir, repetition_names);
end
if any(cellfun(@isempty, files))
    error(['M4Raw files were not found after extraction. Delete the ', ...
        'cached zip and run main2 again.']);
end

num_repetitions = numel(files);
reconstructed = cell(num_repetitions, 1);
coil_index = [];
slice_index = [];

for repetition_idx = 1:num_repetitions
    raw_kspace = h5read(files{repetition_idx}, '/kspace');
    if isstruct(raw_kspace) && isfield(raw_kspace, 'r') && ...
            isfield(raw_kspace, 'i')
        kspace = complex(raw_kspace.r, raw_kspace.i);
    elseif isnumeric(raw_kspace) && ~isreal(raw_kspace)
        kspace = raw_kspace;
    else
        error('Unsupported /kspace representation in %s.', files{repetition_idx});
    end

    % 与 MathWorks M4Raw 示例一致：先将 k-space 原点移至角点，
    % 对前两个维度做 IFFT，再把图像中心移回矩阵中心。
    kspace = ifftshift(ifftshift(kspace, 1), 2);
    coil_images = ifft2(double(kspace));
    coil_images = fftshift(fftshift(coil_images, 1), 2);

    if repetition_idx == 1
        slice_index = floor(size(coil_images, 4) / 2) + 1;
        slice_stack = coil_images(:, :, :, slice_index);
        coil_energy = squeeze(sum(sum(abs(slice_stack).^2, 1), 2));
        [~, coil_index] = max(coil_energy);
    end
    reconstructed{repetition_idx} = ...
        coil_images(:, :, coil_index, slice_index);
end

reference_phase = reconstructed{1};
aligned_sum = reference_phase;
for repetition_idx = 2:num_repetitions
    current = reconstructed{repetition_idx};
    phase_offset = angle(sum(conj(reference_phase(:)) .* current(:)));
    aligned_sum = aligned_sum + current * exp(-1i * phase_offset);
end
img_reference = aligned_sum / num_repetitions;

img_reference = complex( ...
    imresize(real(img_reference), target_size, 'bicubic'), ...
    imresize(imag(img_reference), target_size, 'bicubic'));
img_reference = img_reference / max(max(abs(img_reference(:))), eps);

info.name = 'M4Raw T1 raw k-space sample';
info.doi = '10.5281/zenodo.8056074';
info.license = 'CC BY 4.0';
info.sample_url = sample_url;
info.source_files = files;
info.coil_index = coil_index;
info.slice_index = slice_index;
info.num_repetitions = num_repetitions;
info.reference_construction = ...
    'single-coil complex IFFT; global phase alignment; 3-repeat average';
end
