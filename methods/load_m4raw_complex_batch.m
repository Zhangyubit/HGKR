function [reference_images, sample_info, info] = ...
    load_m4raw_complex_batch(data_dir, target_size, ...
    requested_num_slices, requested_num_coils)
%LOAD_M4RAW_COMPLEX_BATCH Build a fixed batch of acquired complex MR images.
% Three repeated T1 acquisitions are globally phase aligned and averaged.
% Slice selection is symmetric about the volume center. Coil selection uses
% only acquisition energy and never inspects restoration performance.

sample_url = ['https://ssd.mathworks.com/supportfiles/medical/', ...
    'M4Raw_sample.zip'];
zip_path = fullfile(data_dir, 'M4Raw_sample.zip');
repetition_names = {'2022061003_T101.h5', '2022061003_T102.h5', ...
    '2022061003_T103.h5'};

if ~exist(data_dir, 'dir'), mkdir(data_dir); end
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
        'cached zip and run main3 again.']);
end

num_repetitions = numel(files);
raw_kspace = h5read(files{1}, '/kspace');
if isstruct(raw_kspace) && isfield(raw_kspace, 'r') && ...
        isfield(raw_kspace, 'i')
    kspace = complex(raw_kspace.r, raw_kspace.i);
elseif isnumeric(raw_kspace) && ~isreal(raw_kspace)
    kspace = raw_kspace;
else
    error('Unsupported /kspace representation in %s.', files{1});
end
kspace = ifftshift(ifftshift(kspace, 1), 2);
first_volume = fftshift(fftshift(ifft2(double(kspace)), 1), 2);
clear raw_kspace kspace;

if ndims(first_volume) < 4
    error('Expected M4Raw dimensions [readout, phase, coil, slice].');
end
available_coils = size(first_volume, 3);
available_slices = size(first_volume, 4);
num_slices = min(requested_num_slices, available_slices);
num_coils = min(requested_num_coils, available_coils);

center_slice = floor(available_slices / 2) + 1;
if num_slices == 1
    slice_indices = center_slice;
else
    half_span = min(3, floor((available_slices - 1) / 2));
    slice_indices = unique(round(linspace(center_slice - half_span, ...
        center_slice + half_span, num_slices)));
end
slice_indices = max(1, min(available_slices, slice_indices));
num_slices = numel(slice_indices);

coil_energy = zeros(available_coils, 1);
for coil_idx = 1:available_coils
    selected = first_volume(:, :, coil_idx, slice_indices);
    coil_energy(coil_idx) = sum(abs(selected(:)).^2);
end
[~, coil_order] = sort(coil_energy, 'descend');
coil_indices = sort(coil_order(1:num_coils));

num_references = num_slices * num_coils;
sample_slice = zeros(num_references, 1);
sample_coil = zeros(num_references, 1);
sample_counter = 0;
for slice_position = 1:num_slices
    for coil_position = 1:num_coils
        sample_counter = sample_counter + 1;
        sample_slice(sample_counter) = slice_indices(slice_position);
        sample_coil(sample_counter) = coil_indices(coil_position);
    end
end

reconstructed = cell(num_repetitions, num_references);
for sample_idx = 1:num_references
    reconstructed{1, sample_idx} = first_volume(:, :, ...
        sample_coil(sample_idx), sample_slice(sample_idx));
end
clear first_volume;

for repetition_idx = 2:num_repetitions
    raw_kspace = h5read(files{repetition_idx}, '/kspace');
    if isstruct(raw_kspace) && isfield(raw_kspace, 'r') && ...
            isfield(raw_kspace, 'i')
        kspace = complex(raw_kspace.r, raw_kspace.i);
    elseif isnumeric(raw_kspace) && ~isreal(raw_kspace)
        kspace = raw_kspace;
    else
        error('Unsupported /kspace representation in %s.', ...
            files{repetition_idx});
    end
    kspace = ifftshift(ifftshift(kspace, 1), 2);
    current_volume = fftshift(fftshift(ifft2(double(kspace)), 1), 2);
    clear raw_kspace kspace;
    for sample_idx = 1:num_references
        reconstructed{repetition_idx, sample_idx} = ...
            current_volume(:, :, sample_coil(sample_idx), ...
            sample_slice(sample_idx));
    end
    clear current_volume;
end

reference_images = cell(num_references, 1);
for sample_idx = 1:num_references
    phase_reference = reconstructed{1, sample_idx};
    aligned_sum = phase_reference;
    for repetition_idx = 2:num_repetitions
        current = reconstructed{repetition_idx, sample_idx};
        phase_offset = angle(sum(conj(phase_reference(:)) .* current(:)));
        aligned_sum = aligned_sum + current * exp(-1i * phase_offset);
    end
    image = aligned_sum / num_repetitions;
    image = complex(imresize(real(image), target_size, 'bicubic'), ...
        imresize(imag(image), target_size, 'bicubic'));
    image = image / max(max(abs(image(:))), eps);
    reference_images{sample_idx} = image;
end

sample_id = (1:num_references).';
sample_info = table(sample_id, sample_slice, sample_coil, ...
    'VariableNames', {'sample_id', 'slice_index', 'coil_index'});
info.name = 'M4Raw T1 acquired complex MRI batch';
info.doi = '10.5281/zenodo.8056074';
info.license = 'CC BY 4.0';
info.sample_url = sample_url;
info.source_files = files;
info.num_repetitions = num_repetitions;
info.available_slices = available_slices;
info.available_coils = available_coils;
info.selected_slices = slice_indices;
info.selected_coils = coil_indices;
info.selection_rule = ['slices symmetric about volume center; ', ...
    'coils with highest acquisition energy over selected slices'];
info.reference_construction = ['single-coil complex IFFT; global phase ', ...
    'alignment; average of three repeated acquisitions; per-image scaling'];
end
