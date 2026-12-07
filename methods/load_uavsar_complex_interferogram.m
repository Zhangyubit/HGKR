function [img_reference, info] = load_uavsar_complex_interferogram( ...
    cache_dir, target_size)
%LOAD_UAVSAR_COMPLEX_INTERFEROGRAM Download and crop a real UAVSAR product.
% The Harvard Forest HH .int file is an interleaved little-endian complex
% float32 interferogram. Crop selection uses magnitude texture only and is
% independent of both restoration algorithms and of the clean-reference loss.

if ~exist(cache_dir, 'dir')
    mkdir(cache_dir);
end

product_name = 'harvrd_18501_09063-002_09065-006_0001d_s01_L090_01';
file_stem = 'harvrd_18501_09063-002_09065-006_0001d_s01_L090HH_01';
base_url = ['https://uavsar.asf.alaska.edu/UA_', product_name, '/'];
ann_url = [base_url, file_stem, '.ann'];
int_url = [base_url, file_stem, '.int'];
ann_path = fullfile(cache_dir, [file_stem, '.ann']);
int_path = fullfile(cache_dir, [file_stem, '.int']);

download_if_missing(ann_url, ann_path, 'annotation file');
download_if_missing(int_url, int_path, ...
    'complex interferogram (about 185 MB)');

annotation = parse_uavsar_annotation(ann_path);
if annotation.bytes_per_pixel ~= 8
    error('Unexpected UAVSAR format: expected 8 bytes per complex pixel.');
end
file_info = dir(int_path);
expected_bytes = annotation.num_rows * annotation.num_cols * ...
    annotation.bytes_per_pixel;
if isempty(file_info) || file_info.bytes < expected_bytes
    error(['The downloaded .int file is incomplete. Expected at least ', ...
        '%d bytes but found %d. Delete it and run main3 again.'], ...
        expected_bytes, file_info.bytes);
end

target_height = target_size(1);
target_width = target_size(2);
if target_height > annotation.num_rows || target_width > annotation.num_cols
    error('Requested crop is larger than the UAVSAR raster.');
end

% Predetermined interior grid; selection depends only on robust log-magnitude
% texture, so it does not optimize G/H performance or inspect added noise.
row_margin = max(1, floor(0.05 * annotation.num_rows));
col_margin = max(1, floor(0.05 * annotation.num_cols));
row_limits = [row_margin, annotation.num_rows - target_height - row_margin + 1];
col_limits = [col_margin, annotation.num_cols - target_width - col_margin + 1];
candidate_rows = unique(round(linspace(row_limits(1), row_limits(2), 7)));
candidate_cols = unique(round(linspace(col_limits(1), col_limits(2), 7)));

best_score = -inf;
best_crop = [];
best_row = NaN;
best_col = NaN;
for row_idx = 1:numel(candidate_rows)
    for col_idx = 1:numel(candidate_cols)
        candidate = read_uavsar_complex_crop(int_path, ...
            annotation.num_cols, candidate_rows(row_idx), ...
            candidate_cols(col_idx), target_height, target_width);
        magnitude = abs(candidate);
        valid = isfinite(magnitude) & magnitude > 0;
        if mean(valid(:)) < 0.95
            continue;
        end
        values = magnitude(valid);
        robust_scale = median(values);
        log_magnitude = log1p(values / max(robust_scale, eps));
        score = percentile_local(log_magnitude, 90) - ...
            percentile_local(log_magnitude, 10);
        if score > best_score
            best_score = score;
            best_crop = candidate;
            best_row = candidate_rows(row_idx);
            best_col = candidate_cols(col_idx);
        end
    end
end
if isempty(best_crop)
    error('No valid finite UAVSAR crop was found.');
end

best_crop(~isfinite(best_crop)) = 0;
raw_magnitude = abs(best_crop);
positive_magnitude = raw_magnitude(raw_magnitude > 0);
normalization_scale = percentile_local(positive_magnitude, 99.5);
normalized = best_crop / max(normalization_scale, eps);

% Robust clipping prevents isolated SAR outliers from determining PSNR peak;
% the complex phase is preserved exactly at every nonzero pixel.
normalized_magnitude = abs(normalized);
outlier_mask = normalized_magnitude > 1;
normalized(outlier_mask) = normalized(outlier_mask) ./ ...
    normalized_magnitude(outlier_mask);
img_reference = normalized;

info.product_name = product_name;
info.file_stem = file_stem;
info.product_type = 'UAVSAR slant-range complex interferogram';
info.polarization = 'HH';
info.source_url = int_url;
info.annotation_url = ann_url;
info.num_rows = annotation.num_rows;
info.num_cols = annotation.num_cols;
info.bytes_per_pixel = annotation.bytes_per_pixel;
info.crop_row = best_row;
info.crop_col = best_col;
info.crop_height = target_height;
info.crop_width = target_width;
info.crop_selection = 'maximum robust log-magnitude texture on fixed 7x7 grid';
info.crop_score = best_score;
info.normalization_percentile = 99.5;
info.normalization_scale = normalization_scale;
info.reference_note = ['Acquired interferogram used as a reference for ', ...
    'controlled added-noise recovery; it is not noise-free ground truth.'];
end

function download_if_missing(url, destination, description)
if exist(destination, 'file')
    return;
end
fprintf('Downloading UAVSAR %s...\n', description);
temporary_path = [destination, '.part'];
if exist(temporary_path, 'file')
    delete(temporary_path);
end
try
    options = weboptions('Timeout', 600);
    websave(temporary_path, url, options);
    movefile(temporary_path, destination, 'f');
catch download_error
    if exist(temporary_path, 'file')
        delete(temporary_path);
    end
    error('UAVSAR:DownloadFailed', ...
        ['Automatic download failed: %s\nDownload this file manually:\n%s\n', ...
        'and place it at:\n%s'], download_error.message, url, destination);
end
end

function value = percentile_local(values, percentile)
values = sort(double(values(:)));
if isempty(values)
    value = NaN;
    return;
end
position = 1 + (numel(values) - 1) * percentile / 100;
lower_index = floor(position);
upper_index = ceil(position);
if lower_index == upper_index
    value = values(lower_index);
else
    fraction = position - lower_index;
    value = (1 - fraction) * values(lower_index) + ...
        fraction * values(upper_index);
end
end

