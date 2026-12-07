function crop = read_uavsar_complex_crop(file_path, full_width, ...
    start_row, start_col, crop_height, crop_width)
%READ_UAVSAR_COMPLEX_CROP Read an interleaved complex-float UAVSAR window.
% UAVSAR complex rasters are headerless, row-major, little-endian files with
% float32 real/imaginary pairs (8 bytes per complex pixel).

file_id = fopen(file_path, 'r', 'ieee-le');
if file_id < 0
    error('Could not open UAVSAR complex raster: %s', file_path);
end
cleanup = onCleanup(@() fclose(file_id));

crop = complex(zeros(crop_height, crop_width));
bytes_per_complex_pixel = 8;
for local_row = 1:crop_height
    source_row = start_row + local_row - 1;
    pixel_offset = (source_row - 1) * full_width + (start_col - 1);
    status = fseek(file_id, pixel_offset * bytes_per_complex_pixel, 'bof');
    if status ~= 0
        error('Failed to seek to row %d in UAVSAR raster.', source_row);
    end
    raw = fread(file_id, [2, crop_width], 'single=>double');
    if size(raw, 2) ~= crop_width
        error('Unexpected end of UAVSAR raster at row %d.', source_row);
    end
    crop(local_row, :) = complex(raw(1, :), raw(2, :));
end
end

