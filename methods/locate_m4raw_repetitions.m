function files = locate_m4raw_repetitions(data_dir, names)
%LOCATE_M4RAW_REPETITIONS 在缓存目录中定位指定的 M4Raw HDF5 文件。

files = cell(size(names));
for name_idx = 1:numel(names)
    match = dir(fullfile(data_dir, '**', names{name_idx}));
    if ~isempty(match)
        files{name_idx} = fullfile(match(1).folder, match(1).name);
    end
end
end

