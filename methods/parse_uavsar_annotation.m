function annotation = parse_uavsar_annotation(annotation_path)
%PARSE_UAVSAR_ANNOTATION Read dimensions needed for a UAVSAR .int raster.

text = fileread(annotation_path);
annotation.num_rows = read_numeric_value(text, ...
    'Slant Range Data Azimuth Lines');
annotation.num_cols = read_numeric_value(text, ...
    'Slant Range Data Range Samples');
annotation.bytes_per_pixel = read_numeric_value(text, ...
    'Interferogram Bytes Per Pixel');

annotation.num_rows = round(annotation.num_rows);
annotation.num_cols = round(annotation.num_cols);
annotation.bytes_per_pixel = round(annotation.bytes_per_pixel);
end

function value = read_numeric_value(text, key)
escaped_key = regexptranslate('escape', key);
expression = [escaped_key, '[^\r\n=]*=\s*', ...
    '([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)'];
token = regexp(text, expression, 'tokens', 'once');
if isempty(token)
    error('UAVSAR:AnnotationKeyMissing', ...
        'Could not find "%s" in the UAVSAR annotation.', key);
end
value = str2double(token{1});
if ~isfinite(value)
    error('UAVSAR:AnnotationValueInvalid', ...
        'Invalid numeric value for "%s".', key);
end
end

