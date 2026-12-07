function print_complex_metrics(method_name, metrics, runtime_seconds, lambda)
%PRINT_COMPLEX_METRICS 以统一格式输出实验指标。

if nargin < 4
    lambda = NaN;
end

fprintf(['%-20s NMSE: %7.3f dB | C-PSNR: %6.2f dB | ', ...
    'Mag-PSNR: %6.2f dB | Phase-RMSE: %6.4f rad | ', ...
    'time: %7.2f s'], method_name, metrics.nmse_db, ...
    metrics.complex_psnr, metrics.magnitude_psnr, ...
    metrics.phase_rmse, runtime_seconds);
if isfinite(lambda)
    fprintf(' | lambda: %.4g', lambda);
end
fprintf('\n');
end

