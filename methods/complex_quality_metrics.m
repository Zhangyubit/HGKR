function metrics = complex_quality_metrics(reference, estimate)
%COMPLEX_QUALITY_METRICS 计算复值误差、幅度 PSNR 和有效区域相位 RMSE。

error_img = estimate - reference;
mse_complex = mean(abs(error_img(:)).^2);
reference_energy = sum(abs(reference(:)).^2);

metrics.nmse_db = 10 * log10(sum(abs(error_img(:)).^2) / ...
    max(reference_energy, eps));
metrics.complex_psnr = 10 * log10(1 / max(mse_complex, eps));

magnitude_error = abs(estimate) - abs(reference);
magnitude_mse = mean(magnitude_error(:).^2);
metrics.magnitude_psnr = 10 * log10(1 / max(magnitude_mse, eps));

phase_difference = angle(exp(1i * (angle(estimate) - angle(reference))));
valid_mask = abs(reference) > 0.05 * max(abs(reference(:)));
if any(valid_mask(:))
    metrics.phase_rmse = sqrt(mean(phase_difference(valid_mask).^2));
else
    metrics.phase_rmse = NaN;
end
end

