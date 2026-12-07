function opts = default_hogkr_options(noise_std)
%DEFAULT_HOGKR_OPTIONS G/H 共用的公平实验参数。

opts.patch_radius = 2;
opts.search_radius = 6;
opts.num_similar = 12;
opts.phase_align = true;
opts.covariance_shrinkage = 0.25;
opts.covariance_floor = 1e-8;
opts.prior_variance = 1e3;
opts.mu = (0.25 * noise_std)^2;
opts.eta = 0.5;
opts.delta = 1e-6;
opts.lambda_values = [0.5, 1, 2, 4, 8, 16, 32];
opts.use_parallel = true;
opts.num_workers = 4;
opts.select_best_iteration = true;
end

