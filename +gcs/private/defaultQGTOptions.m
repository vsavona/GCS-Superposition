function opts = defaultQGTOptions()
opts = struct();
opts.Metric = "diag";
opts.Damping = 0;
opts.ReturnAs = "struct";
opts.Cache = [];
opts.UseParallel = false;
end
