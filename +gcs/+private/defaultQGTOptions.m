function opts = defaultQGTOptions()
opts = struct();
opts.Metric = "diag";
opts.Damping = 0;
opts.SolveMethod = "regularized";
opts.ReturnAs = "struct";
opts.Cache = [];
opts.UseParallel = false;
end
