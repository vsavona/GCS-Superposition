function opts = defaultGradientOptions()
opts = struct();
opts.Mode = "cached";
opts.Backend = "optimized";
opts.UseParallel = false;
opts.Cache = [];
opts.FallbackTolerance = 1e-12;
end
