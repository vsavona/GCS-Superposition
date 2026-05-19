function opts = defaultOptimizeOptions()
opts = struct();
opts.Method = "natural";
opts.Metric = "diag";
opts.MaxIter = 200;
opts.LearningRate = 0.1;
opts.Damping = 1e-6;
opts.GradMode = "cached";
opts.GradBackend = "optimized";
opts.TolGrad = 1e-8;
opts.TolEnergy = 1e-10;
opts.LineSearch = true;
opts.Verbose = true;
opts.UseParallel = false;
opts.MinLearningRate = 1e-8;
opts.LineSearchFactor = 0.5;
opts.MaxLineSearchTrials = 25;
end
