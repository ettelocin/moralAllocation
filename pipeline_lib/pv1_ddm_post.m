function T = pv1_ddm_post(cfg, ctx)
% PV1_DDM_POST  Statistics and figures computed from the cached DDM fits
% (r/pv1_ddm_post.R): WAIC comparisons, classification, entry latency, odd/even
% validation, parameter recovery, posterior predictive checks, convergence.
% Returns the statistics table. Blocks whose fits are not cached are skipped
% there and reported as NOT RUN by the sections.
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_ddm_post.R'), cfg.outDir, cfg.stageDir, ...
    fullfile(cfg.modelCacheDir, 'stan'), cfg.figDir, cfg.ppcDraws, cfg.SEED, cfg.ddmDir);
T = pv1_read_stats(fullfile(cfg.outDir, 'stats_ddm.csv'));
end
