% New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
function pv1_ddm_fits(cfg, ctx)
% PV1_DDM_FITS  Run (or only collect) the RStan fits of every DDM in the paper
% with ddm/fit_ddms.R, and write the estimate files to cfg.estimatesDir.
%
% Fits are run when RUN_FITS or SMOKE_TEST is true and skipped where a cache
% file exists. With both flags false the script only collects what is cached
% (for example fits made by ddm/run_all_fits.R outside MATLAB).
%
% Model files: ddm/models/*.stan. See ddm/README.txt.
%   subset 'all'       all retained trials
%   subset 'odd'       odd-numbered retained trials (Section 6, cross-validation)
%   subset 'recovery'  simulate from the two-theta aDDM estimates and refit (Fig. S10)

M = cfg.stanModels;
manifest = fullfile(cfg.cacheDir, 'stan_manifest.csv');
fid = fopen(manifest, 'w');
fprintf(fid, 'model,subset,param_csv\n');
for i = 1:size(M, 1)
    if strcmp(M{i, 2}, 'recovery'), src = strrep(cfg.addmParamCsv, '\', '/'); else, src = 'none'; end
    fprintf(fid, '%s,%s,%s\n', M{i, 1}, M{i, 2}, src);
end
fclose(fid);

if isempty(cfg.subjects), subjArg = 'all'; else, subjArg = char(strjoin(string(cfg.subjects), ',')); end
if isempty(cfg.recovery.subjects), recArg = 'all'; else, recArg = char(strjoin(string(cfg.recovery.subjects), ',')); end
runFits = cfg.RUN_FITS || cfg.SMOKE_TEST;
stanCache = fullfile(cfg.modelCacheDir, 'stan');   % per data set, see pipeline_main.m
kv = @(k, v) sprintf('%s=%s', k, string(v));
pv1_rscript(cfg, ctx, fullfile(cfg.ddmDir, 'fit_ddms.R'), kv('trials', cfg.stagedDataLR), kv('cache', stanCache), ...
    kv('estimates', cfg.estimatesDir), kv('compiled', cfg.stanCompiledDir), kv('manifest', manifest), kv('tables', cfg.outDir), ...
    kv('subjects', subjArg), kv('chains', cfg.stan.chains), kv('iter', cfg.stan.iter), kv('warmup', cfg.stan.warmup), ...
    kv('seed', cfg.SEED), kv('cores', cfg.stan.cores), kv('keep_draws', cfg.stan.keepDraws), ...
    kv('rec_subjects', recArg), kv('rec_datasets', cfg.recovery.datasets), kv('run', double(runFits)));
end
