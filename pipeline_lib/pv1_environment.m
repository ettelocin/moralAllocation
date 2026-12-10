function cfg = pv1_environment(cfg, ctx)
% PV1_ENVIRONMENT  Locate external tools and log software versions.
% Fills cfg.Rscript, cfg.jagsExe and cfg.jagsVersion ('' when JAGS is absent).

%% MATLAB
pv1_log(ctx, 'MATLAB %s on %s', version, computer);
v = ver;
pv1_log(ctx, 'Installed toolboxes: %s', strjoin(arrayfun(@(x) sprintf('%s %s', x.Name, x.Version), v, 'UniformOutput', false), '; '));
if ~license('test', 'Statistics_Toolbox')
    error('pipeline:toolbox', 'The Statistics and Machine Learning Toolbox is required (ttest, ttest2, corr, groupcounts).');
end

%% R
if isempty(cfg.Rscript)
    [st, out] = system('where Rscript');
    if st == 0
        lines = regexp(strtrim(out), '[^\r\n]+', 'match');
        cfg.Rscript = lines{1};
    else
        try
            home = winqueryreg('HKEY_LOCAL_MACHINE', 'SOFTWARE\R-core\R', 'InstallPath');
            cfg.Rscript = fullfile(home, 'bin', 'Rscript.exe');
        catch
            cfg.Rscript = '';
        end
    end
end
if isempty(cfg.Rscript) || ~isfile(cfg.Rscript)
    error('pipeline:noR', 'Rscript not found. Set cfg.Rscript in the CONFIG block of pipeline_main.m.');
end
pv1_log(ctx, 'Rscript: %s', cfg.Rscript);
expr = ['cat(R.version.string, "\n"); ip <- rownames(installed.packages()); ' ...
    'for (p in c("lme4","lmerTest","tidyverse","ggplot2","broom","patchwork","lmtest","rstan","StanHeaders","loo")) ' ...
    'cat(p, if (p %in% ip) as.character(packageVersion(p)) else "NOT INSTALLED", "\n")'];
[~, out] = system(sprintf('"%s" --vanilla -e "%s" 2>&1', cfg.Rscript, strrep(expr, '"', '\"')));
lines = regexp(strtrim(out), '[^\r\n]+', 'match');
lines = lines(~contains(lines, 'built under') & ~startsWith(lines, 'Warning'));
pv1_log(ctx, 'R environment: %s', strjoin(strtrim(lines), '; '));

%% JAGS
cfg.jagsVersion = '';
if isempty(cfg.jagsExe)
    for name = {'jags', 'jags-terminal'}
        [st, out] = system(['where ' name{1}]);
        if st == 0
            lines = regexp(strtrim(out), '[^\r\n]+', 'match');
            cfg.jagsExe = lines{1};
            break
        end
    end
end
if isempty(cfg.jagsExe) && ispc
    % The Windows installer does not add JAGS to PATH. Look in Program Files.
    L = dir(fullfile(getenv('ProgramFiles'), 'JAGS', 'JAGS-*', 'x64', 'bin', 'jags.bat'));
    if ~isempty(L)
        [~, o] = sort({L.folder});
        cfg.jagsExe = fullfile(L(o(end)).folder, L(o(end)).name);
    end
end
if ~isempty(cfg.jagsExe)
    % The fit scripts call the bare command "jags", so its folder must be on PATH
    % for this MATLAB session (the system PATH is not changed).
    jagsDir = fileparts(cfg.jagsExe);
    if ~contains(lower(getenv('PATH')), lower(jagsDir))
        setenv('PATH', [jagsDir pathsep getenv('PATH')]);
    end
end
if ~isempty(cfg.jagsExe)
    [~, out] = system(sprintf('echo exit | "%s" 2>&1', cfg.jagsExe));
    tok = regexp(out, 'JAGS (?:version )?(\d+\.\d+\.\d+)', 'tokens', 'once');
    if ~isempty(tok), cfg.jagsVersion = tok{1}; else, cfg.jagsVersion = 'unknown'; end
    pv1_log(ctx, 'JAGS %s at %s', cfg.jagsVersion, cfg.jagsExe);
else
    pv1_log(ctx, 'JAGS: NOT INSTALLED (not on PATH). The 36 strategy models cannot be fitted on this machine.');
end

%% Version control
[st, out] = system(sprintf('git -C "%s" rev-parse HEAD 2>&1', cfg.root));
if st == 0
    pv1_log(ctx, 'git commit: %s', strtrim(out));
else
    pv1_log(ctx, 'git commit: none. %s is not a git repository, so there are no commit hashes to record.', cfg.root);
end
end
