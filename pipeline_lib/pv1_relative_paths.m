function pv1_relative_paths(cfg, files)
% PV1_RELATIVE_PATHS  Replace the absolute path of the release folder by '.' in the given text outputs, so that the shipped
% results and log do not depend on (or reveal) the folder the pipeline was run from. Run as the last step of pipeline_main.m.
% The files are rewritten on every run, so no cache depends on the absolute paths in them.
roots = unique({cfg.root, strrep(cfg.root, '\', '/'), strrep(cfg.root, '/', '\')});
for i = 1:numel(files)
    if ~isfile(files{i}), continue; end
    fid = fopen(files{i}, 'r', 'n', 'UTF-8'); s = fread(fid, '*char')'; fclose(fid);
    t = s;
    for k = 1:numel(roots), t = strrep(t, roots{k}, '.'); end
    if ~strcmp(t, s)
        fid = fopen(files{i}, 'w', 'n', 'UTF-8'); fwrite(fid, t, 'char'); fclose(fid);
    end
end
end
