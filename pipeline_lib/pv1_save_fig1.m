function pv1_save_fig1(cfg, ctx)
% PV1_SAVE_FIG1  The task figure (Supplementary Fig. S1; Fig. 1 in earlier versions) is a static image (rawData/fig1_task.png). Copy it as PNG
% and wrap it in a PDF.
png = fullfile(cfg.figDir, 'figS1_task.png');
copyfile(cfg.fig1Image, png);
img = imread(png);
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 size(img, 2) size(img, 1)]);
ax = axes(f, 'Position', [0 0 1 1]);
image(ax, img); axis(ax, 'image', 'off');
exportgraphics(ax, fullfile(cfg.figDir, 'figS1_task.pdf'), 'ContentType', 'image', 'Resolution', 300);
close(f);
pv1_log(ctx, 'Supplementary Fig. S1 (task) copied from %s', cfg.fig1Image);
end
