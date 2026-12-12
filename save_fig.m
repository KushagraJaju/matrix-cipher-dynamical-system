function save_fig(fig, name)
%SAVE_FIG  Write figure to figures/<name>.png (every report figure is produced by code, never by hand).
    if ~exist('figures', 'dir'), mkdir('figures'); end
    print(fig, fullfile('figures', [name '.png']), '-dpng', '-r130');
    close(fig);
end
