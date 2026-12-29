function saveFig(fig, name)
%SAVEFIG  Save a figure as vector PDF in the project folder figs/.
%
%   plots.saveFig(fig, name)      name without extension

drawnow
file = fullfile(util.projectFolder('figs'), [name '.pdf']);
exportgraphics(fig, file, 'ContentType','vector');
fprintf('Saved %s\n', file);
end
