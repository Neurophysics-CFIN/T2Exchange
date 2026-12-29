function folder = projectFolder(name)
%PROJECTFOLDER  Full path of a folder next to code/, e.g. 'figs' or 'data'.
%
%   folder = util.projectFolder(name)      created if it does not exist

codeFolder = fileparts(fileparts(mfilename('fullpath')));   % .../code
folder = fullfile(fileparts(codeFolder), name);
if ~isfolder(folder), mkdir(folder); end
end
