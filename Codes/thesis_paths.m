function P = thesis_paths()
% THESIS_PATHS  All folders used by the thesis scripts, in one place.
% The folders are found relative to the location of this file, so nothing
% has to be changed as long as the folder structure stays the same:
%
%   Master Thesis\
%   ├── Panasonic 18650PF Data\        (raw data)
%   └── HPPC_data_refined\
%       ├── Codes\                     (all .m scripts and this file)
%       ├── Model\                     (Battery_equivalent_Circuit.slx)
%       └── Results\                   (.mat and .xlsx files of every step)
%
% If a folder is moved, change only the corresponding line below.

codes = fileparts(mfilename('fullpath'));          % ...\HPPC_data_refined\Codes
root  = fileparts(codes);                          % ...\HPPC_data_refined
thesis = fileparts(root);                          % ...\Master Thesis

P.codes   = [codes filesep];
P.model   = [fullfile(root, 'Model') filesep];
P.results = [fullfile(root, 'Results') filesep];
P.data    = [fullfile(thesis, 'Panasonic 18650PF Data') filesep];

% checks
if ~isfolder(P.data)
    error('Data folder not found: %s\nChange P.data in thesis_paths.m.', P.data);
end
if ~isfolder(P.model)
    error('Model folder not found: %s\nChange P.model in thesis_paths.m.', P.model);
end
if ~isfolder(P.results), mkdir(P.results); end
addpath(P.model);                                  % so Simulink finds the model
end