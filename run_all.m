%% Reproduce all numerical results and figures of the paper
% Run from any folder. Figures are written to figs/, simulation results to data/.
% Every script can also be run alone.
%
% The noise simulation (exp5a, the slowest part) is skipped if its result is
% already in data/. Delete data/cortex_noise.mat to repeat it.
% (The experiment scripts clear the workspace, so no variables are kept here.)

addpath(fileparts(mfilename('fullpath')))

verify_model                       % Methods, "Signal computation and verification"

fig_pulse_sequence                 % fig:pulse
exp1_effective_model               % tab:jensen, fig:accuracy
exp2_parameter_dependence          % fig:bias
fig_regime_diagram                 % fig:regimes
exp3_three_compartments            % fig:three
exp4_smex_single_te                % fig:smex
if ~isfile(fullfile(util.projectFolder('data'), 'cortex_noise.mat'))
    exp5a_cortex_noise_simulation  % noise propagation for fig:tenexi
end
exp5b_cortex                       % fig:tenexi
exp6_white_matter                  % fig:teddi
exp7_te_coupling                   % fig:tecoupling
