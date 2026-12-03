%% STEP 6b - Coupled vs uncoupled model: all temperatures, all drive cycles (flexible)
% For every selected temperature, drive cycle and resistance scaling factor k, the
% Simulink model is run in two modes:
%   'coupled'   : thermal loop active (g1, g2 from step 5, initial temperature from the data)
%   'uncoupled' : g2 = 0 and initial temperature rise = 0, so T = T_amb all the time
% Scaling test: R1 and R2 are multiplied by k in BOTH modes (C1, C2 divided by k, so the
% time constants stay the same). k = 1 is the identified model; k > 1 moves the
% resistances towards their values at the low drive-cycle currents (current dependence).
%
% Choose what to run in PART 1 (cfg.temps, cfg.cycles, cfg.factors).
% Results are saved after EVERY run; with cfg.resume = true an interrupted run
% continues where it stopped (runs already in the results file are skipped).
% Needs: hppc_ecm_arrhenius.mat (step 4), thermal_params.mat (step 5).

%% PART 1 - Settings (choose here)
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
master = P.results;            % .mat and .xlsx results
base   = P.data;               % raw data

cfg.temps   = [25 10 0 -10 -20];                                         % degC
cfg.cycles  = {'UDDS','HWFET','LA92','US06'};
cfg.factors = [1.00 1.25 1.50];                                          % R1, R2 scaling
cfg.resume  = true;               % skip runs that are already in the results file

% drive-cycle files (explicit paths); if a path does not exist, the file is searched
% automatically in the temperature folder
f25 = [base 'Panasonic 18650PF Data\25degC\Drive cycles\'];
f10 = [base '10degC\Drive Cycles\'];
f0  = [base '0degC\Drive cycles\'];
fm10 = [base '-10degC\Drive Cycles\'];
fm20 = [base '-20degC\Drive cycles\'];
cfg.files = containers.Map();
cfg.files('25|UDDS')  = [f25 '03-21-17_00.29 25degC_UDDS_Pan18650PF.mat'];
cfg.files('25|HWFET') = [f25 '03-20-17_05.56 25degC_HWFTa_Pan18650PF.mat'];   % HWFTa (HWFTb is a repeat)
cfg.files('25|LA92')  = [f25 '03-21-17_09.38 25degC_LA92_Pan18650PF.mat'];
cfg.files('25|US06')  = [f25 '03-20-17_01.43 25degC_US06_Pan18650PF.mat'];
cfg.files('10|UDDS')  = [f10 '03-27-17_09.06 10degC_UDDS_Pan18650PF.mat'];
cfg.files('10|HWFET') = [f10 '03-27-17_09.06 10degC_HWFET_Pan18650PF.mat'];
cfg.files('10|LA92')  = [f10 '03-27-17_09.06 10degC_LA92_Pan18650PF.mat'];
cfg.files('10|US06')  = [f10 '03-27-17_09.06 10degC_US06_Pan18650PF.mat'];
cfg.files('0|UDDS')   = [f0 '06-02-17_17.14 0degC_UDDS_Pan18650PF.mat'];
cfg.files('0|HWFET')  = [f0 '06-02-17_10.43 0degC_HWFET_Pan18650PF.mat'];
cfg.files('0|LA92')   = [f0 '06-01-17_10.36 0degC_LA92_Pan18650PF.mat'];
cfg.files('0|US06')   = [f0 '06-02-17_04.58 0degC_US06_Pan18650PF.mat'];
cfg.files('-10|UDDS') = [fm10 '06-07-17_08.39 n10degC_UDDS_Pan18650PF.mat'];
cfg.files('-10|HWFET')= [fm10 '06-07-17_08.39 n10degC_HWFET_Pan18650PF.mat'];
cfg.files('-10|LA92') = [fm10 '06-07-17_08.39 n10degC_LA92_Pan18650PF.mat'];
cfg.files('-10|US06') = [fm10 '06-07-17_08.39 n10degC_US06_Pan18650PF.mat'];
cfg.files('-20|UDDS') = [fm20 '06-23-17_23.35 n20degC_UDDS_Pan18650PF.mat'];
cfg.files('-20|HWFET')= [fm20 '06-23-17_23.35 n20degC_HWFET_Pan18650PF.mat'];
cfg.files('-20|LA92') = [fm20 '06-23-17_23.35 n20degC_LA92_Pan18650PF.mat'];
cfg.files('-20|US06') = [fm20 '06-25-17_10.31 n20degC_US06_Pan18650PF.mat'];
cfg.folders = containers.Map({25, 10, 0, -10, -20}, {f25, f10, f0, fm10, fm20});   % for the fallback search
cfg.ecmMatFile     = [master 'hppc_ecm_arrhenius.mat'];
cfg.thermalFile    = [master 'thermal_params.mat'];
cfg.resultsFile    = [master 'coupling_all_results.mat'];
cfg.modelName      = 'Battery_equivalent_Circuit';
cfg.batteryBlk     = [cfg.modelName '/Equivalent Circuit Battery'];
cfg.ambientTempBlk = [cfg.modelName '/T_amb'];
cfg.deltaTDelayBlk = [cfg.modelName '/dT_Delay'];
modes = {'coupled', 'uncoupled'};

%% PART 2 - Load parameters, prepare the model, find the files
L = load(cfg.ecmMatFile);                       % batteryEcm, BattCap, Temperature_BP
assignin('base', 'BattCap', L.BattCap);
assignin('base', 'Temperature_BP', L.Temperature_BP);
T0tab = L.batteryEcm.ModelParameterTables;      % original (unscaled) tables
TH = load(cfg.thermalFile);
for v = {'g1', 'g2', 'Rth', 'Cth', 'Ts'}, assignin('base', v{1}, TH.(v{1})); end
fprintf('Thermal: Rth = %.2f K/W, g1 = %.6f, g2 = %.6f\n', TH.Rth, TH.g1, TH.g2);

open_system(cfg.modelName);
try
    set_param(cfg.batteryBlk, 'Temperature_BP', 'Temperature_BP', 'BattCap', 'BattCap');
catch
end
gains = find_system(cfg.modelName, 'SearchDepth', 1, 'BlockType', 'Gain');
g1Blk = '';  g2Blk = '';
for i = 1:numel(gains)
    pc = get_param(gains{i}, 'PortConnectivity');  src = pc(1).SrcBlock;
    if isempty(src) || src == -1, continue; end
    nm = get_param(src, 'Name');
    if contains(nm, 'dT', 'IgnoreCase', true),    g1Blk = gains{i}; end
    if contains(nm, 'Ploss', 'IgnoreCase', true), g2Blk = gains{i}; end
end
assert(~isempty(g1Blk) && ~isempty(g2Blk), 'g1/g2 Gain blocks not found (dT_Delay, Ploss_Delay).');
g1Orig = get_param(g1Blk, 'Gain');  g2Orig = get_param(g2Blk, 'Gain');

% find every drive-cycle file (temperature x cycle)
files = containers.Map();
fprintf('\nDrive-cycle files:\n');
for T = cfg.temps
    for c = 1:numel(cfg.cycles)
        key = sprintf('%d|%s', T, cfg.cycles{c});
        f = '';
        if isKey(cfg.files, key) && isfile(cfg.files(key))
            f = cfg.files(key);
        else
            f = findCycleFile(fileparts(cfg.folders(T)), cfg.cycles{c});   % fallback: search
            if ~isempty(f), fprintf('  (%s: given path not found, using search result)\n', key); end
        end
        files(key) = f;
        if isempty(f), fprintf('  %4d degC %-8s: NOT FOUND (skipped)\n', T, cfg.cycles{c});
        else,          [~, n, e] = fileparts(f);  fprintf('  %4d degC %-8s: %s\n', T, cfg.cycles{c}, [n e]); end
    end
end

% earlier results (resume)
if cfg.resume && isfile(cfg.resultsFile)
    R0 = load(cfg.resultsFile);  res = R0.res;
    fprintf('\nResuming: %d runs already done.\n', height(res));
else
    res = table('Size', [0 9], 'VariableTypes', {'double','double','string','string','double','double','double','double','double'}, ...
        'VariableNames', {'Factor','Temp_degC','Cycle','Mode','V_RMSE_mV','T_RMSE_degC','Sim_selfheating_K','Meas_selfheating_K','Duration_h'});
end
nTotal = numel(cfg.factors) * numel(cfg.temps) * numel(cfg.cycles) * numel(modes);

%% PART 3 - Run
runNo = 0;  tStart = tic;
for k = cfg.factors
    L2 = load(cfg.ecmMatFile);  ecm = L2.batteryEcm;       % fresh copy for every factor
    ecm.ModelParameterTables.R1Thermal = T0tab.R1Thermal * k;
    ecm.ModelParameterTables.R2Thermal = T0tab.R2Thermal * k;
    ecm.ModelParameterTables.C1Thermal = T0tab.C1Thermal / k;
    ecm.ModelParameterTables.C2Thermal = T0tab.C2Thermal / k;
    assignin('base', 'batteryEcm', ecm);

    for T = cfg.temps
        for c = 1:numel(cfg.cycles)
            cyc = cfg.cycles{c};  f = files(sprintf('%d|%s', T, cyc));
            if isempty(f), runNo = runNo + 2; continue; end
            S = []; 
            for mm = 1:numel(modes)
                runNo = runNo + 1;
                done = res.Factor == k & res.Temp_degC == T & res.Cycle == cyc & res.Mode == modes{mm};
                if any(done), continue; end
                if isempty(S)
                    S = load(f);  m = S.meas;
                    t = double(m.Time(:));  I = double(m.Current(:));
                    Vm = double(m.Voltage(:));  Tm = double(m.Battery_Temp_degC(:));
                    assignin('base', 'driveCycleCurrent', [t, -I]);
                    set_param(cfg.ambientTempBlk, 'Value', num2str(T + 273.15));
                    set_param(cfg.modelName, 'StopTime', num2str(t(end)));
                    iD = find(abs(I) > 0.1, 1);  dr = iD:numel(t);
                end
                set_param(g1Blk, 'Gain', num2str(TH.g1, 10));
                if strcmp(modes{mm}, 'coupled')
                    set_param(g2Blk, 'Gain', num2str(TH.g2, 10));
                    T0 = mean(Tm(t - t(1) <= 2));                % first 2 s of the log
                    set_param(cfg.deltaTDelayBlk, 'InitialCondition', num2str(T0 - T, '%.6f'));
                else
                    set_param(g2Blk, 'Gain', '0');
                    set_param(cfg.deltaTDelayBlk, 'InitialCondition', '0');
                end
                try
                    out = sim(cfg.modelName);
                catch ME
                    fprintf('  run failed (%d degC %s %s): %s\n', T, cyc, modes{mm}, ME.message);  continue
                end
                Vs = interp1(out.simVoltage.Time, out.simVoltage.Data, t, 'linear', 'extrap');
                Ts = interp1(out.simTemp.Time, out.simTemp.Data - 273.15, t, 'linear', 'extrap');
                row = {k, T, string(cyc), string(modes{mm}), ...
                       1000 * sqrt(mean((Vs(dr) - Vm(dr)).^2)), sqrt(mean((Ts - Tm).^2)), ...
                       max(Ts(dr)) - T, max(Tm(dr)) - T, (t(end) - t(1)) / 3600};
                res = [res; row]; 
                save(cfg.resultsFile, 'res', 'cfg');            % save after every run
                el = toc(tStart) / 60;
                fprintf('[%3d/%3d, %5.1f min] k = %.2f  %4d degC  %-8s %-9s  V %6.1f mV  T %5.2f degC\n', ...
                    runNo, nTotal, el, k, T, cyc, modes{mm}, row{5}, row{6});
            end
        end
    end
end

% restore the model and the original parameters
set_param(g1Blk, 'Gain', g1Orig);  set_param(g2Blk, 'Gain', g2Orig);
set_param(cfg.deltaTDelayBlk, 'InitialCondition', '0');
L3 = load(cfg.ecmMatFile);  assignin('base', 'batteryEcm', L3.batteryEcm);

%% PART 4 - Summary tables
res = res(ismember(res.Factor, cfg.factors) & ismember(res.Temp_degC, cfg.temps) & ismember(res.Cycle, string(cfg.cycles)), :);
get1 = @(k, T, cyc, md, col) res.(col)(res.Factor == k & res.Temp_degC == T & res.Cycle == cyc & res.Mode == md);

S1 = table();  % identified model (k = 1) and best factor of each model
for T = cfg.temps
    for c = 1:numel(cfg.cycles)
        cyc = string(cfg.cycles{c});
        vc = get1(1, T, cyc, "coupled", 'V_RMSE_mV');  vu = get1(1, T, cyc, "uncoupled", 'V_RMSE_mV');
        if isempty(vc) || isempty(vu), continue; end
        tc = get1(1, T, cyc, "coupled", 'T_RMSE_degC');  tu = get1(1, T, cyc, "uncoupled", 'T_RMSE_degC');
        sh = get1(1, T, cyc, "coupled", 'Meas_selfheating_K');
        gc = res(res.Temp_degC == T & res.Cycle == cyc & res.Mode == "coupled", :);
        gu = res(res.Temp_degC == T & res.Cycle == cyc & res.Mode == "uncoupled", :);
        [bc, ic] = min(gc.V_RMSE_mV);  [bu, iu] = min(gu.V_RMSE_mV);
        S1 = [S1; table(T, cyc, sh, tc, tu, vc, vu, bc, gc.Factor(ic), bu, gu.Factor(iu), ...
            'VariableNames', {'Temp_degC','Cycle','Meas_selfheating_K','T_RMSE_coupled','T_RMSE_uncoupled', ...
            'V_RMSE_coupled_k1','V_RMSE_uncoupled_k1','V_best_coupled','k_best_coupled', ...
            'V_best_uncoupled','k_best_uncoupled'})]; 
    end
end
disp(S1);
fprintf('\nCoupled better in temperature: %d of %d cases\n', sum(S1.T_RMSE_coupled < S1.T_RMSE_uncoupled), height(S1));
fprintf('Coupled better in voltage, identified model (k = 1): %d of %d cases\n', sum(S1.V_RMSE_coupled_k1 < S1.V_RMSE_uncoupled_k1), height(S1));
fprintf('Coupled better in voltage, best factor of each model: %d of %d cases\n', sum(S1.V_best_coupled < S1.V_best_uncoupled), height(S1));
writetable(res, [master 'coupling_all_summary.xlsx'], 'Sheet', 'All runs');
writetable(S1,  [master 'coupling_all_summary.xlsx'], 'Sheet', 'Summary');

%% PART 5 - Figures
blue = [0.27 0.45 0.77];  orange = [0.77 0.35 0.07];
nT = numel(cfg.temps);
plotPanels(S1, cfg, 'T_RMSE_uncoupled', 'T_RMSE_coupled', 'Cell-temperature RMSE (°C)', ...
    'Cell-temperature error (identified model)', blue, orange, 'Uncoupled', 'Coupled');
plotPanels(S1, cfg, 'V_RMSE_uncoupled_k1', 'V_RMSE_coupled_k1', 'Voltage RMSE (mV)', ...
    'Terminal-voltage error (identified resistances, k = 1)', blue, orange, 'Uncoupled', 'Coupled');
plotPanels(S1, cfg, 'V_best_uncoupled', 'V_best_coupled', 'Voltage RMSE (mV)', ...
    'Best achievable voltage error of each model (own best k)', blue, orange, 'Uncoupled (best k)', 'Coupled (best k)');

% voltage improvement by the coupling vs measured self-heating (k = 1 and best k)
figure('Color', 'w', 'Position', [160 160 760 440]); hold on; grid on; box on;
mk = {'o','s','^','v','d'};
for j = 1:nT
    g = S1(S1.Temp_degC == cfg.temps(j), :);
    scatter(g.Meas_selfheating_K, g.V_RMSE_uncoupled_k1 - g.V_RMSE_coupled_k1, 45, blue, mk{j}, 'filled', ...
        'DisplayName', sprintf('%d °C, k = 1', cfg.temps(j)));
    scatter(g.Meas_selfheating_K, g.V_best_uncoupled - g.V_best_coupled, 45, orange, mk{j}, ...
        'DisplayName', sprintf('%d °C, best k', cfg.temps(j)));
end
yline(0, 'k-', 'HandleVisibility', 'off');
xlabel('Measured self-heating during the drive cycle (K)');
ylabel('Voltage RMSE uncoupled − coupled (mV)');
title('Benefit of the coupling (> 0: coupled more accurate)');
legend('Location', 'bestoutside');

%% ---------- local functions ----------
function f = findCycleFile(folder, cyc)
% drive-cycle file of one cycle in one temperature folder (temperature-drift tests excluded)
f = '';
switch cyc
    case 'LA92', pats = {'*_LA92_Pan*.mat'};
    case 'HWFET', pats = {'*_HWFET_Pan*.mat', '*_HWFTa_Pan*.mat'};
    case 'UDDS', pats = {'*_UDDS_Pan*.mat'};
    case 'US06', pats = {'*_US06_Pan*.mat'};
    case 'NN',   pats = {'*degC_NN_*.mat'};
    otherwise,   pats = {['*_' cyc '_*.mat']};
end
for p = 1:numel(pats)
    D = dir(fullfile(folder, '**', pats{p}));
    if isempty(D), continue; end
    full = fullfile({D.folder}, {D.name});
    ok = ~contains(full, 'Trise', 'IgnoreCase', true) & ~contains({D.name}, 'LA92_NN') ...
         & ~contains({D.name}, 'US06_HWFET') & ~contains({D.name}, 'HWFET_UDDS');   % no combined files
    D = D(ok);
    if ~isempty(D), f = fullfile(D(1).folder, D(1).name); return; end
end
end

function plotPanels(S1, cfg, colU, colC, ylab, ttl, cU, cC, lU, lC)
figure('Color', 'w', 'Position', [80 80 1300 560]);
nT = numel(cfg.temps);
for j = 1:nT
    g = S1(S1.Temp_degC == cfg.temps(j), :);
    subplot(2, ceil(nT / 2), j); hold on; grid on; box on;
    if isempty(g), title(sprintf('%d °C: no data', cfg.temps(j))); continue; end
    cats = categorical(cellstr(g.Cycle), cellstr(g.Cycle));
    b = bar(cats, [g.(colU), g.(colC)]);  b(1).FaceColor = cU;  b(2).FaceColor = cC;
    title(sprintf('%d °C', cfg.temps(j))); ylabel(ylab);
    if j == 1, legend(lU, lC, 'Location', 'northwest'); end
end
sgtitle(ttl);
end