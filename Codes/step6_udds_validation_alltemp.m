%% STEP 6 - Validate the coupled electro-thermal model against UDDS at all 5 temperatures
% Uses the Arrhenius-extended tables from step 4 (hppc_ecm_arrhenius.mat).
% For each temperature: loads the UDDS file, sets ambient and initial temperature,
% runs the Simulink model, and compares simulated vs measured voltage and temperature.

%% PART 1 - Settings
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
master = P.results;            % .mat and .xlsx results
base   = P.data;               % raw data

cfg.ecmMatFile     = [master 'hppc_ecm_arrhenius.mat'];          % from step 4
cfg.thermalFile    = [master 'thermal_params.mat'];              % from step 5 (g1, g2)
cfg.modelName      = 'Battery_equivalent_Circuit';
cfg.batteryBlk     = [cfg.modelName '/Equivalent Circuit Battery'];
cfg.ambientTempBlk = [cfg.modelName '/T_amb'];                    % Constant block in the thermal loop
cfg.deltaTDelayBlk = [cfg.modelName '/Unit Delay'];               % found automatically if wrong
cfg.icSamples      = 10;      % samples averaged for the initial cell temperature
cfg.useChamberTemp = false;   % true = use measured chamber temperature as T_amb

cfg.tests = struct( ...
    'tempC', {25, 10, 0, -10, -20}, ...
    'file',  { ...
        [base 'Panasonic 18650PF Data\25degC\Drive cycles\03-21-17_00.29 25degC_UDDS_Pan18650PF.mat'], ...
        [base '10degC\Drive Cycles\03-27-17_09.06 10degC_UDDS_Pan18650PF.mat'], ...
        [base '0degC\Drive cycles\06-02-17_17.14 0degC_UDDS_Pan18650PF.mat'], ...
        [base '-10degC\Drive Cycles\06-07-17_08.39 n10degC_UDDS_Pan18650PF.mat'], ...
        [base '-20degC\Drive cycles\06-23-17_23.35 n20degC_UDDS_Pan18650PF.mat']} ...
    );

%% PART 2 - Load the model parameters and prepare the Simulink model
load(cfg.ecmMatFile);              % batteryEcm, BattCap, Temperature_BP (from step 4)
assignin('base', 'batteryEcm', batteryEcm);
assignin('base', 'BattCap', BattCap);
assignin('base', 'Temperature_BP', Temperature_BP);
fprintf('Parameter file: %s\n', cfg.ecmMatFile);
fprintf('Temperature breakpoints: %d values (%.0f to %.0f degC), BattCap: %d values\n', ...
    numel(Temperature_BP), min(Temperature_BP) - 273.15, max(Temperature_BP) - 273.15, numel(BattCap));

% thermal gains from step 5 (loaded here, so clear/workspace order does not matter)
assert(isfile(cfg.thermalFile), 'Run step 5 first: %s not found.', cfg.thermalFile);
TH = load(cfg.thermalFile);
for v = {'g1', 'g2', 'Rth', 'Cth', 'Ts'}, assignin('base', v{1}, TH.(v{1})); end
fprintf('Thermal: Rth = %.2f K/W, Cth = %g J/K, g1 = %.6f, g2 = %.6f\n', TH.Rth, TH.Cth, TH.g1, TH.g2);

open_system(cfg.modelName);
try
    set_param(cfg.batteryBlk, 'Temperature_BP', 'Temperature_BP', 'BattCap', 'BattCap');
catch ME
    fprintf('Note (block parameters): %s\n', ME.message);
end

% find the dT Unit Delay (input from a Sum, output to a Gain) if the name is wrong
if getSimulinkBlockHandle(cfg.deltaTDelayBlk) == -1
    delays = [find_system(cfg.modelName, 'LookUnderMasks', 'all', 'BlockType', 'UnitDelay'); ...
              find_system(cfg.modelName, 'LookUnderMasks', 'all', 'BlockType', 'Delay')];
    delays = delays(~contains(delays, 'Equivalent Circuit Battery'));
    found = {};
    for d = 1:numel(delays)
        pc = get_param(delays{d}, 'PortConnectivity');
        srcIdx = find(arrayfun(@(p) ~isempty(p.SrcBlock) && p.SrcBlock ~= -1, pc), 1);
        dstIdx = find(arrayfun(@(p) ~isempty(p.DstBlock), pc), 1);
        if isempty(srcIdx) || isempty(dstIdx), continue; end
        srcType  = get_param(pc(srcIdx).SrcBlock, 'BlockType');
        dstTypes = arrayfun(@(h) string(get_param(h, 'BlockType')), pc(dstIdx).DstBlock);
        if strcmp(srcType, 'Sum') && any(dstTypes == "Gain"), found{end+1} = delays{d}; end 
    end
    if numel(found) == 1
        cfg.deltaTDelayBlk = found{1};
        fprintf('Using "%s" as the dT delay.\n', cfg.deltaTDelayBlk);
    else
        error('Could not find the dT delay automatically. Click it, type gcb, and put the result in cfg.deltaTDelayBlk.');
    end
end

% OCV lookup for plotting (same table the model uses)
socBP  = value(batteryEcm.ResistanceSOCBreakpoints, '1');  socBP = socBP(:)';
TbpK   = value(batteryEcm.ResistanceTemperatureBreakpoints, 'K');  TbpK = TbpK(:)';
ocvTbl = batteryEcm.ModelParameterTables.OpenCircuitVoltageThermal;
if size(ocvTbl, 1) ~= numel(TbpK), ocvTbl = ocvTbl.'; end
ocvFun = griddedInterpolant({TbpK, socBP}, ocvTbl, 'linear', 'nearest');

%% PART 3 - Run all temperatures
results = struct();
for k = 1:numel(cfg.tests)
    T = cfg.tests(k).tempC;
    f = cfg.tests(k).file;
    assert(isfile(f), 'File not found for %d degC: %s', T, f);
    fprintf('\n=== %d degC UDDS ===\n', T);

    S = load(f); meas = S.meas;
    t   = double(meas.Time(:));
    I   = double(meas.Current(:));
    Vm  = double(meas.Voltage(:));
    Tm  = double(meas.Battery_Temp_degC(:));

    % current input (block expects positive = discharge)
    driveCycleCurrent = [t, -I];
    assignin('base', 'driveCycleCurrent', driveCycleCurrent);

    % ambient temperature
    if cfg.useChamberTemp && isfield(meas, 'Chamber_Temp_degC')
        TambC = mean(double(meas.Chamber_Temp_degC(:)));
    else
        TambC = T;
    end
    set_param(cfg.ambientTempBlk, 'Value', num2str(TambC + 273.15));

    % initial temperature rise from the measured data
    T0  = mean(Tm(t - t(1) <= 2));      % only the first 2 s of the log (rests are logged at a low rate)
    dT0 = T0 - TambC;
    set_param(cfg.deltaTDelayBlk, 'InitialCondition', num2str(dT0, '%.6f'));
    fprintf('  Ambient %.2f degC, initial cell %.2f degC (dT0 = %+.2f K)\n', TambC, T0, dT0);

    set_param(cfg.modelName, 'StopTime', num2str(t(end)));
    out = sim(cfg.modelName);

    % simulated signals on the measured time base
    Vs   = interp1(out.simVoltage.Time, out.simVoltage.Data, t, 'linear', 'extrap');
    Ts   = interp1(out.simTemp.Time, out.simTemp.Data - 273.15, t, 'linear', 'extrap');
    SOCs = interp1(out.simSOC.Time, out.simSOC.Data, t, 'linear', 'extrap');
    OCVs = ocvFun(Ts + 273.15, min(max(SOCs, 0), 1));

    % errors: whole file, and drive cycle only (from the first current)
    iDrive = find(abs(I) > 0.1, 1);
    dr = iDrive:numel(t);
    rmseV      = sqrt(mean((Vs - Vm).^2));
    rmseVdrive = sqrt(mean((Vs(dr) - Vm(dr)).^2));
    maxErrV    = max(abs(Vs(dr) - Vm(dr)));
    rmseVpct   = 100 * rmseVdrive / mean(Vm(dr));
    rmseT      = sqrt(mean((Ts - Tm).^2));

    fprintf('  Voltage RMSE: %.4f V (whole file), %.4f V (drive only, %.2f %%), max error %.3f V\n', ...
        rmseV, rmseVdrive, rmseVpct, maxErrV);
    fprintf('  Temperature RMSE: %.2f degC\n', rmseT);

    results(k).tempC = T;   results(k).t = t;
    results(k).Vm = Vm;     results(k).Vs = Vs;
    results(k).Tm = Tm;     results(k).Ts = Ts;
    results(k).SOCs = SOCs; results(k).OCVs = OCVs;
    results(k).rmseV = rmseV;  results(k).rmseVdrive = rmseVdrive;
    results(k).rmseVpct = rmseVpct;  results(k).maxErrV = maxErrV;  results(k).rmseT = rmseT;
end
set_param(cfg.deltaTDelayBlk, 'InitialCondition', '0');   % leave the model in its default state

%% PART 4 - Figures
n = numel(results);

figure('Name', 'UDDS voltage validation', 'Color', 'w', 'Position', [60 60 900 900]);
for k = 1:n
    subplot(n, 1, k);
    plot(results(k).t, results(k).Vm, 'k-'); hold on;
    plot(results(k).t, results(k).Vs, 'r--');
    grid on; ylabel('V');
    title(sprintf('%d °C  (voltage RMSE = %.3f V, drive only)', results(k).tempC, results(k).rmseVdrive));
    if k == 1, legend('Measured', 'Simulated', 'Location', 'best'); end
end
xlabel('Time (s)');

figure('Name', 'UDDS temperature validation', 'Color', 'w', 'Position', [80 60 900 900]);
for k = 1:n
    subplot(n, 1, k);
    plot(results(k).t, results(k).Tm, 'k-'); hold on;
    plot(results(k).t, results(k).Ts, 'b--');
    grid on; ylabel('°C');
    title(sprintf('%d °C ambient  (temperature RMSE = %.2f °C)', results(k).tempC, results(k).rmseT));
    if k == 1, legend('Measured', 'Simulated', 'Location', 'best'); end
end
xlabel('Time (s)');

figure('Name', 'Simulated SOC and OCV', 'Color', 'w', 'Position', [100 60 900 650]);
subplot(2, 1, 1); hold on; grid on; box on;
for k = 1:n, plot(results(k).t, results(k).SOCs, 'DisplayName', sprintf('%d °C', results(k).tempC)); end
ylabel('SOC (-)'); title('Simulated SOC vs time'); legend('Location', 'northeast');
subplot(2, 1, 2); hold on; grid on; box on;
for k = 1:n, plot(results(k).t, results(k).OCVs, 'DisplayName', sprintf('%d °C', results(k).tempC)); end
ylabel('OCV (V)'); xlabel('Time (s)'); title('Simulated OCV vs time'); legend('Location', 'northeast');

%% PART 5 - Summary table and save
summaryT = table([results.tempC]', [results.rmseV]', [results.rmseVdrive]', [results.rmseVpct]', ...
    [results.maxErrV]', [results.rmseT]', ...
    'VariableNames', {'Temp_degC', 'V_RMSE_all_V', 'V_RMSE_drive_V', 'V_RMSE_drive_pct', ...
                      'V_MaxErr_drive_V', 'T_RMSE_degC'});
fprintf('\n');
disp(summaryT);
writetable(summaryT, [master 'udds_validation_summary.xlsx']);
save([master 'udds_validation_results.mat'], 'results', 'summaryT');
fprintf('Saved summary to: %s\n', [master 'udds_validation_summary.xlsx']);