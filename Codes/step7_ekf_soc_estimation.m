%% STEP 7 - Extended Kalman Filter (EKF) for SOC estimation on the UDDS data
% States   x = [SOC; V1; V2]   (V1, V2 = voltages across the two RC pairs)
% Input    I  (positive = discharge)
% Output   Vt = OCV(SOC,T) - R0*I - V1 - V2
% Parameters are read at every step from the step 4 tables (hppc_ecm_arrhenius.mat)
% at the current SOC estimate and temperature.
%
% Three versions of the EKF are compared (the temperature used for the parameters):
%   'fixed25' : parameters always at 25 degC       (conventional, no temperature)
%   'ambient' : parameters at the chamber temperature (temperature-dependent, but no coupling)
%   'sensor'  : measured cell temperature           (temperature from a sensor)
%   'model'   : cell temperature from the coupled model (step 6 results)
% plus plain coulomb counting with the same wrong initial SOC, as a baseline.
% The reference SOC comes from the tester's Ah counter.

%% PART 1 - Settings
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
master = P.results;            % .mat and .xlsx results
base   = P.data;               % raw data
cfg.ecmFile   = [master 'hppc_ecm_arrhenius.mat'];        % step 4
cfg.simFile   = [master 'udds_validation_results.mat'];   % step 6 (for the 'model' temperature)
cfg.Qnom      = 2.84;      % Ah
cfg.soc0_est  = 0.80;      % deliberately WRONG initial SOC (true value is 1.0)
cfg.modes     = {'fixed25', 'ambient', 'sensor', 'model'};

% EKF tuning
cfg.P0 = diag([0.2^2, 1e-4, 1e-4]);   % initial uncertainty: SOC error up to ~0.2
cfg.Q  = diag([1e-8, 1e-6, 1e-6]);    % process noise
cfg.R  = 1e-3;                        % measurement noise (V^2), ~30 mV model+sensor error

cfg.tests = struct( ...
    'tempC', {25, 10, 0, -10, -20}, ...
    'file',  { ...
        [base 'Panasonic 18650PF Data\25degC\Drive cycles\03-21-17_00.29 25degC_UDDS_Pan18650PF.mat'], ...
        [base '10degC\Drive Cycles\03-27-17_09.06 10degC_UDDS_Pan18650PF.mat'], ...
        [base '0degC\Drive cycles\06-02-17_17.14 0degC_UDDS_Pan18650PF.mat'], ...
        [base '-10degC\Drive Cycles\06-07-17_08.39 n10degC_UDDS_Pan18650PF.mat'], ...
        [base '-20degC\Drive cycles\06-23-17_23.35 n20degC_UDDS_Pan18650PF.mat']} ...
    );

%% PART 2 - Parameter lookups from the step 4 tables
E = load(cfg.ecmFile);  ecm = E.batteryEcm;
TK  = value(ecm.ResistanceTemperatureBreakpoints, 'K');  TK  = TK(:)';
soc = value(ecm.ResistanceSOCBreakpoints, '1');          soc = soc(:)';
M = ecm.ModelParameterTables;
names = {'OpenCircuitVoltageThermal', 'R0Thermal', 'R1Thermal', 'R2Thermal', 'Tau1Thermal', 'Tau2Thermal'};
L = struct();
for n = 1:numel(names)
    X = M.(names{n});
    if size(X, 1) ~= numel(TK), X = X.'; end
    L.(names{n}) = griddedInterpolant({TK, soc}, X, 'linear', 'nearest');
end
fprintf('Tables: %d temperatures (%.0f to %.0f degC) x %d SOC points\n', ...
    numel(TK), min(TK) - 273.15, max(TK) - 273.15, numel(soc));

haveSim = isfile(cfg.simFile);
if haveSim
    Ssim = load(cfg.simFile);  simRes = Ssim.results;
else
    warning('Step 6 results not found - the ''model'' mode will be skipped.');
end

%% PART 3 - Run the EKF for every temperature and mode
out = struct();
for k = 1:numel(cfg.tests)
    T0C = cfg.tests(k).tempC;
    S = load(cfg.tests(k).file);  m = S.meas;
    t  = double(m.Time(:));
    I  = -double(m.Current(:));              % positive = discharge
    Vm = double(m.Voltage(:));
    Ah = double(m.Ah(:));
    Tsens = double(m.Battery_Temp_degC(:));
    socRef = 1 + Ah / cfg.Qnom;              % reference SOC (cell starts full)
    socCC  = cfg.soc0_est + Ah / cfg.Qnom;   % coulomb counting with the wrong start

    fprintf('\n=== %d degC: %d samples ===\n', T0C, numel(t));
    out(k).tempC = T0C;  out(k).t = t;  out(k).socRef = socRef;  out(k).socCC = socCC;

    for mm = 1:numel(cfg.modes)
        mode = cfg.modes{mm};
        switch mode
            case 'fixed25', TempK = 298.15 * ones(size(t));
            case 'ambient', TempK = (T0C + 273.15) * ones(size(t));     % chamber set point
            case 'sensor',  TempK = Tsens + 273.15;
            case 'model'
                if ~haveSim, continue; end
                j = find([simRes.tempC] == T0C, 1);
                if isempty(j)
                    warning('No step 6 result for %d degC - model mode skipped.', T0C); continue;
                end
                Tsim = simRes(j).Ts(:);
                if numel(Tsim) == numel(t)
                    TempK = Tsim + 273.15;                       % same time axis: use directly
                else
                    [tu, iu] = unique(simRes(j).t(:));           % remove repeated time stamps
                    TempK = interp1(tu, Tsim(iu), t, 'linear', 'extrap') + 273.15;
                end
        end

        tic;
        [socEst, Vest] = runEKF(t, I, Vm, TempK, L, cfg);
        e = socEst - socRef;
        iConv = find(abs(e) < 0.02, 1);                 % first time within 2 % SOC
        out(k).(mode).soc = socEst;
        out(k).(mode).rmseSOC  = sqrt(mean(e.^2)) * 100;                  % percent
        out(k).(mode).rmseSOCconv = sqrt(mean(e(max(iConv,1):end).^2)) * 100;
        out(k).(mode).finalErr = e(end) * 100;
        out(k).(mode).tConv = NaN;  if ~isempty(iConv), out(k).(mode).tConv = t(iConv) - t(1); end
        out(k).(mode).rmseV = sqrt(mean((Vest - Vm).^2)) * 1000;          % mV
        fprintf('  %-8s SOC RMSE %.2f %% (after convergence %.2f %%), final error %+.2f %%, converged in %.0f s, V RMSE %.1f mV  [%.0f s]\n', ...
            mode, out(k).(mode).rmseSOC, out(k).(mode).rmseSOCconv, out(k).(mode).finalErr, ...
            out(k).(mode).tConv, out(k).(mode).rmseV, toc);
    end
    fprintf('  %-8s SOC error stays at %.1f %% (no correction)\n', 'coulomb', 100 * (cfg.soc0_est - 1));
end

%% PART 4 - Figures
n = numel(out);
cols = lines(4);
figure('Name', 'EKF SOC estimation', 'Color', 'w', 'Position', [60 40 950 950]);
for k = 1:n
    subplot(n, 1, k); hold on; grid on; box on;
    plot(out(k).t, out(k).socRef, 'k-', 'LineWidth', 1.4, 'DisplayName', 'Reference (Ah counter)');
    plot(out(k).t, out(k).socCC, ':', 'Color', [0.5 0.5 0.5], 'DisplayName', 'Coulomb counting');
    for mm = 1:numel(cfg.modes)
        if isfield(out(k), cfg.modes{mm}) && ~isempty(out(k).(cfg.modes{mm}))
            plot(out(k).t, out(k).(cfg.modes{mm}).soc, '--', 'Color', cols(mm,:), 'DisplayName', ['EKF ' cfg.modes{mm}]);
        end
    end
    ylabel('SOC'); ylim([0 1.05]);
    title(sprintf('%d °C', out(k).tempC));
    if k == 1, legend('Location', 'southwest'); end
end
xlabel('Time (s)');

figure('Name', 'EKF SOC error', 'Color', 'w', 'Position', [80 40 950 950]);
for k = 1:n
    subplot(n, 1, k); hold on; grid on; box on;
    for mm = 1:numel(cfg.modes)
        if isfield(out(k), cfg.modes{mm}) && ~isempty(out(k).(cfg.modes{mm}))
            plot(out(k).t, 100 * (out(k).(cfg.modes{mm}).soc - out(k).socRef), 'Color', cols(mm,:), ...
                'DisplayName', ['EKF ' cfg.modes{mm}]);
        end
    end
    yline(2, 'k:', 'HandleVisibility', 'off'); yline(-2, 'k:', 'HandleVisibility', 'off');
    ylabel('SOC error (%)'); ylim([-25 10]);
    title(sprintf('%d °C', out(k).tempC));
    if k == 1, legend('Location', 'southeast'); end
end
xlabel('Time (s)');

%% PART 5 - Summary table and save
rows = {};
for k = 1:n
    for mm = 1:numel(cfg.modes)
        md = cfg.modes{mm};
        if ~isfield(out(k), md) || isempty(out(k).(md)), continue; end
        r = out(k).(md);
        rows(end+1, :) = {out(k).tempC, md, r.rmseSOC, r.rmseSOCconv, r.finalErr, r.tConv, r.rmseV}; 
    end
end
summaryEKF = cell2table(rows, 'VariableNames', {'Temp_degC', 'Mode', 'SOC_RMSE_pct', ...
    'SOC_RMSE_afterConv_pct', 'Final_SOC_err_pct', 'Convergence_s', 'V_RMSE_mV'});
fprintf('\n'); disp(summaryEKF);
writetable(summaryEKF, [master 'ekf_summary.xlsx']);
save([master 'ekf_results.mat'], 'out', 'summaryEKF', 'cfg');
fprintf('Saved to: %s\n', [master 'ekf_summary.xlsx']);

%% ---------- EKF function ----------
function [socEst, Vest] = runEKF(t, I, Vm, TempK, L, cfg)
N = numel(t);
x = [cfg.soc0_est; 0; 0];
P = cfg.P0;
socEst = zeros(N, 1);  Vest = zeros(N, 1);
d = 1e-3;                                   % step for the OCV slope
for k = 1:N
    T  = TempK(k);
    s  = min(max(x(1), 0), 1);
    % --- measurement update (correct with the measured voltage) ---
    ocv = L.OpenCircuitVoltageThermal(T, s);
    R0  = L.R0Thermal(T, s);
    dOCV = (L.OpenCircuitVoltageThermal(T, min(s + d, 1)) - L.OpenCircuitVoltageThermal(T, max(s - d, 0))) ...
           / (min(s + d, 1) - max(s - d, 0));
    H  = [dOCV, -1, -1];
    yhat = ocv - R0 * I(k) - x(2) - x(3);
    K  = P * H' / (H * P * H' + cfg.R);
    x  = x + K * (Vm(k) - yhat);
    P  = (eye(3) - K * H) * P;
    x(1) = min(max(x(1), 0), 1);
    socEst(k) = x(1);
    Vest(k)   = yhat;
    % --- time update (predict the next step) ---
    if k < N
        dt = t(k+1) - t(k);
        s  = x(1);
        R1 = L.R1Thermal(T, s);  R2 = L.R2Thermal(T, s);
        a1 = exp(-dt / L.Tau1Thermal(T, s));
        a2 = exp(-dt / L.Tau2Thermal(T, s));
        A  = diag([1, a1, a2]);
        x  = [x(1) - dt / (3600 * cfg.Qnom) * I(k);
              a1 * x(2) + R1 * (1 - a1) * I(k);
              a2 * x(3) + R2 * (1 - a2) * I(k)];
        P  = A * P * A' + cfg.Q;
    end
end
end