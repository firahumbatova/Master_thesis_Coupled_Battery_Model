%% STEP 5 - Thermal parameters: R_th from the data, then gains g1 and g2
% Part A: identify R_th from the cooling of the cell during the 2-hour pauses
%         after charging (zero current):  T(t) = T_amb + dT0 * exp(-t / tau_th)
%         R_th = tau_th / C_th, averaged over all usable pauses and temperatures
% Part B: discrete gains of the lumped thermal model used in Simulink
%         dT_k = g1 * dT_(k-1) + g2 * Ploss_(k-1)
%         g1 = exp(-Ts/tau),  g2 = Rth * (1 - exp(-Ts/tau)),  tau = Rth * Cth
% Run this before step 6.

clear; clc; close all;

%% Settings
P = thesis_paths();            % all folders (see thesis_paths.m)
master = P.results;            % .mat and .xlsx results
base   = P.data;               % raw data
folders   = {'10degC', '0degC', '-10degC'};  % temperatures used for R_th
checkOnly = {'-20degC'};                     % fitted and reported, but NOT used (see reasons printed)
% 25 degC is not used: the cell is charged at about 21 degC and the chamber is at
% 25 degC, so the cell does not cool down during the pause (no cooling curve).
Cth     = 44;        % J/K, thermal capacitance (cell mass x specific heat)
Ts      = 0.1;       % s, fixed simulation step (must match the solver step size)
tFit    = 2000;      % s, part of each cooling curve used for the fit
minDT0  = 3;         % K, a pause is used only if the cell starts at least this much above ambient
maxRelRMSE = 0.03;  % fit RMSE must be below 3 % of the temperature drop (or 0.5 K, whichever is larger)
RthManual = 10.1;    % K/W, used only if no Pause file can be fitted

%% PART A - Identify R_th from the Pause files
model = @(p, t) p(1) + p(2) * exp(-t / p(3));          % p = [T_amb, dT0, tau]
opts  = optimset('Display', 'off', 'MaxFunEvals', 5000, 'MaxIter', 5000);
res   = table();
fitData = {};                                         % kept for the plot

allFolders = [folders, checkOnly];
for f = 1:numel(allFolders)
    L = dir(fullfile(base, allFolders{f}, '**', '*Pause*.mat'));
    L = L(~endsWith({L.name}, '_1.mat'));             % skip duplicate copies
    fprintf('%s: %d Pause files found%s\n', allFolders{f}, numel(L), ...
        repmat(' (check only, not used for R_th)', 1, f > numel(folders)));
    for i = 1:numel(L)
        S = load(fullfile(L(i).folder, L(i).name));  m = S.meas;
        t = double(m.Time(:));  T = double(m.Battery_Temp_degC(:));
        I = double(m.Current(:));
        good = isfinite(T) & abs(I) < 0.05;               % rest samples only (drops glitches)
        t = t(good);  T = T(good);
        if numel(t) < 10
            fprintf('   skipped %s (%s): fewer than 10 rest samples\n', L(i).name, allFolders{f});
            continue
        end
        use = t <= tFit;
        p0  = [T(end), T(1) - T(end), 500];
        p   = fminsearch(@(p) sum((model(p, t(use)) - T(use)).^2), p0, opts);
        rmse = sqrt(mean((model(p, t(use)) - T(use)).^2));
        rmseLim = max(0.5, maxRelRMSE * abs(p(2)));
        reason = "";
        if p(2) < minDT0,  reason = reason + sprintf("drop %.1f K < %g K; ", p(2), minDT0); end
        if rmse > rmseLim, reason = reason + sprintf("RMSE %.2f K > %.2f K; ", rmse, rmseLim); end
        if p(3) <= 0,      reason = reason + "negative tau; "; end
        if f > numel(folders), reason = reason + "check-only temperature"; end
        ok = reason == "";
        if ~ok, fprintf('   not used %s (%s): %s\n', L(i).name, allFolders{f}, reason); end
        res  = [res; table(string(allFolders{f}), string(L(i).name), T(1), p(1), p(2), p(3), ...
                 p(3) / Cth, rmse, ok, 'VariableNames', {'Folder','File','T_start_degC', ...
                 'T_amb_fit_degC','dT0_K','tau_th_s','Rth_KperW','RMSE_K','Used'})]; %#ok<AGROW>
        if ok || f > numel(folders), fitData(end+1, :) = {f, t, T, p}; end   
    end
end

% one panel per temperature, all usable pauses of that temperature
figure('Color', 'w', 'Position', [60 60 1200 700]);
for f = 1:numel(allFolders)
    subplot(2, 2, f); hold on; grid on; box on;
    rowsF = find([fitData{:, 1}] == f);
    if isempty(rowsF)
        title(sprintf('%s: not used for R_{th}', allFolders{f})); axis off; continue
    end
    taus = zeros(1, numel(rowsF));
    for j = 1:numel(rowsF)
        [t, T, p] = fitData{rowsF(j), 2:4};
        tf = linspace(0, t(end), 300);
        hM = plot(t / 60, T, '.', 'Color', [0 0.45 0.74], 'MarkerSize', 7);
        hF = plot(tf / 60, model(p, tf), '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.3);
        taus(j) = p(3);
    end
    legend([hM hF], {'Measured', 'Exponential fit'}, 'Location', 'northeast');
    extra = '';  if f > numel(folders), extra = ' (not used)'; end
    title(sprintf('%s%s: %d pauses, \\tau_{th} = %.0f s, R_{th} = %.2f K/W', ...
        allFolders{f}, extra, numel(rowsF), mean(taus), mean(taus) / Cth));
    xlabel('Time (min)'); ylabel('Cell temperature (°C)');
end
sgtitle('Cooling of the cell during the 2-hour pauses after charging');

if isempty(res) || ~any(res.Used)
    warning('No usable Pause file found - using the manual value Rth = %.2f K/W.', RthManual);
    Rth = RthManual;
else
    disp(res);
    used = res(res.Used, :);
    perT = groupsummary(used, 'Folder', {'mean', 'std'}, 'Rth_KperW');
    fprintf('\nR_th per temperature:\n');  disp(perT);
    Rth = mean(perT.mean_Rth_KperW);                   % every temperature counts equally
    spread = 100 * (max(perT.mean_Rth_KperW) - min(perT.mean_Rth_KperW)) / 2 / Rth;
    fprintf('R_th = %.2f K/W (mean of %d temperatures, %d pauses), spread +/- %.1f %%\n', ...
        Rth, height(perT), height(used), spread);
    if spread > 10
        warning('R_th differs by more than +/-10 %% between temperatures - check the fits.');
    end
end

%% PART B - Gains for the Simulink thermal loop
tau = Rth * Cth;
g1  = exp(-Ts / tau);
g2  = Rth * (1 - exp(-Ts / tau));

assignin('base', 'Rth', Rth);  assignin('base', 'Cth', Cth);  assignin('base', 'Ts', Ts);
assignin('base', 'g1', g1);    assignin('base', 'g2', g2);

fprintf('\nRth = %.2f K/W, Cth = %.1f J/K, Ts = %.2f s\n', Rth, Cth, Ts);
fprintf('tau_th = %.0f s,  g1 = %.6f,  g2 = %.6f K/W\n', tau, g1, g2);
fprintf('Steady state: dT = Rth * Ploss = %.1f K per W of heat\n', Rth);

save([master 'thermal_params.mat'], 'Rth', 'Cth', 'Ts', 'g1', 'g2', 'res');
fprintf('Saved to: %s\n', [master 'thermal_params.mat']);