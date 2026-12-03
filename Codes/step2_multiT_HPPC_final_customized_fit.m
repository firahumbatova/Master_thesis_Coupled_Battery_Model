%% STEP 2 - Multi-temperature 2RC parameter identification 
% Panasonic 18650PF at 25, 10, 0, -10, -20 degC
%
% What this script does:
%   1. merges each HPPC (pulse) file with its dis5_10p file (discharges + rests)
%   2. SOC from the tester's Ah counter; OCV from the rest voltage before each SOC level
%   3. fits EVERY pulse separately (own fminsearch fit, no fitECM):
%        window = rest sample before the pulse + pulse + up to 60 s of relaxation
%        OCV of the window fixed at the measured rest voltage
%        parameters [R0 R1 tau1 R2 tau2], voltage error minimised (Eq. 3.12)
%   4. builds OCV, R0, R1, C1, R2, C2 tables on 21 SOC x 5 temperature points
%   5. creates the battery model object with ecm(2) (Simscape Battery, 2 RC pairs),
%      writes the tables into it and saves it for Simulink and steps 5, 6, 8
%      (no old file is needed)

%% PART 1 - Settings
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
master = P.results;            % .mat and .xlsx results
base   = P.data;               % raw data

tempC = [25, 10, 0, -10, -20];
hppcFiles = { ...
    [base 'Panasonic 18650PF Data\25degC\5 pulse disch\03-11-17_08.47 25degC_5Pulse_HPPC_Pan18650PF.mat'], ...
    [base '10degC\5 pulse test\03-27-17_09.06 10degC_5Pulse_HPPC_Pan18650PF.mat'], ...
    [base '0degC\5 pulse\05-20-17_10.44 0degC_5pulse_HPPC_Pan18650PF.mat'], ...
    [base '-10degC\5 pulse test\06-07-17_12.29 n10degC_5pulse_HPPC_Pan18650PF.mat'], ...
    [base '-20degC\5 pulse disch\06-15-17_11.31 n20degC_5Pulse_HPPC_Pan18650PF.mat']};
% dis5_10p files (discharges + rests between pulse sets) are found automatically:
% in the same folder as each HPPC file, the dis5_10p file that starts during that
% HPPC test is used (the exact file name is not needed).

Qnom      = 2.84;          % Ah
socBP     = 0:0.05:1;      % 21 SOC breakpoints
pulseImin = 1.0;           % A, HPPC pulses (>= 0.5C = 1.42 A); dis steps are 0.87 A
minOnSmp  = 5;             % ignore blips shorter than this
relaxSec  = 60;            % s of relaxation used after each pulse
maxGap    = 2;             % s, a larger time step ends the fit window
levelStep = 0.02;          % SOC drop that marks a new SOC level
minFit    = 90;            % %, fits below this are not used in the tables
saveFile  = [master 'hppc_ecm_multiT.mat'];     % new results
xlsFile   = [master 'battery_parameters.xlsx'];

opts = optimset('Display', 'off', 'MaxFunEvals', 3000, 'MaxIter', 3000, 'TolX', 1e-6, 'TolFun', 1e-12);
nT = numel(tempC);

%% PART 2 - Load and merge HPPC + dis5_10p files
data = cell(1, nT);
for k = 1:nT
    H = load(hppcFiles{k});  H = H.meas;
    dF = findDisFile(hppcFiles{k}, H);
    if ~isempty(dF)
        D = load(dF);  D = D.meas;
        [~, dn, de] = fileparts(dF);
        fprintf('%4d degC: dis file = %s\n', tempC(k), [dn de]);
        [t, V, I, Ah, info] = mergeLogs(H, D);
        fprintf('%4d degC: merged, %d HPPC + %d dis samples (%d outside test removed), Ah 0 -> %.3f, mismatch %.4f Ah\n', ...
            tempC(k), info.nH, info.nD, info.nOut, min(Ah), info.maxMismatch);
    else
        warning('%d degC: no matching dis5_10p file in %s - HPPC file only.', tempC(k), fileparts(hppcFiles{k}));
        t = double(H.Time(:)); V = double(H.Voltage(:)); I = double(H.Current(:)); Ah = double(H.Ah(:));
    end
    if abs(min(Ah)) >= abs(max(Ah)), soc = 1 + Ah / Qnom; else, soc = 1 - Ah / Qnom; end
    data{k} = struct('t', t, 'V', V, 'I', I, 'soc', min(max(soc, 0), 1));
end

%% PART 3 - Find the HPPC pulses and the OCV points
ocvMeas = cell(1, nT);
for k = 1:nT
    I = data{k}.I;  V = data{k}.V;  soc = data{k}.soc;
    on = abs(I) > pulseImin;
    d  = diff([false; on; false]);
    st = find(d == 1);  en = find(d == -1) - 1;
    ok = (en - st + 1) >= minOnSmp & st > 1;
    st = st(ok);  en = en(ok);
    level = cumsum([1; diff(soc(st - 1)) < -levelStep]);
    data{k}.st = st;  data{k}.en = en;  data{k}.level = level;

    first = [true; diff(level) > 0];                    % first pulse of each SOC level
    [s, o] = sort(soc(st(first) - 1));  v = V(st(first) - 1);  v = v(o);
    ocvMeas{k} = [s, v];
    fprintf('%4d degC: %d pulses in %d SOC levels, SOC %.2f-%.2f, OCV %.3f-%.3f V\n', ...
        tempC(k), numel(st), max(level), s(1), s(end), v(1), v(end));
end

%% PART 4 - Fit every pulse (own 2RC fit)
rows = {};  win = {};
for k = 1:nT
    t = data{k}.t;  V = data{k}.V;  I = data{k}.I;  soc = data{k}.soc;
    st = data{k}.st;  en = data{k}.en;  level = data{k}.level;
    tic;
    for p = 1:numel(st)
        Ip = mean(I(st(p):en(p)));
        if Ip >= 0, continue; end                        % discharge pulses only
        i0 = st(p) - 1;                                   % rest sample before the pulse
        if p < numel(st), iMax = st(p+1) - 2; else, iMax = numel(t); end
        j = en(p);  tLim = t(en(p)) + relaxSec;
        while j < iMax && t(j+1) <= tLim && (t(j+1) - t(j)) <= maxGap, j = j + 1; end
        idx = (i0:j)';
        if numel(idx) < 30, continue; end
        tw = t(idx) - t(i0);  Vw = V(idx);  Iw = I(idx);  Iw(1) = 0;  ocv0 = V(i0);

        R0g = max(abs(V(st(p)) - ocv0) / abs(Ip), 1e-3);  % instant drop as first guess
        x0s = {log([R0g, R0g/2, 1, R0g/2, 20]), log([R0g, R0g/3, 0.3, R0g/2, 40])};
        best = inf;  xb = [];
        for s0 = 1:numel(x0s)
            [x, fv] = fminsearch(@(x) sum((sim2rc(exp(x), tw, Iw, ocv0) - Vw).^2), x0s{s0}, opts);
            if fv < best, best = fv;  xb = x; end
        end
        pr = exp(xb);                                     % [R0 R1 tau1 R2 tau2]
        if pr(3) > pr(5), pr = pr([1 4 5 2 3]); end       % keep tau1 < tau2
        Vs  = sim2rc(pr, tw, Iw, ocv0);
        fit = 100 * (1 - norm(Vw - Vs) / norm(Vw - mean(Vw)));

        rows(end+1, :) = {tempC(k), level(p), soc(i0), Ip, ocv0, pr(1), pr(2), pr(3), pr(3)/pr(2), ...
                          pr(4), pr(5), pr(5)/pr(4), fit, R0g}; 
        win{end+1} = struct('T', tempC(k), 'soc', soc(i0), 'Ip', Ip, 'tw', tw, 'Vw', Vw, 'Vs', Vs, 'fit', fit); 
    end
    fprintf('%4d degC: pulses fitted in %.0f s\n', tempC(k), toc);
end
res = cell2table(rows, 'VariableNames', {'Temp_degC','Level','SOC','Current_A','OCV', ...
    'R0','R1','Tau1','C1','R2','Tau2','C2','FitPc','R0_byHand'});

fprintf('\n--- Fit quality ---\n');
disp(groupsummary(res, 'Temp_degC', {'min', 'median'}, 'FitPc'));
fprintf('Fits below %g %%: %d of %d (not used)\n', minFit, sum(res.FitPc < minFit), height(res));

%% PART 5 - Build the tables on the SOC x T grid
params = {'R0', 'R1', 'Tau1', 'R2', 'Tau2'};
TbpK = sort(tempC + 273.15);
tbl = struct();
for q = 1:numel(params), tbl.(params{q}) = nan(numel(TbpK), numel(socBP)); end
ocvTbl = nan(numel(TbpK), numel(socBP));

for k = 1:nT
    [~, r] = min(abs(TbpK - (tempC(k) + 273.15)));
    g = res(res.Temp_degC == tempC(k) & res.FitPc >= minFit, :);
    G = findgroups(g.Level);
    socL = splitapply(@median, g.SOC, G);
    [socL, o] = sort(socL);
    for q = 1:numel(params)
        val = splitapply(@median, g.(params{q}), G);  val = val(o);
        row = interp1(socL, val, socBP, 'linear');
        row(socBP < socL(1))   = val(1);              % nearest below measured range
        row(socBP > socL(end)) = val(end);            % nearest above
        tbl.(params{q})(r, :) = row;
    end
    s = ocvMeas{k}(:,1);  v = ocvMeas{k}(:,2);       % OCV from the measured rest voltages
    row = interp1(s, v, socBP, 'linear');
    lo = socBP < s(1);  hi = socBP > s(end);
    row(lo) = interp1(s(1:2), v(1:2), socBP(lo), 'linear', 'extrap');
    row(hi) = v(end);
    ocvTbl(r, :) = row;
end
tbl.C1 = tbl.Tau1 ./ tbl.R1;
tbl.C2 = tbl.Tau2 ./ tbl.R2;
tbl.OCV = ocvTbl;

%% PART 6 - Create the battery model object and write the tables into it
batteryEcm = ecm(2);                                % new, empty 2RC object (class simscape.battery.parameters.ECM)
fprintf('\nBattery model object created: %s with %d RC pairs\n', class(batteryEcm), batteryEcm.NumRCPairs);

% breakpoints: 5 measured temperatures (K) and 21 SOC points
pNames = properties(batteryEcm);
for n = 1:numel(pNames)
    try
        if contains(pNames{n}, 'TemperatureBreakpoints')
            batteryEcm.(pNames{n}) = simscape.Value(TbpK, "K");
            fprintf('Set %s (%d values)\n', pNames{n}, numel(TbpK));
        elseif contains(pNames{n}, 'SOCBreakpoints')
            batteryEcm.(pNames{n}) = simscape.Value(socBP, "1");
            fprintf('Set %s (%d values)\n', pNames{n}, numel(socBP));
        end
    catch ME
        fprintf('Could not set %s: %s\n', pNames{n}, ME.message);
    end
end

% tables (rows = temperature, columns = SOC, as in the fitECM objects)
map = {'OpenCircuitVoltageThermal','OCV'; 'R0Thermal','R0'; 'R1Thermal','R1'; 'Tau1Thermal','Tau1'; ...
       'C1Thermal','C1'; 'R2Thermal','R2'; 'Tau2Thermal','Tau2'; 'C2Thermal','C2'};
MPT = batteryEcm.ModelParameterTables;
nOK = 0;
for n = 1:size(map, 1)
    fld  = map{n, 1};
    newT = tbl.(map{n, 2});                                       % temperature x SOC
    if isstruct(MPT) && isfield(MPT, fld) && isequal(size(MPT.(fld)), [numel(socBP), numel(TbpK)])
        newT = newT.';                                            % object stores SOC x temperature
    end
    try
        batteryEcm.ModelParameterTables.(fld) = newT;
        nOK = nOK + 1;
    catch ME
        fprintf('Could not write %s: %s\n', fld, ME.message);
    end
end
fprintf('%d of %d tables written\n', nOK, size(map, 1));

% read back to confirm
chk = batteryEcm.ModelParameterTables.R0Thermal;
[~, c50] = min(abs(socBP - 0.5));
fprintf('R0 table read back: %d x %d; R0 at 25 degC, SOC 0.5 = %.1f mOhm\n', ...
    size(chk, 1), size(chk, 2), 1000 * tbl.R0(end, c50));
if nOK < size(map, 1)
    warning('Not all tables were written - check the messages above before using the file.');
end

%% PART 7 - Show the tables and plots
tLabel = compose('%g degC', round(TbpK(:) - 273.15, 1));
for q = {'OCV','R0','R1','C1','Tau1','R2','C2','Tau2'}
    fprintf('\n=== %s ===\n', q{1});
    disp(array2table(tbl.(q{1}), 'RowNames', tLabel, 'VariableNames', compose('SOC_%.2f', socBP)));
end

% (a) parameters vs SOC, one line per temperature
figure('Color', 'w', 'Position', [60 60 1150 650]);
plist = {'OCV','R0','R1','R2','Tau1','Tau2','C1','C2'};
for q = 1:numel(plist)
    subplot(2, 4, q); hold on; grid on; box on;
    for r = 1:numel(TbpK)
        plot(socBP, tbl.(plist{q})(r, :), '-o', 'MarkerSize', 3, 'DisplayName', tLabel{r});
    end
    title(plist{q}); xlabel('SOC (-)');
    if q == 1, legend('Location', 'southeast'); end
end
sgtitle('Identified 2RC parameters (own per-pulse fit)');

% (b) check: fitted R0 vs R0 calculated by hand, every pulse
figure('Color', 'w', 'Position', [80 80 1150 600]);
for k = 1:nT
    g = res(res.Temp_degC == tempC(k), :);
    [~, r] = min(abs(TbpK - (tempC(k) + 273.15)));
    subplot(2, 3, k); hold on; grid on; box on;
    plot(g.SOC, 1000*g.R0_byHand, 'o', 'MarkerSize', 4, 'DisplayName', 'by hand');
    plot(g.SOC, 1000*g.R0, '.', 'MarkerSize', 10, 'DisplayName', 'fit (each pulse)');
    plot(socBP, 1000*tbl.R0(r, :), '-', 'LineWidth', 1.5, 'DisplayName', 'table');
    title(sprintf('%d °C', tempC(k))); xlabel('SOC'); ylabel('R_0 (m\Omega)');
    if k == 1, legend('Location', 'best'); end
end
sgtitle('R_0 check: fit vs by hand');

% (c) example pulse fits at each temperature (middle SOC)
W = [win{:}];
figure('Color', 'w', 'Position', [100 100 1150 600]);
for k = 1:nT
    wk = W([W.T] == tempC(k));
    if isempty(wk), continue; end
    [~, i] = min(abs([wk.soc] - 0.5));
    subplot(2, 3, k); hold on; grid on; box on;
    plot(wk(i).tw, wk(i).Vw, '.', 'MarkerSize', 6);
    plot(wk(i).tw, wk(i).Vs, '-', 'LineWidth', 1.3);
    title(sprintf('%d °C, SOC %.2f, %.1f A, fit %.1f %%', tempC(k), wk(i).soc, wk(i).Ip, wk(i).fit));
    xlabel('Time (s)'); ylabel('V');
    if k == 1, legend('Measured', '2RC fit', 'Location', 'southeast'); end
end
sgtitle('Example pulse fits');

% (d) 3D surfaces of all parameters (temperature in degC)
[SS, TT] = meshgrid(socBP, TbpK - 273.15);
for q = {'OCV','R0','R1','Tau1','C1','R2','Tau2','C2'}
    figure('Color', 'w');
    surf(SS, TT, tbl.(q{1}));
    xlabel('State of charge (-)'); ylabel('Temperature (°C)'); zlabel(q{1});
    title([q{1} ' (SOC, T)']); view(-35, 25); grid on;
end

%% PART 8 - Save
save(saveFile, 'batteryEcm', 'ocvMeas', 'res', 'tbl');
fprintf('Saved to: %s\n', saveFile);
try
    if isfile(xlsFile), delete(xlsFile); end
    writetable(res, xlsFile, 'Sheet', 'AllPulses');
    for q = {'OCV','R0','R1','C1','Tau1','R2','C2','Tau2'}
        writetable(array2table(tbl.(q{1}), 'RowNames', tLabel, 'VariableNames', compose('SOC_%.2f', socBP)), ...
            xlsFile, 'Sheet', q{1}, 'WriteRowNames', true);
    end
    fprintf('Tables saved to: %s\n', xlsFile);
catch ME
    fprintf('Excel export skipped: %s\n', ME.message);
end

%% ---------- local functions ----------
function Vs = sim2rc(p, tw, Iw, ocv0)
% 2RC response with exact (zero-order-hold) discretization; I < 0 = discharge
R0 = p(1); R1 = p(2); t1 = p(3); R2 = p(4); t2 = p(5);
n = numel(tw);  Vs = zeros(n, 1);  v1 = 0;  v2 = 0;
Vs(1) = ocv0 + R0 * Iw(1);
for k = 2:n
    dt = tw(k) - tw(k-1);
    a1 = exp(-dt / t1);  a2 = exp(-dt / t2);
    v1 = v1 * a1 + R1 * (1 - a1) * Iw(k-1);
    v2 = v2 * a2 + R2 * (1 - a2) * Iw(k-1);
    Vs(k) = ocv0 + R0 * Iw(k) + v1 + v2;
end
end

function t0 = startTime(meas)
ts = meas.TimeStamp;
if isdatetime(ts), t0 = ts(1); return; end
if iscell(ts), s = ts{1}; elseif isstring(ts), s = ts(1); else, s = ts(1, :); end
t0 = datetime(strtrim(string(s)), 'InputFormat', 'M/d/yyyy h:mm:ss a', 'Locale', 'en_US');
end

function f = findDisFile(hppcFile, H)
% dis5_10p file in the HPPC folder that starts during the HPPC test
f = '';
folder = fileparts(hppcFile);
L = dir(fullfile(folder, '*dis5_10p*.mat'));
if isempty(L)
    fprintf('   (no *dis5_10p*.mat files in %s)\n', folder);
    return
end
tH0 = startTime(H);  tH1 = tH0 + seconds(double(H.Time(end)));
best = inf;
for i = 1:numel(L)
    try
        S  = load(fullfile(L(i).folder, L(i).name), 'meas');
        d0 = startTime(S.meas);
        fprintf('   candidate %s starts %s\n', L(i).name, string(d0));
        if d0 >= tH0 && d0 <= tH1 && seconds(d0 - tH0) < best
            best = seconds(d0 - tH0);  f = fullfile(L(i).folder, L(i).name);
        end
    catch ME
        fprintf('   could not read %s: %s\n', L(i).name, ME.message);
    end
end
if isempty(f)
    fprintf('   none of the candidates starts during the HPPC test (%s - %s)\n', string(tH0), string(tH1));
end
end

function [t, V, I, Ah, info] = mergeLogs(H, D)
t0 = startTime(H);
tH = double(H.Time(:));
tD = seconds(startTime(D) - t0) + double(D.Time(:));
VD = double(D.Voltage(:));
inTest = tD >= 0 & tD <= tH(end) + 3600 & VD > 2.0;
info.nOut = sum(~inTest);
g  = find(diff(tH) > 60);
bS = tH([1; g + 1]);  bE = tH([g; numel(tH)]);
keep = inTest;
for b = 1:numel(bS), keep(tD >= bS(b) - 1 & tD <= bE(b) + 1) = false; end
AhH = double(H.Ah(:));  AhD = double(D.Ah(:));
mm = 0;
for b = 2:numel(bS)
    j = find(keep & tD < bS(b), 1, 'last');
    if ~isempty(j), mm = max(mm, abs(AhD(j) - AhH(find(tH >= bS(b), 1)))); end
end
info.maxMismatch = mm;
t  = [tH; tD(keep)];
V  = [double(H.Voltage(:)); VD(keep)];
I  = [double(H.Current(:)); double(D.Current(keep))];
Ah = [AhH; AhD(keep)];
[t, o] = sort(t);  V = V(o);  I = I(o);  Ah = Ah(o);
[t, iu] = unique(t, 'stable');  V = V(iu);  I = I(iu);  Ah = Ah(iu);
t = t - t(1);
info.nH = numel(tH);  info.nD = sum(keep);
end