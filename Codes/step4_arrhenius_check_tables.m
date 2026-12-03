%% STEP 4 - Arrhenius-extended parameter tables for the Simulink model
% Inside the measured range (-20 ... 25 degC): measured tables from step 2.
% Outside it (-30 ... -20 and 25 ... 50 degC): Arrhenius extrapolation of R0, R1, R2,
% anchored at the last measured temperature; OCV, C1, C2 held at the edge value.
% Output: a NEW file, so the step 2 file stays unchanged.

%% PART 1 - Settings and load
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
inFile  = [P.results 'hppc_ecm_multiT.mat'];      % from step 2
outFile = [P.results 'hppc_ecm_arrhenius.mat'];   % new
TnewC   = -30:5:50;                 % new temperature breakpoints (degC)
Rg      = 8.314;                    % J/(mol K)

S = load(inFile);  batteryEcm = S.batteryEcm;
TmK = value(batteryEcm.ResistanceTemperatureBreakpoints, 'K');  TmK = TmK(:)';   % measured (K)
soc = value(batteryEcm.ResistanceSOCBreakpoints, '1');          soc = soc(:)';
TnK = TnewC + 273.15;
fprintf('Measured temperatures: %s degC\n', mat2str(round(TmK - 273.15, 1)));
fprintf('New temperatures     : %s degC\n', mat2str(TnewC));

MPT = batteryEcm.ModelParameterTables;
getT = @(name) orient(MPT.(name), numel(TmK));     % rows = temperatures

%% PART 2 - Activation energy of R0, R1, R2 at every SOC (straight-line fit)
Rnames = {'R0Thermal', 'R1Thermal', 'R2Thermal'};
Ea = struct();
for q = 1:numel(Rnames)
    R = getT(Rnames{q});
    for c = 1:numel(soc)
        p = polyfit(1 ./ TmK(:), log(R(:, c)), 1);
        Ea.(Rnames{q})(c) = p(1) * Rg;               % J/mol
    end
    fprintf('%s: Ea = %.1f kJ/mol (mean over SOC)\n', Rnames{q}, mean(Ea.(Rnames{q}))/1000);
end

%% PART 3 - Build the new tables
inside = TnK >= min(TmK) & TnK <= max(TmK);
below  = TnK <  min(TmK);
above  = TnK >  max(TmK);
newT = struct();

% (a) resistances: measured inside, Arrhenius outside
for q = 1:numel(Rnames)
    R = getT(Rnames{q});
    Rn = zeros(numel(TnK), numel(soc));
    for c = 1:numel(soc)
        Rn(inside, c) = interp1(TmK, R(:, c), TnK(inside), 'linear');
        e = Ea.(Rnames{q})(c) / Rg;
        Rn(below, c) = R(1, c)   * exp(e * (1 ./ TnK(below) - 1 / TmK(1)));
        Rn(above, c) = R(end, c) * exp(e * (1 ./ TnK(above) - 1 / TmK(end)));
    end
    newT.(Rnames{q}) = Rn;
end

% (b) OCV, C1, C2: measured inside, edge value held outside
for name = {'OpenCircuitVoltageThermal', 'C1Thermal', 'C2Thermal'}
    X = getT(name{1});
    Xn = zeros(numel(TnK), numel(soc));
    for c = 1:numel(soc)
        Xn(:, c) = interp1(TmK, X(:, c), TnK, 'linear', 'extrap');
        Xn(below, c) = X(1, c);
        Xn(above, c) = X(end, c);
    end
    newT.(name{1}) = Xn;
end

% (c) time constants consistent with R and C
newT.Tau1Thermal = newT.R1Thermal .* newT.C1Thermal;
newT.Tau2Thermal = newT.R2Thermal .* newT.C2Thermal;

%% PART 4 - Write into the battery model object
pNames = properties(batteryEcm);
tNames = pNames(contains(pNames, 'TemperatureBreakpoints'));
for n = 1:numel(tNames)
    try
        batteryEcm.(tNames{n}) = simscape.Value(TnK, "K");
    catch ME
        fprintf('Could not set %s: %s\n', tNames{n}, ME.message);
    end
end
MPT2 = batteryEcm.ModelParameterTables;
f = fieldnames(newT);
for n = 1:numel(f)
    if ~isfield(MPT2, f{n}), fprintf('Field %s not in object - skipped\n', f{n}); continue; end
    val = newT.(f{n});
    % always stored as temperature x SOC (rows = temperature); the Simulink block
    % transposes them itself (e.g. Em = ...OpenCircuitVoltageThermal.')
    try
        batteryEcm.ModelParameterTables.(f{n}) = val;
    catch ME
        fprintf('  -> could not write %s: %s\n', f{n}, ME.message);
    end
end
chk  = batteryEcm.ModelParameterTables.OpenCircuitVoltageThermal;
nSOC = numel(value(batteryEcm.SOCBreakpoints, '1'));
nTbp = numel(value(batteryEcm.TemperatureBreakpoints, 'K'));
fprintf('\nOCV table stored as %d x %d; block expects %d (temperatures) x %d (SOC)\n', ...
    size(chk, 1), size(chk, 2), nTbp, nSOC);
assert(isequal(size(chk), [nTbp, nSOC]), 'Table orientation does not match the breakpoints.');

%% PART 5 - Check plot: R0, R1, R2 vs temperature at SOC 0.5
[~, c50] = min(abs(soc - 0.5));
figure('Color', 'w', 'Position', [100 100 720 460]); hold on; grid on; box on;
cols = lines(3);
for q = 1:numel(Rnames)
    R = getT(Rnames{q});
    plot(TnewC, 1000 * newT.(Rnames{q})(:, c50), '-', 'Color', cols(q,:), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('%s table', erase(Rnames{q}, 'Thermal')));
    plot(TmK - 273.15, 1000 * R(:, c50), 'o', 'Color', cols(q,:), 'MarkerFaceColor', cols(q,:), ...
        'DisplayName', sprintf('%s measured', erase(Rnames{q}, 'Thermal')));
end
xline(min(TmK) - 273.15, ':', 'HandleVisibility', 'off');
xline(max(TmK) - 273.15, ':', 'HandleVisibility', 'off');
xlabel('Temperature (°C)'); ylabel('Resistance (m\Omega)');
title('Resistances at SOC 0.5: measured inside, Arrhenius outside the dotted lines');
legend('Location', 'northeast');

%% PART 6 - Save (new file)
BattCap = repmat(2.84, size(TnK));            % capacity table must match the temperature breakpoints
Temperature_BP = TnK;
save(outFile, 'batteryEcm', 'Ea', 'BattCap', 'Temperature_BP');
fprintf('Saved to: %s\n', outFile);

%% ---------- helper ----------
function X = orient(X, nT)
if size(X, 1) ~= nT, X = X.'; end
end