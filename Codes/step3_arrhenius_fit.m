%% STEP 3 - Arrhenius fit of R0, R1, R2 vs temperature
% R(T) = Rref * exp( Ea/Rg * (1/T - 1/Tref) )   ->   ln R = ln A + (Ea/Rg) * (1/T)
% A straight-line fit of ln R vs 1/T at each SOC gives the activation energy Ea.
% Uses the tables saved by step 2.

%% PART 1 - Load the tables
clear; clc; close all;

P = thesis_paths();            % all folders (see thesis_paths.m)
ecmFile = [P.results 'hppc_ecm_multiT.mat'];
xlsFile = [P.results 'arrhenius_results.xlsx'];

S = load(ecmFile);
batteryEcm = S.batteryEcm;

Rg   = 8.314;                    % J/(mol K)
Tref = 298.15;                   % K (25 degC)

TK  = value(batteryEcm.ResistanceTemperatureBreakpoints, 'K');  TK  = TK(:);   % column
soc = value(batteryEcm.ResistanceSOCBreakpoints, '1');          soc = soc(:)';  % row
fprintf('Temperatures (degC): %s\n', mat2str(round(TK' - 273.15, 1)));

params = {'R0Thermal', 'R1Thermal', 'R2Thermal'};
short  = {'R0', 'R1', 'R2'};

%% PART 2 - Fit ln R vs 1/T at every SOC breakpoint
x = 1 ./ TK;                                     % 1/T
res = table();
fit = struct();

for q = 1:numel(params)
    Rtbl = batteryEcm.ModelParameterTables.(params{q});
    if size(Rtbl, 1) ~= numel(TK), Rtbl = Rtbl.'; end     % rows = temperatures

    Ea = zeros(1, numel(soc));  Rref = Ea;  R2fit = Ea;
    for c = 1:numel(soc)
        y  = log(Rtbl(:, c));                    % ln R
        pp = polyfit(x, y, 1);                   % y = pp(1)*x + pp(2)
        yp = polyval(pp, x);
        Ea(c)    = pp(1) * Rg;                   % J/mol
        Rref(c)  = exp(polyval(pp, 1/Tref));     % fitted R at 25 degC
        R2fit(c) = 1 - sum((y - yp).^2) / sum((y - mean(y)).^2);
    end
    fit.(short{q}) = struct('Ea', Ea, 'Rref', Rref, 'R2', R2fit, 'table', Rtbl);

    res = [res; table(repmat(string(short{q}), numel(soc), 1), soc', Ea'/1000, ...
        Rref', R2fit', 'VariableNames', {'Parameter','SOC','Ea_kJmol','Rref_Ohm','R2'})]; 

    fprintf('%s: Ea = %.1f kJ/mol (mean over SOC), range %.1f-%.1f, mean R^2 = %.3f\n', ...
        short{q}, mean(Ea)/1000, min(Ea)/1000, max(Ea)/1000, mean(R2fit));
end

%% PART 3 - Plots
% (a) Arrhenius plot at SOC = 0.5: ln R vs 1000/T with fitted lines
[~, c50] = min(abs(soc - 0.5));
figure('Color', 'w', 'Position', [100 100 700 480]); hold on; grid on; box on;
cols = lines(numel(short));
xf = linspace(min(x), max(x), 50);
for q = 1:numel(short)
    f = fit.(short{q});
    y = log(f.table(:, c50));
    pp = polyfit(x, y, 1);
    plot(1000*x, y, 'o', 'Color', cols(q,:), 'MarkerFaceColor', cols(q,:), ...
        'DisplayName', sprintf('%s measured', short{q}));
    plot(1000*xf, polyval(pp, xf), '-', 'Color', cols(q,:), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('%s fit, E_a = %.1f kJ/mol', short{q}, pp(1)*Rg/1000));
end
xlabel('1000 / T  (1/K)'); ylabel('ln R  (R in \Omega)');
title(sprintf('Arrhenius plot at SOC = %.1f', soc(c50)));
legend('Location', 'northwest');

% (b) activation energy vs SOC
figure('Color', 'w', 'Position', [100 100 700 420]); hold on; grid on; box on;
for q = 1:numel(short)
    plot(soc, fit.(short{q}).Ea/1000, '-o', 'Color', cols(q,:), 'MarkerFaceColor', cols(q,:), ...
        'MarkerSize', 4, 'DisplayName', short{q});
end
xlabel('SOC (-)'); ylabel('E_a (kJ/mol)'); title('Activation energy vs SOC');
legend('Location', 'best');

% (c) measured vs Arrhenius-predicted resistance at SOC = 0.5
figure('Color', 'w', 'Position', [100 100 700 420]); hold on; grid on; box on;
Tfine = linspace(min(TK), max(TK), 100);
for q = 1:numel(short)
    f = fit.(short{q});
    Rpred = f.Rref(c50) * exp(f.Ea(c50)/Rg * (1./Tfine - 1/Tref));
    plot(TK - 273.15, 1000*f.table(:, c50), 'o', 'Color', cols(q,:), ...
        'MarkerFaceColor', cols(q,:), 'DisplayName', sprintf('%s measured', short{q}));
    plot(Tfine - 273.15, 1000*Rpred, '-', 'Color', cols(q,:), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('%s Arrhenius', short{q}));
end
xlabel('Temperature (°C)'); ylabel('Resistance (m\Omega)');
title(sprintf('Measured vs Arrhenius resistance at SOC = %.1f', soc(c50)));
legend('Location', 'northeast');

%% PART 4 - Save
save(ecmFile, 'fit', '-append');                  % adds Arrhenius results to the step 2 file
try
    if isfile(xlsFile), delete(xlsFile); end
    writetable(res, xlsFile);
    fprintf('\nResults saved to: %s\n', xlsFile);
catch ME
    fprintf('Excel export skipped: %s\n', ME.message);
end