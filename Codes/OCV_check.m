%% OCV diagnostic - fast check, NO fitting
% For each temperature this script:
%   1. checks whether the HPPC log covers the full discharge (Ah, voltage, time gaps)
%   2. finds every pulse and the rest voltage just before it (= OCV point)
%   3. compares three SOC estimates for those points:
%        a) from the tester's Ah counter      (what the readme recommends)
%        b) from coulomb counting the logged current (what hppcTest does)
%        c) what hppcTest actually assigned
%   4. optionally overlays the C/20 OCV curve, if you fill in cfg.c20Files
% Runs in seconds because fitECM is not called.

clear; clc; close all;

%% ---------------- CONFIG ----------------
P = thesis_paths();            % all folders (see thesis_paths.m)
base = P.data;
cfg.tempC = [25, 10, 0, -10, -20];
cfg.hppcFiles = { ...   % same HPPC files as the step 2 script - edit if your folders differ
    [base 'Panasonic 18650PF Data\25degC\5 pulse disch\03-11-17_08.47 25degC_5Pulse_HPPC_Pan18650PF.mat'], ...
    [base '10degC\5 pulse test\03-27-17_09.06 10degC_5Pulse_HPPC_Pan18650PF.mat'], ...
    [base '0degC\5 pulse\05-20-17_10.44 0degC_5pulse_HPPC_Pan18650PF.mat'], ...
    [base '-10degC\5 pulse test\06-07-17_12.29 n10degC_5pulse_HPPC_Pan18650PF.mat'], ...
    [base '-20degC\5 pulse disch\06-15-17_11.31 n20degC_5Pulse_HPPC_Pan18650PF.mat']};

% OPTIONAL: C/20 discharge/charge test files, same order. Leave '' to skip.
cfg.c20Files = {'', '', '', '', ''};

cfg.Qnom      = 2.84;   % Ah
cfg.Ion       = 0.1;    % A, current above this = pulse "on"
cfg.runHppcTest = true; % build hppcTest objects (fast) to see the SOC it assigns
%% -----------------------------------------

nT = numel(cfg.tempC);
summary = table('Size', [nT 10], ...
    'VariableTypes', [{'double'}, repmat({'double'}, 1, 9)], ...
    'VariableNames', {'Temp_degC','Duration_h','MaxGap_s','Ah_min','Ah_max', ...
                      'V_min','V_max','nPulses','SOCcount_min','SOChppc_min'});

figure('Name', 'OCV points vs SOC - all temperatures'); hold on; grid on;
cols = lines(nT);

for k = 1:nT
    T = cfg.tempC(k);
    f = cfg.hppcFiles{k};
    if ~isfile(f)
        warning('File not found for %d degC: %s', T, f);
        continue;
    end
    fprintf('\n================ %d degC ================\n', T);

    S = load(f); m = S.meas;
    t  = double(m.Time(:));
    V  = double(m.Voltage(:));
    I  = double(m.Current(:));
    Ah = double(m.Ah(:));

    %% 1. Coverage checks
    dt = diff(t);
    fprintf('Duration          : %.2f h (%d samples)\n', (t(end)-t(1))/3600, numel(t));
    fprintf('Largest time gap  : %.0f s   (large gaps = discharges not logged)\n', max(dt));
    fprintf('Ah counter        : %.3f to %.3f Ah\n', min(Ah), max(Ah));
    fprintf('Voltage           : %.3f to %.3f V   (full discharge should reach ~3.0 V)\n', min(V), max(V));

    %% 2. Pulses and the rest voltage before each one
    on = abs(I) > cfg.Ion;
    starts = find(diff([false; on]) == 1);
    starts = starts(starts > 1);
    Vrest  = V(starts - 1);        % last rest sample before the pulse = OCV point
    AhRest = Ah(starts - 1);
    fprintf('Pulses found      : %d\n', numel(starts));

    %% 3. SOC estimates at each OCV point
    % a) Ah counter (sign checked automatically)
    if abs(min(Ah)) >= abs(max(Ah))
        socAh = 1 + AhRest / cfg.Qnom;     % counter negative during discharge
    else
        socAh = 1 - AhRest / cfg.Qnom;     % counter positive during discharge
    end
    % b) coulomb counting of the LOGGED current only
    dischargedAh = cumtrapz(t, -I) / 3600;
    socCount = 1 - dischargedAh(starts - 1) / cfg.Qnom;

    fprintf('SOC from Ah       : %.2f to %.2f\n', min(socAh), max(socAh));
    fprintf('SOC from counting : %.2f to %.2f\n', min(socCount), max(socCount));

    % c) what hppcTest assigns WITH THE FIX: SOC from the Ah counter (fast - no fitting)
    socHppcMin = NaN;
    if cfg.runHppcTest
        % SOC at every sample from the tester's Ah counter
        if abs(min(Ah)) >= abs(max(Ah))
            socFull = 1 + Ah / cfg.Qnom;
        else
            socFull = 1 - Ah / cfg.Qnom;
        end
        socFull = min(max(socFull, 0), 1);
        hd = table(t, V, I, 'VariableNames', {'Time','Voltage','Current'});
        Tvec = repmat(T, numel(t), 1);          % hppcTest expects degC

        fixMethod = '';
        try
            % Fix A: pass the SOC vector directly
            hExp = hppcTest(hd, Capacity=cfg.Qnom, InitialSOC=1, Temperature=Tvec, ...
                StateOfCharge=socFull);
            fixMethod = 'StateOfCharge argument';
        catch MEa
            fprintf('StateOfCharge argument not accepted (%s)\n', MEa.message);
            try
                % Fix B: build normally, then overwrite each pulse's SOC
                hExp = hppcTest(hd, Capacity=cfg.Qnom, InitialSOC=1, Temperature=Tvec);
                ts0 = hExp.TestSummary;
                isDis = ts0.Directionality == "Discharge";
                setDischargeSOCs(hExp, socFull(ts0.PulseStartIndex(isDis)));
                fixMethod = 'setDischargeSOCs';
            catch MEb
                fprintf('setDischargeSOCs also failed: %s\n', MEb.message);
            end
        end

        if ~isempty(fixMethod)
            ts = hExp.TestSummary;
            socH = ts.SOC;
            socHppcMin = min(socH);
            fprintf('SOC from hppcTest : %.2f to %.2f  (%d pulses, fixed via %s)\n', ...
                min(socH), max(socH), numel(socH), fixMethod);

            % OCV that fitECM will see: pseudo-OCV (rest voltage) of each pulse
            if any(strcmp(ts.Properties.VariableNames, 'PseudoOCV_V'))
                [socS, o] = sort(socH);
                ocvS = ts.PseudoOCV_V(o);
                nonMono = sum(diff(ocvS) < -0.005);   % drops larger than 5 mV
                fprintf('Pseudo-OCV        : %.3f to %.3f V, %d non-increasing steps\n', ...
                    min(ocvS), max(ocvS), nonMono);
                figure(100); hold on; grid on;
                plot(socS, ocvS, 'o-', 'Color', cols(k,:), 'DisplayName', sprintf('%d degC', T));
            end
        end
    end

    summary(k,:) = {T, (t(end)-t(1))/3600, max(dt), min(Ah), max(Ah), ...
                    min(V), max(V), numel(starts), min(socCount), socHppcMin};

    %% Per-temperature figure
    figure('Name', sprintf('%d degC HPPC log', T));
    subplot(3,1,1);
    plot(t/3600, V, 'k'); hold on; plot(t(starts-1)/3600, Vrest, 'ro', 'MarkerSize', 4);
    grid on; ylabel('V'); title(sprintf('%d degC: voltage (red = rest voltage before each pulse)', T));
    subplot(3,1,2);
    plot(t/3600, Ah, 'b'); hold on; plot(t/3600, -dischargedAh, 'r--');
    grid on; ylabel('Ah'); legend('Ah counter (tester)', 'counted from logged current', 'Location', 'best');
    subplot(3,1,3);
    plot(socAh, Vrest, 'bo-', 'DisplayName', 'SOC from Ah counter'); hold on;
    plot(socCount, Vrest, 'r*--', 'DisplayName', 'SOC from logged current');
    grid on; xlabel('SOC'); ylabel('Rest voltage (V)'); xlim([0 1]); legend('Location', 'best');
    xlabel('Time (h)  /  SOC (bottom)');

    %% Overview figure: OCV points vs Ah-based SOC
    figure(1);
    plot(socAh, Vrest, 'o', 'Color', cols(k,:), 'DisplayName', sprintf('%d degC HPPC rests', T));

    %% 4. Optional C/20 OCV curve
    if ~isempty(cfg.c20Files{k}) && isfile(cfg.c20Files{k})
        C = load(cfg.c20Files{k}); c = C.meas;
        tc = double(c.Time(:)); Ic = double(c.Current(:)); Vc = double(c.Voltage(:));
        dis = Ic < -0.05;
        if any(dis)
            td = tc(dis); Id = -Ic(dis); Vd = Vc(dis);
            AhD = cumtrapz(td, Id) / 3600;
            socD = 1 - AhD / AhD(end);
            fprintf('C/20 discharge    : %.3f Ah, %.3f to %.3f V\n', AhD(end), min(Vd), max(Vd));
            plot(socD, Vd, '-', 'Color', cols(k,:), 'LineWidth', 1.2, ...
                'DisplayName', sprintf('%d degC C/20 discharge', T));
        end
    end
end

figure(1);
xlabel('SOC (from Ah counter)'); ylabel('Voltage (V)'); xlim([0 1]);
title('OCV points: HPPC rest voltages (and C/20 curves if given)');
legend('Location', 'southeast');

if ishandle(100)
    figure(100);
    xlabel('SOC (hppcTest, Ah-based)'); ylabel('Pseudo-OCV (V)'); xlim([0 1]);
    title('OCV seen by fitECM after the SOC fix'); legend('Location', 'southeast');
end

fprintf('\n');
disp(summary);