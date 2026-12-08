%% HESS Model - battery ocv soc + parallel SCs connected
% SOC-dependent battery equivalent circuit
% Battery: Panasonic NCR18650BD
% Battery configuration: 12s4p
% SC configuration: 21s2p
% Baseline: All SC modules inserted

clear;
clc;
close all;

%% load battery parameters

p = Battery_Parameters();

%% supercapacitor parameters

p.Ns = 21;          % Modules per branch
p.Np = 2;           % Parallel branches

p.Csc = 500;        % Module capacitance [F]
p.RESR = 0.005;     % Module ESR [Ohm]
p.Rsw = 0.001;      % Switch resistance [Ohm]

p.Vsc_min = 1.5;
p.Vsc_max = 2.7;

%% provisional operating limits
% sim assumptions

p.Ibat_dis_max = p.Bat_Np * 6.06;
p.Ibat_ch_max = p.Bat_Np * 0.909;

p.Isc_dis_max = 20;
p.Isc_ch_max = 20;

p.Vbus_min = p.Vbat_min;
p.Vbus_max = p.Vbat_max;

%% sim settings

dt = 0.01;
Tsim = 60;

t = 0:dt:Tsim;
N = length(t);

%% load current demand

Iload = zeros(1,N);

Iload(t < 20) = 2;
Iload(t >= 20 & t < 40) = 4;
Iload(t >= 40) = -1;

%% predefine vars

SOC = zeros(1,N);

Vbat_oc = zeros(1,N);
Rbat = zeros(1,N);

Vbus = zeros(1,N);
Ibat = zeros(1,N);

Vsc = zeros(p.Ns,p.Np,N);

Vbranch = zeros(p.Np,N);
Rbranch = zeros(p.Np,N);
Ibranch = zeros(p.Np,N);

S_history = zeros(p.Ns,p.Np,N);

Esc = zeros(1,N);

Pbat = zeros(1,N);
Psc = zeros(1,N);
Pload = zeros(1,N);

Ploss_bat = zeros(1,N);
Ploss_sc = zeros(1,N);
Ploss = zeros(1,N);

KCLerr = zeros(1,N);
PowerErr = zeros(1,N);

LimitViolation = false(1,N);

%% initial conditions

SOC(1) = p.SOC_init;

% initial battery OCV
Vbat_oc(1) = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC(1), ...
    'linear');

% initial battery resistance
Rbat(1) = interp1( ...
    p.SOC_map, ...
    p.R0_pack_map, ...
    SOC(1), ...
    'linear');

% match initial SC branch voltage to battery OCV
Vsc(:,:,1) = Vbat_oc(1) / p.Ns;

% all SC modules inserted
S = ones(p.Ns,p.Np);

assert(all(Vsc(:,:,1) <= p.Vsc_max,'all'));
assert(all(Vsc(:,:,1) >= p.Vsc_min,'all'));

%% main electrical simulation

for k = 1:N

    % validate battery SOC

    assert(SOC(k) >= 0 && SOC(k) <= 1, ...
        'Battery SOC outside lookup range.');

    %  SOC-dep battery params

    Vbat_oc(k) = interp1( ...
        p.SOC_map, ...
        p.OCV_pack_map, ...
        SOC(k), ...
        'linear');

    Rbat(k) = interp1( ...
        p.SOC_map, ...
        p.R0_pack_map, ...
        SOC(k), ...
        'linear');

    % switching config

    S = ones(p.Ns,p.Np);

    S_history(:,:,k) = S;

    assert(all(sum(S,1) >= 1), ...
        'Invalid all-bypassed branch.');

    % equivalent SC branch voltages

    Vbranch(:,k) = ...
        sum(S .* Vsc(:,:,k),1).';

    % equivalent SC branch resistances

    Rbranch(:,k) = ( ...
        p.Ns * p.Rsw + ...
        p.RESR * sum(S,1)).';

    % calculate conductance

    Gbat = 1 / Rbat(k);

    Gbranch = 1 ./ Rbranch(:,k);

    % DC bus voltage

    Vbus(k) = ( ...
        Vbat_oc(k) * Gbat + ...
        sum(Vbranch(:,k) .* Gbranch) ...
        - Iload(k)) / ...
        (Gbat + sum(Gbranch));

    % curr distribution

    Ibat(k) = ...
        (Vbat_oc(k) - Vbus(k)) / Rbat(k);

    Ibranch(:,k) = ...
        (Vbranch(:,k) - Vbus(k)) ...
        ./ Rbranch(:,k);

    % KCL verification

    KCLerr(k) = Iload(k) ...
        - Ibat(k) ...
        - sum(Ibranch(:,k));

    % terminal power calculations

    Pbat(k) = Vbus(k) * Ibat(k);

    Psc(k) = Vbus(k) * sum(Ibranch(:,k));

    Pload(k) = Vbus(k) * Iload(k);

    % resistive power losses

    Ploss_bat(k) = ...
        Rbat(k) * Ibat(k)^2;

    Ploss_sc(k) = ...
        sum(Rbranch(:,k) .* Ibranch(:,k).^2);

    Ploss(k) = Ploss_bat(k) + Ploss_sc(k);

    % power balance verification

    Psource = Vbat_oc(k) * Ibat(k) ...
        + sum(Vbranch(:,k) .* Ibranch(:,k));

    PowerErr(k) = ...
        Psource - Pload(k) - Ploss(k);

    % SC stored energy

    Esc(k) = sum( ...
        0.5 * p.Csc * Vsc(:,:,k).^2, ...
        'all');

    % Operating limit monitoring

    LimitViolation(k) = ...
        Vbus(k) < p.Vbus_min || ...
        Vbus(k) > p.Vbus_max || ...
        Ibat(k) > p.Ibat_dis_max || ...
        Ibat(k) < -p.Ibat_ch_max || ...
        any(Ibranch(:,k) > p.Isc_dis_max) || ...
        any(Ibranch(:,k) < -p.Isc_ch_max) || ...
        any(Vsc(:,:,k) > p.Vsc_max,'all') || ...
        any(Vsc(:,:,k) < p.Vsc_min,'all');

    % update dynamic states

    if k < N

        % individual module currents
        Imodule = S .* repmat( ...
            Ibranch(:,k).',p.Ns,1);

        % SC voltage dynamics
        Vsc(:,:,k+1) = Vsc(:,:,k) ...
            - Imodule * dt / p.Csc;

        % battery SOC dynamics
        SOC(k+1) = SOC(k) ...
            - Ibat(k) * dt / (3600*p.Qbat);

    end

end

% perf metrics

E_loss_bat = sum(Ploss_bat(1:end-1))*dt;
E_loss_sc = sum(Ploss_sc(1:end-1))*dt;

E_loss = E_loss_bat + E_loss_sc;

Ibat_peak = max(abs(Ibat));
Ibat_rms = sqrt(mean(Ibat(1:end-1).^2));

fprintf('\n--- BATTERY PARAMETERS ---\n');

fprintf('Nominal pack voltage: %.3f V\n', ...
    p.Vbat_nom);

fprintf('Pack capacity: %.3f Ah\n', ...
    p.Qbat);

fprintf('Initial OCV: %.5f V\n', ...
    Vbat_oc(1));

fprintf('Initial resistance: %.5f Ohm\n', ...
    Rbat(1));

fprintf('Final OCV: %.5f V\n', ...
    Vbat_oc(end));

fprintf('Final resistance: %.5f Ohm\n', ...
    Rbat(end));

fprintf('\n--- HESS PERFORMANCE ---\n');

fprintf('Initial SOC: %.4f %%\n',SOC(1)*100);
fprintf('Final SOC: %.4f %%\n',SOC(end)*100);

fprintf('Peak battery current: %.4f A\n', ...
    Ibat_peak);

fprintf('RMS battery current: %.4f A\n', ...
    Ibat_rms);

fprintf('Battery energy loss: %.4f J\n', ...
    E_loss_bat);

fprintf('SC energy loss: %.4f J\n', ...
    E_loss_sc);

fprintf('Total energy loss: %.4f J\n', ...
    E_loss);

fprintf('Maximum KCL error: %.3e A\n', ...
    max(abs(KCLerr)));

fprintf('Maximum power balance error: %.3e W\n', ...
    max(abs(PowerErr)));

fprintf('Samples with limit violations: %d\n', ...
    nnz(LimitViolation));

% battery char graphs

figure('Name','Battery Characteristics');

tiledlayout(2,2);

nexttile;
plot(p.SOC_map*100,p.OCV_cell_map, ...
    'LineWidth',1.5);
xlabel('SOC [%]');
ylabel('OCV [V]');
title('Cell SOC-OCV Characteristic');
grid on;

nexttile;
plot(p.SOC_map*100,p.OCV_pack_map, ...
    'LineWidth',1.5);
xlabel('SOC [%]');
ylabel('OCV [V]');
title('Pack SOC-OCV Characteristic');
grid on;

nexttile;
plot(p.SOC_map*100,p.R0_cell_map*1000, ...
    'LineWidth',1.5);
xlabel('SOC [%]');
ylabel('Resistance [mOhm]');
title('Cell Terminal Resistance');
grid on;

nexttile;
plot(p.SOC_map*100,p.R0_pack_map*1000, ...
    'LineWidth',1.5);
xlabel('SOC [%]');
ylabel('Resistance [mOhm]');
title('Pack Terminal Resistance');
grid on;

% HESS response graphs

figure('Name','HESS Electrical Response');

tiledlayout(3,2);

nexttile;
plot(t,Iload,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Current [A]');
title('Load Demand');
grid on;

nexttile;
plot(t,Vbus,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Voltage [V]');
title('Common DC Bus');
grid on;

nexttile;
plot(t,Ibat,'LineWidth',1.5);
hold on;
plot(t,Ibranch.','LineWidth',1.5);
xlabel('Time [s]');
ylabel('Current [A]');
title('Current Sharing');
legend('Battery','SC Branch 1','SC Branch 2');
grid on;

nexttile;
plot(t,SOC*100,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('SOC [%]');
title('Battery State of Charge');
grid on;

nexttile;
plot(t,squeeze(Vsc(1,1,:)), ...
    'LineWidth',1.5);
hold on;
plot(t,squeeze(Vsc(1,2,:)), ...
    '--','LineWidth',1.5);
xlabel('Time [s]');
ylabel('Voltage [V]');
title('Representative SC Module Voltages');
legend('Branch 1','Branch 2');
grid on;

nexttile;
plot(t,Esc,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Energy [J]');
title('Total SC Stored Energy');
grid on;

% battery dynamic chars

figure('Name','Battery Dynamic Characteristics');

tiledlayout(2,2);

nexttile;
plot(t,Vbat_oc,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('OCV [V]');
title('Battery Open-Circuit Voltage');
grid on;

nexttile;
plot(t,Rbat*1000,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Resistance [mOhm]');
title('Battery Terminal Resistance');
grid on;

nexttile;
plot(t,Ploss_bat,'LineWidth',1.5);
hold on;
plot(t,Ploss_sc,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Power [W]');
title('Resistive Power Losses');
legend('Battery','SC Bank');
grid on;

nexttile;
plot(t,Ploss,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Power [W]');
title('Total HESS Power Loss');
grid on;

% model verification

figure('Name','Model Verification');

tiledlayout(3,1);

nexttile;
plot(t,KCLerr,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Residual [A]');
title('KCL Residual');
grid on;

nexttile;
plot(t,PowerErr,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Residual [W]');
title('Power Balance Residual');
grid on;

nexttile;
stairs(t,LimitViolation,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Violation');
title('Operating Limit Monitoring');
yticks([0 1]);
ylim([-0.1 1.1]);
grid on;

save('Baseline_Original.mat', ...
    't', 'SOC', 'Vsc', 'Vbus', ...
    'Ibat', 'Ibranch', 'Esc', ...
    'Ploss', 'LimitViolation');