%% HESS Model - battery ocv soc + parallel SCs connected
% SOC-dependent battery equivalent circuit
% Battery: Panasonic NCR18650BD
% Battery configuration: 12s4p
% SC configuration: 21s2p
% Baseline: All SC modules inserted
%% Expected results
% --- BATTERY PARAMETERS ---
% Nominal pack voltage: 43.200 V
% Pack capacity: 12.612 Ah
% Initial OCV: 46.64232 V
% Initial resistance: 0.13116 Ohm
% Final OCV: 46.61932 V
% Final resistance: 0.13135 Ohm
% 
% --- HESS PERFORMANCE ---
% Initial SOC: 80.0000 %
% Final SOC: 79.7758 %
% Peak battery current: 3.7901 A
% RMS battery current: 2.1809 A
% Battery energy loss: 37.4610 J
% SC energy loss: 4.1009 J
% Total energy loss: 41.5619 J
% Maximum KCL error: 3.277e-13 A
% Maximum power balance error: 1.526e-11 W
% Samples with limit violations: 0


clear;
clc;
close all;

%% load sim parameter from ext function

p = HESS_Parameters();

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


%% Initial conditions

SOC(1) = p.SOC_init;
Vbat_oc(1) = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC(1), 'linear');
Vsc(:,:,1) = Vbat_oc(1) / p.Ns;

% Initialise state history
X = zeros(p.nx,N);
Vsc_init = Vsc(:,:,1);
X(:,1) = [SOC(1); Vsc_init(:)];

% Initial switching configuration
S = ones(p.Ns,p.Np);

%Validate initial conditions
assert(all(Vsc_init(:) <= p.Vsc_max));
assert(all(Vsc_init(:) >= p.Vsc_min));



%% Main electrical simulation

for k = 1:N

    % Validate current state
    assert(X(1,k) >= 0 && X(1,k) <= 1, ...
        'Battery SOC outside lookup range.');

    % Switching configuration
    S = ones(p.Ns,p.Np);
    S_history(:,:,k) = S;
    assert(all(sum(S,1) >= 1), ...
        'Invalid all-bypassed branch.');

    % Evaluate electrical model
    [x_next, y] = HESS_Model( ...
        X(:,k), S, Iload(k), p, dt);

    % Store dynamic states
    SOC(k) = y.SOC;
    Vsc(:,:,k) = y.Vsc;

    % Store battery characteristics
    Vbat_oc(k) = y.Vbat_oc;
    Rbat(k) = y.Rbat;

    % Store electrical outputs
    Vbus(k) = y.Vbus;
    Ibat(k) = y.Ibat;
    Ibranch(:,k) = y.Ibranch;
    Vbranch(:,k) = y.Vbranch;
    Rbranch(:,k) = y.Rbranch;

    % Store power and energy
    Pbat(k) = y.Pbat;
    Psc(k) = y.Psc;
    Pload(k) = y.Pload;
    Esc(k) = y.Esc;

    % Store losses
    Ploss_bat(k) = y.Ploss_bat;
    Ploss_sc(k) = y.Ploss_sc;
    Ploss(k) = y.Ploss;

    % Store verification outputs
    KCLerr(k) = y.KCLerr;
    PowerErr(k) = y.PowerErr;
    LimitViolation(k) = y.LimitViolation;

    % Update states
    if k < N
        X(:,k+1) = x_next;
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


%% Compare modular model against original baseline

ref = load('Baseline_Original.mat');

assert(isequal(t,ref.t), ...
    'Simulation time vectors do not match.');

fprintf('\n--- MODEL RESTRUCTURING VALIDATION ---\n');

variables = {'SOC', 'Vsc', 'Vbus', ...
    'Ibat', 'Ibranch', 'Esc', 'Ploss'};

results = {SOC, Vsc, Vbus, ...
    Ibat, Ibranch, Esc, Ploss};

for i = 1:numel(variables)

    original = ref.(variables{i});

    updated = results{i};

    max_error = max(abs( ...
        original(:) - updated(:)));

    fprintf('%-10s Max error: %.3e\n', ...
        variables{i}, max_error);

end

fprintf('Limit monitoring identical: %d\n', ...
    isequal(LimitViolation,ref.LimitViolation));
