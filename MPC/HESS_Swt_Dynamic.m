
%% HESS Switching Validation - Dynamic Response

clear;
clc;
close all;

%% Load parameters

p = HESS_Parameters();

%% Simulation settings

dt = 0.01;
Tsim = 60;

t = 0:dt:Tsim;
N = length(t);

%% Constant load demand

Iload = 2*ones(1,N);

%% Preallocate variables

X = zeros(p.nx,N);

SOC = zeros(1,N);
Vsc = zeros(p.Ns,p.Np,N);

Vbus = zeros(1,N);
Vbat_oc = zeros(1,N);

Ibat = zeros(1,N);
Ibranch = zeros(p.Np,N);

Vbranch = zeros(p.Np,N);

S_history = zeros(p.Ns,p.Np,N);
Ninserted = zeros(p.Np,N);

Esc = zeros(1,N);

Ploss = zeros(1,N);
Ploss_bat = zeros(1,N);
Ploss_sc = zeros(1,N);

KCLerr = zeros(1,N);
PowerErr = zeros(1,N);

LimitViolation = false(1,N);

%% Initial conditions

SOC_init = p.SOC_init;

Vbat_init = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC_init,'linear');

Vsc_init = ones(p.Ns,p.Np) ...
    * Vbat_init / p.Ns;

X(:,1) = [SOC_init; Vsc_init(:)];

%% Main simulation loop

for k = 1:N

    %% Define switching configuration

    S = ones(p.Ns,p.Np);

    if t(k) >= 10 && t(k) < 20

        % Bypass one module in Branch 1
        S(1,1) = 0;

    elseif t(k) >= 20 && t(k) < 30

        % Bypass one module in both branches
        S(1,:) = 0;

    elseif t(k) >= 40 && t(k) < 50

        % Bypass two modules in Branch 1
        S(1:2,1) = 0;

    end

    %% Store switching positions

    S_history(:,:,k) = S;

    Ninserted(:,k) = sum(S,1).';

    %% Validate configuration

    assert(all(sum(S,1) >= 1), ...
        'Invalid all-bypassed branch.');

    assert(X(1,k) >= 0 && X(1,k) <= 1, ...
        'Battery SOC outside lookup range.');

    %% Evaluate electrical model

    [x_next,y] = HESS_Model( ...
        X(:,k),S,Iload(k),p,dt);

    %% Store states

    SOC(k) = y.SOC;
    Vsc(:,:,k) = y.Vsc;

    %% Store electrical outputs

    Vbus(k) = y.Vbus;
    Vbat_oc(k) = y.Vbat_oc;

    Ibat(k) = y.Ibat;
    Ibranch(:,k) = y.Ibranch;

    Vbranch(:,k) = y.Vbranch;

    %% Store energy and losses

    Esc(k) = y.Esc;

    Ploss(k) = y.Ploss;
    Ploss_bat(k) = y.Ploss_bat;
    Ploss_sc(k) = y.Ploss_sc;

    %% Store verification outputs

    KCLerr(k) = y.KCLerr;
    PowerErr(k) = y.PowerErr;

    LimitViolation(k) = y.LimitViolation;

    %% Propagate states

    if k < N

        X(:,k+1) = x_next;

    end

end

%% Performance metrics

Ibat_peak = max(abs(Ibat));

Ibat_rms = sqrt(mean(Ibat(1:end-1).^2));

E_loss_bat = sum(Ploss_bat(1:end-1))*dt;
E_loss_sc = sum(Ploss_sc(1:end-1))*dt;

E_loss = E_loss_bat + E_loss_sc;

Nswitch = sum(abs(diff(S_history,1,3)),'all');

fprintf('\n--- DYNAMIC SWITCHING PERFORMANCE ---\n');

fprintf('Initial SOC: %.4f %%\n',SOC(1)*100);
fprintf('Final SOC: %.4f %%\n',SOC(end)*100);

fprintf('Peak battery current: %.4f A\n',Ibat_peak);
fprintf('RMS battery current: %.4f A\n',Ibat_rms);

fprintf('Battery energy loss: %.4f J\n',E_loss_bat);
fprintf('SC energy loss: %.4f J\n',E_loss_sc);
fprintf('Total energy loss: %.4f J\n',E_loss);

fprintf('Initial SC energy: %.4f J\n',Esc(1));
fprintf('Final SC energy: %.4f J\n',Esc(end));

fprintf('Total module switching transitions: %d\n',Nswitch);

fprintf('Maximum KCL error: %.3e A\n', ...
    max(abs(KCLerr)));

fprintf('Maximum power balance error: %.3e W\n', ...
    max(abs(PowerErr)));

fprintf('Samples with limit violations: %d\n', ...
    nnz(LimitViolation));

fprintf('Duration of limit violations: %.3f s\n', ...
    nnz(LimitViolation(1:end-1))*dt);

%% Switching response plots

figure('Name','Dynamic Switching Response');

tiledlayout(3,2);

nexttile;
stairs(t,p.Ns-Ninserted.','LineWidth',1.5);
xlabel('Time [s]');
ylabel('Bypassed modules');
legend('Branch 1','Branch 2');
title('Switching Configuration');
grid on;

nexttile;
plot(t,Vbus,'LineWidth',1.5);
hold on;
plot(t,Vbat_oc,'--','LineWidth',1.2);
xlabel('Time [s]');
ylabel('Voltage [V]');
legend('Bus voltage','Battery OCV');
title('DC Bus Voltage');
grid on;

nexttile;
plot(t,Ibat,'LineWidth',1.5);
hold on;
yline(p.Ibat_dis_max,'r--');
yline(-p.Ibat_ch_max,'r--');
yline(0,'k:');
xlabel('Time [s]');
ylabel('Current [A]');
title('Battery Current');
grid on;

nexttile;
plot(t,Ibranch.','LineWidth',1.5);
hold on;
yline(p.Isc_dis_max,'r--');
yline(-p.Isc_ch_max,'r--');
yline(0,'k:');
xlabel('Time [s]');
ylabel('Current [A]');
legend('Branch 1','Branch 2');
title('SC Branch Currents');
grid on;

nexttile;
plot(t,Vbranch.','LineWidth',1.5);
hold on;
plot(t,Vbat_oc,'k--','LineWidth',1.2);
xlabel('Time [s]');
ylabel('Voltage [V]');
legend('Branch 1','Branch 2','Battery OCV');
title('Equivalent Branch Voltages');
grid on;

nexttile;
stairs(t,LimitViolation,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Violation');
yticks([0 1]);
ylim([-0.1 1.1]);
title('Operating Limit Monitoring');
grid on;

%% State evolution plots

figure('Name','State Evolution');

tiledlayout(2,2);

nexttile;
plot(t,SOC*100,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('SOC [%]');
title('Battery SOC');
grid on;

nexttile;
plot(t,squeeze(Vsc(1,1,:)),'LineWidth',1.5);
hold on;
plot(t,squeeze(Vsc(2,1,:)),'LineWidth',1.5);
plot(t,squeeze(Vsc(3,1,:)),'--','LineWidth',1.5);
xlabel('Time [s]');
ylabel('Voltage [V]');
legend('Module 1','Module 2','Module 3');
title('Branch 1 Module Voltages');
grid on;

nexttile;
plot(t,squeeze(Vsc(1,2,:)),'LineWidth',1.5);
hold on;
plot(t,squeeze(Vsc(2,2,:)),'--','LineWidth',1.5);
xlabel('Time [s]');
ylabel('Voltage [V]');
legend('Module 1','Module 2');
title('Branch 2 Module Voltages');
grid on;

nexttile;
plot(t,Esc,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Energy [J]');
title('Total SC Stored Energy');
grid on;

%% Power loss plots

figure('Name','Switching Power Losses');

tiledlayout(2,1);

nexttile;
plot(t,Ploss_bat,'LineWidth',1.5);
hold on;
plot(t,Ploss_sc,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Power [W]');
legend('Battery','SC Bank');
title('Component Power Losses');
grid on;

nexttile;
plot(t,Ploss,'LineWidth',1.5);
xlabel('Time [s]');
ylabel('Power [W]');
title('Total Resistive Power Loss');
grid on;

%% Model verification

figure('Name','Model Verification');

tiledlayout(2,1);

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
