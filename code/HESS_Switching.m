%% Battery-Supercapacitor HESS Electrical Model
% Stage 4: Switching Behaviour Investigation
%
% Battery configuration: 12s4p
% SC configuration:      21s2p
%
% Sign convention:
% Positive current = discharge
% Negative current = charge
%
% Switching convention:
% S(i,j) = 1: Module inserted
% S(i,j) = 0: Module bypassed

clear;
clc;
close all;

%% 1. Battery parameters

% Load existing battery parameter structure
Battery_Parameters;

p.Bat_Ns = 12;
p.Bat_Np = 4;

p.Qcell = 3.153;                 % Cell capacity [Ah]
p.Qbat = p.Bat_Np * p.Qcell;      % Pack capacity [Ah]

p.SOC_init = 0.80;

% Pack-level lookup tables
p.OCV_pack_map = p.Bat_Ns * p.OCV_cell_map;

p.R0_pack_map = ...
    (p.Bat_Ns / p.Bat_Np) * p.R0_cell_map;

% SOC lookup table
SOC_map = linspace(0,1,numel(p.OCV_cell_map));

%% 2. Supercapacitor parameters

p.Ns = 21;          % SC modules per branch
p.Np = 2;           % Number of parallel branches

p.Csc = 500;        % Module capacitance [F]
p.RESR = 0.005;     % Module ESR [Ohm]
p.Rsw = 0.001;      % Switch ON resistance [Ohm]

p.Vsc_min = 1.5;    % Minimum module voltage [V]
p.Vsc_max = 2.7;    % Maximum module voltage [V]

p.Nsc_total = p.Ns * p.Np;

%% 3. Simulation parameters

dt = 0.01;          % Simulation time step [s]
t_end = 60;         % Simulation duration [s]

t = 0:dt:t_end;
N = length(t);

%% 4. Select switching experiment

% Experiment 0: Passive baseline (all inserted)
% Experiment 1: Single module bypass and reinsertion
% Experiment 2: Symmetric bypass and reinsertion
% Experiment 3: Bypass during increased load
% Experiment 4: Bypass during regeneration

experiment = 1;

experiment_names = {
    'Passive baseline'
    'Single module bypass and reinsertion'
    'Symmetric bypass and reinsertion'
    'Bypass during increased load'
    'Bypass during regeneration'
};

assert(ismember(experiment,0:4), ...
    'Invalid experiment number.');

experiment_name = experiment_names{experiment+1};

%% 5. Load demand

% Positive current: traction
% Negative current: regeneration

I_load = 2 * ones(1,N);

I_load(t >= 20 & t < 40) = 4;
I_load(t >= 40) = -1;

%% 6. Initial system states

SOC_bat = p.SOC_init;

% Initial battery open-circuit voltage
V_bat_init = interp1( ...
    SOC_map, ...
    p.OCV_pack_map, ...
    SOC_bat, ...
    'linear');

% Initialise all SC branch voltages to battery OCV
V_sc_init = V_bat_init / p.Ns;

% Individual SC module voltage matrix
V_sc = V_sc_init * ones(p.Ns,p.Np);

% Initial switching configuration
S = ones(p.Ns,p.Np);

% Previous switching configuration
S_prev = S;

assert(V_sc_init >= p.Vsc_min && ...
       V_sc_init <= p.Vsc_max, ...
       'Initial SC voltage outside operating limits.');

%% 7. Preallocate logging arrays

% Battery variables
log_SOC_bat = zeros(1,N);
log_V_bat = zeros(1,N);
log_R_bat = zeros(1,N);
log_I_bat = zeros(1,N);

% Common DC bus
log_V_bus = zeros(1,N);

% SC branch variables
log_V_branch = zeros(p.Np,N);
log_R_branch = zeros(p.Np,N);
log_I_branch = zeros(p.Np,N);

% Individual SC module variables
log_V_sc = zeros(p.Ns,p.Np,N);
log_I_module = zeros(p.Ns,p.Np,N);

% Switching variables
log_S = zeros(p.Ns,p.Np,N);
log_N_inserted = zeros(p.Np,N);
log_switch_events = zeros(1,N);

% Energy variables
log_E_sc = zeros(1,N);

% Power variables
log_P_load = zeros(1,N);
log_P_bat = zeros(1,N);
log_P_sc = zeros(p.Np,N);

% Resistive power losses
log_P_loss_bat = zeros(1,N);
log_P_loss_sc = zeros(p.Np,N);
log_P_loss_total = zeros(1,N);

% Electrical verification
log_KCL_error = zeros(1,N);
log_power_error = zeros(1,N);

% SC voltage constraint monitoring
log_SC_voltage_violation = false(1,N);

%% 8. Main simulation loop

for k = 1:N

    %% 8.1 Current load demand

    I_L = I_load(k);

    %% 8.2 Battery SOC-dependent parameters

    % Stop if SOC leaves the lookup table domain
    assert(SOC_bat >= 0 && SOC_bat <= 1, ...
        'Battery SOC outside lookup table range.');

    % Battery open-circuit voltage
    V_bat = interp1( ...
        SOC_map, ...
        p.OCV_pack_map, ...
        SOC_bat, ...
        'linear');

    % Battery internal resistance
    R_bat = interp1( ...
        SOC_map, ...
        p.R0_pack_map, ...
        SOC_bat, ...
        'linear');

    %% 8.3 Determine switching configuration

    % Default: all modules inserted
    S = ones(p.Ns,p.Np);

    switch experiment

        case 0

            % Passive baseline
            % All modules remain inserted

        case 1

            % Bypass module 1 in branch 1
            % between 10 and 15 seconds

            if t(k) >= 10 && t(k) < 15
                S(1,1) = 0;
            end

        case 2

            % Bypass module 1 in both branches
            % between 10 and 15 seconds

            if t(k) >= 10 && t(k) < 15
                S(1,:) = 0;
            end

        case 3

            % Bypass module 1 in branch 1
            % during the increased load period

            if t(k) >= 25 && t(k) < 30
                S(1,1) = 0;
            end

        case 4

            % Bypass module 1 in branch 1
            % during regeneration

            if t(k) >= 45 && t(k) < 50
                S(1,1) = 0;
            end

    end

    %% 8.4 Validate switching configuration

    % Ensure switching variables are binary
    assert(all(S(:) == 0 | S(:) == 1), ...
        'Non-binary switching configuration.');

    % Prevent an entirely bypassed branch
    assert(all(sum(S,1) >= 1), ...
        'Invalid configuration: all-bypassed branch.');

    % Number of inserted modules in each branch
    N_inserted = sum(S,1);

    % Number of module state changes
    N_switch_events = nnz(S ~= S_prev);

    %% 8.5 Equivalent SC branch voltages

    % Only inserted modules contribute voltage
    V_branch = sum(S .* V_sc,1);

    %% 8.6 Equivalent SC branch resistances

    % Inserted module:
    % R_inserted = RESR + Rsw
    %
    % Bypassed module:
    % R_bypassed = Rsw

    R_branch = ...
        p.Ns * p.Rsw + ...
        p.RESR * N_inserted;

    %% 8.7 Calculate branch conductances

    G_bat = 1 / R_bat;

    G_branch = 1 ./ R_branch;

    %% 8.8 Solve common DC bus voltage

    % Derived using KCL:
    % I_load = I_bat + sum(I_branch)

    V_bus = ...
        (V_bat * G_bat ...
        + sum(V_branch .* G_branch) ...
        - I_L) ...
        / (G_bat + sum(G_branch));

    %% 8.9 Calculate battery and SC branch currents

    I_bat = (V_bat - V_bus) / R_bat;

    I_branch = ...
        (V_branch - V_bus) ./ R_branch;

    %% 8.10 Individual SC module currents

    % Inserted modules carry branch current.
    % Bypassed capacitor current is zero.

    I_module = S .* ...
        repmat(I_branch,p.Ns,1);

    %% 8.11 Calculate total SC stored energy

    % Includes both inserted and bypassed modules

    E_sc = sum(0.5 * p.Csc * V_sc(:).^2);

    %% 8.12 Calculate terminal powers

    P_load = V_bus * I_L;

    P_bat = V_bus * I_bat;

    P_sc = V_bus .* I_branch;

    %% 8.13 Calculate resistive power losses

    % Battery internal resistance losses
    P_loss_bat = I_bat^2 * R_bat;

    % SC ESR and switch conduction losses
    P_loss_sc = I_branch.^2 .* R_branch;

    % Total system resistive losses
    P_loss_total = ...
        P_loss_bat + sum(P_loss_sc);

    %% 8.14 Verify Kirchhoff's Current Law

    KCL_error = ...
        I_L - I_bat - sum(I_branch);

    %% 8.15 Verify electrical power balance

    % Internal source power
    P_source = ...
        V_bat * I_bat + ...
        sum(V_branch .* I_branch);

    % Source power = load power + resistive losses
    power_error = ...
        P_source - P_load - P_loss_total;

    %% 8.16 Monitor SC voltage constraints

    SC_voltage_violation = any( ...
        V_sc(:) < p.Vsc_min | ...
        V_sc(:) > p.Vsc_max);

    %% 8.17 Log current system states and outputs

    % Battery
    log_SOC_bat(k) = SOC_bat;
    log_V_bat(k) = V_bat;
    log_R_bat(k) = R_bat;
    log_I_bat(k) = I_bat;

    % DC bus
    log_V_bus(k) = V_bus;

    % SC branches
    log_V_branch(:,k) = V_branch(:);
    log_R_branch(:,k) = R_branch(:);
    log_I_branch(:,k) = I_branch(:);

    % Individual modules
    log_V_sc(:,:,k) = V_sc;
    log_I_module(:,:,k) = I_module;

    % Switching
    log_S(:,:,k) = S;
    log_N_inserted(:,k) = N_inserted(:);
    log_switch_events(k) = N_switch_events;

    % Energy
    log_E_sc(k) = E_sc;

    % Terminal powers
    log_P_load(k) = P_load;
    log_P_bat(k) = P_bat;
    log_P_sc(:,k) = P_sc(:);

    % Power losses
    log_P_loss_bat(k) = P_loss_bat;
    log_P_loss_sc(:,k) = P_loss_sc(:);
    log_P_loss_total(k) = P_loss_total;

    % Verification
    log_KCL_error(k) = KCL_error;
    log_power_error(k) = power_error;

    % Constraint monitoring
    log_SC_voltage_violation(k) = ...
        SC_voltage_violation;

    %% 8.18 Update system states

    % Do not integrate beyond the final time sample
    if k < N

        % SC voltage dynamics
        V_sc = V_sc ...
            - (I_module ./ p.Csc) * dt;

        % Battery SOC dynamics
        SOC_bat = SOC_bat ...
            - (I_bat * dt) / (3600 * p.Qbat);

    end

    %% 8.19 Store previous switching configuration

    S_prev = S;

end

%% 9. Post-processing

% Cumulative resistive energy losses [J]
log_E_loss_total = ...
    [0, cumsum(log_P_loss_total(1:end-1))*dt];

log_E_loss_bat = ...
    [0, cumsum(log_P_loss_bat(1:end-1))*dt];

log_E_loss_sc = ...
    [0, cumsum(sum(log_P_loss_sc(:,1:end-1),1))*dt];

% Combined SC current
log_I_sc_total = sum(log_I_branch,1);

% Battery RMS current
I_bat_RMS = sqrt(mean(log_I_bat(1:end-1).^2));

% Peak battery current magnitude
I_bat_peak = max(abs(log_I_bat));

% Peak SC branch current magnitude
I_sc_peak = max(abs(log_I_branch(:)));

% Maximum electrical verification errors
max_KCL_error = max(abs(log_KCL_error));

max_power_error = max(abs(log_power_error));

% Total module switching events
total_switch_events = sum(log_switch_events);

% Net battery charge depletion [Ah]
Q_bat_used = ...
    sum(log_I_bat(1:end-1))*dt / 3600;

% Individual module voltage extrema
V_sc_min_actual = min(log_V_sc(:));
V_sc_max_actual = max(log_V_sc(:));

%% 10. Display simulation results

fprintf('\n========================================\n');
fprintf('HESS SWITCHING INVESTIGATION\n');
fprintf('========================================\n');

fprintf('Experiment: %s\n',experiment_name);

fprintf('\nBattery configuration: %ds%dp\n', ...
    p.Bat_Ns,p.Bat_Np);

fprintf('SC configuration: %ds%dp\n', ...
    p.Ns,p.Np);

fprintf('\n--- Initial Conditions ---\n');

fprintf('Battery OCV: %.4f V\n',V_bat_init);

fprintf('Initial SC voltage: %.4f V\n', ...
    V_sc_init);

fprintf('Initial SC energy: %.2f J\n', ...
    log_E_sc(1));

fprintf('\n--- Electrical Performance ---\n');

fprintf('Minimum bus voltage: %.4f V\n', ...
    min(log_V_bus));

fprintf('Maximum bus voltage: %.4f V\n', ...
    max(log_V_bus));

fprintf('Battery RMS current: %.4f A\n', ...
    I_bat_RMS);

fprintf('Peak battery current magnitude: %.4f A\n', ...
    I_bat_peak);

fprintf('Peak SC branch current magnitude: %.4f A\n', ...
    I_sc_peak);

fprintf('Net battery charge depletion: %.6f Ah\n', ...
    Q_bat_used);

fprintf('\n--- Energy Performance ---\n');

fprintf('Battery energy losses: %.4f J\n', ...
    log_E_loss_bat(end));

fprintf('SC energy losses: %.4f J\n', ...
    log_E_loss_sc(end));

fprintf('Total energy losses: %.4f J\n', ...
    log_E_loss_total(end));

fprintf('\n--- Switching Performance ---\n');

fprintf('Total module switching events: %d\n', ...
    total_switch_events);

fprintf('Minimum SC module voltage: %.4f V\n', ...
    V_sc_min_actual);

fprintf('Maximum SC module voltage: %.4f V\n', ...
    V_sc_max_actual);

fprintf('SC voltage violation samples: %d\n', ...
    nnz(log_SC_voltage_violation));

fprintf('\n--- Model Verification ---\n');

fprintf('Maximum KCL residual: %.3e A\n', ...
    max_KCL_error);

fprintf('Maximum power balance residual: %.3e W\n', ...
    max_power_error);

fprintf('========================================\n');

%% 11. Figure 1: Overall HESS performance

figure('Name','Overall HESS Performance', ...
       'Position',[100 100 1400 750]);

tiledlayout(3,2);

% Load demand
nexttile;
stairs(t,I_load,'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Load current [A]');
title('Load Demand');

% Common DC bus
nexttile;
plot(t,log_V_bus,'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Bus voltage [V]');
title('Common DC Bus');

% Current sharing
nexttile;
plot(t,log_I_bat,'LineWidth',1.5);
hold on;
plot(t,log_I_branch(1,:),'LineWidth',1.5);
plot(t,log_I_branch(2,:),'LineWidth',1.5);
yline(0,'k:');
grid on;
xlabel('Time [s]');
ylabel('Current [A]');
title('Current Sharing');
legend('Battery','SC Branch 1','SC Branch 2', ...
       'Location','best');

% Battery SOC
nexttile;
plot(t,100*log_SOC_bat,'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('SOC [%]');
title('Battery State of Charge');

% Representative SC module voltages
nexttile;
plot(t,squeeze(log_V_sc(1,1,:)), ...
    'LineWidth',1.5);
hold on;
plot(t,squeeze(log_V_sc(1,2,:)), ...
    '--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Module voltage [V]');
title('Representative SC Module Voltages');
legend('Branch 1','Branch 2','Location','best');

% Total SC stored energy
nexttile;
plot(t,log_E_sc,'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('SC energy [J]');
title('Total SC Stored Energy');

sgtitle(experiment_name);

%% 12. Figure 2: Switching behaviour

figure('Name','Switching Behaviour', ...
       'Position',[100 100 1400 750]);

tiledlayout(3,2);

% Number of inserted modules
nexttile;
stairs(t,log_N_inserted(1,:), ...
    'LineWidth',1.5);
hold on;
stairs(t,log_N_inserted(2,:), ...
    '--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Inserted modules');
title('Number of Inserted SC Modules');
legend('Branch 1','Branch 2','Location','best');
ylim([0 p.Ns+1]);

% Equivalent internal voltages
nexttile;
plot(t,log_V_bat,'LineWidth',1.5);
hold on;
plot(t,log_V_branch(1,:),'LineWidth',1.5);
plot(t,log_V_branch(2,:),'LineWidth',1.5);
plot(t,log_V_bus,'k--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Voltage [V]');
title('Internal Branch and Bus Voltages');
legend('Battery OCV','SC Branch 1', ...
       'SC Branch 2','DC Bus', ...
       'Location','best');

% Bypassed versus continuously inserted module
nexttile;
plot(t,squeeze(log_V_sc(1,1,:)), ...
    'LineWidth',1.5);
hold on;
plot(t,squeeze(log_V_sc(2,1,:)), ...
    '--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Module voltage [V]');
title('Individual Module Voltage Comparison');
legend('Module 1','Module 2','Location','best');

% Individual module currents
nexttile;
plot(t,squeeze(log_I_module(1,1,:)), ...
    'LineWidth',1.5);
hold on;
plot(t,squeeze(log_I_module(2,1,:)), ...
    '--','LineWidth',1.5);
yline(0,'k:');
grid on;
xlabel('Time [s]');
ylabel('Capacitor current [A]');
title('Individual Module Currents');
legend('Module 1','Module 2','Location','best');

% Branch 1 switching states
nexttile;
imagesc(t,1:p.Ns,squeeze(log_S(:,1,:)));
axis xy;
clim([0 1]);
cb = colorbar;
cb.Ticks = [0 1];
cb.TickLabels = {'Bypassed','Inserted'};
xlabel('Time [s]');
ylabel('Module index');
title('Branch 1 Switching States');

% Branch 2 switching states
nexttile;
imagesc(t,1:p.Ns,squeeze(log_S(:,2,:)));
axis xy;
clim([0 1]);
cb = colorbar;
cb.Ticks = [0 1];
cb.TickLabels = {'Bypassed','Inserted'};
xlabel('Time [s]');
ylabel('Module index');
title('Branch 2 Switching States');

sgtitle(experiment_name);

%% 13. Figure 3: Energy and model verification

figure('Name','Energy and Verification', ...
       'Position',[100 100 1400 750]);

tiledlayout(3,2);

% Terminal power distribution
nexttile;
plot(t,log_P_load,'k--','LineWidth',1.5);
hold on;
plot(t,log_P_bat,'LineWidth',1.5);
plot(t,sum(log_P_sc,1),'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Power [W]');
title('Terminal Power Distribution');
legend('Load','Battery','Combined SC', ...
       'Location','best');

% Instantaneous resistive losses
nexttile;
plot(t,log_P_loss_bat,'LineWidth',1.5);
hold on;
plot(t,sum(log_P_loss_sc,1),'LineWidth',1.5);
plot(t,log_P_loss_total,'k--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Power loss [W]');
title('Instantaneous Resistive Losses');
legend('Battery','SC Bank','Total', ...
       'Location','best');

% Cumulative energy losses
nexttile;
plot(t,log_E_loss_bat,'LineWidth',1.5);
hold on;
plot(t,log_E_loss_sc,'LineWidth',1.5);
plot(t,log_E_loss_total,'k--','LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Energy loss [J]');
title('Cumulative Energy Losses');
legend('Battery','SC Bank','Total', ...
       'Location','best');

% KCL verification
nexttile;
plot(t,log_KCL_error,'LineWidth',1.2);
grid on;
xlabel('Time [s]');
ylabel('KCL residual [A]');
title('Kirchhoff Current Law Verification');

% Power balance verification
nexttile;
plot(t,log_power_error,'LineWidth',1.2);
grid on;
xlabel('Time [s]');
ylabel('Power residual [W]');
title('Electrical Power Balance Verification');

% Switching event count
nexttile;
stairs(t,cumsum(log_switch_events), ...
    'LineWidth',1.5);
grid on;
xlabel('Time [s]');
ylabel('Module state changes');
title('Cumulative Switching Events');

sgtitle(experiment_name);