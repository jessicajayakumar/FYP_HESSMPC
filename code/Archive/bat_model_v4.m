%% Battery + Supercapacitor HESS Model - draft v4 (32S1P supercapacitor string)
% Topology: fixed 12S4P Li-ion battery in PARALLEL with a reconfigurable
% supercapacitor (SC) pack. Here the pack is ONE series string of 32 modules
% (32S1P). Each module has two switches and can be INSERTED into the string
% or BYPASSED. Bypassed modules still conduct through their bypass FET.
%
% Why 32S: at 3.0 V/module the full string can reach 96 V, but the controller
% only inserts as many modules as needed to match the bus (~45-50 V). So the SC
% stays useful down to roughly 1.5 V/module (about 75% of its energy), instead
% of only the top slice of the voltage range as in a fixed 16-row string.
%
% Sign convention (everything is measured at the DC bus):
%   I_L   > 0 : load draws current (traction),  <QEWAz 0 : regen braking
%   I_sc  > 0 : SC string DISCHARGES into the bus,  < 0 : SC string CHARGES
%   I_bat > 0 : battery DISCHARGES,  < 0 : battery CHARGES
%   KCL at the bus:  I_L = I_bat + I_sc

clear; clc; close all;

%% 1. Simulation & time parameters
dt       = 0.05;               % Time step [s]
t_end    = 60;                 % Total simulation time [s]
time     = 0:dt:t_end;         % Time vector [s]
num_steps = length(time);

%% 2. SC pack topology
n_s  = 32;                     % Modules in series [-]
n_p  = 1;                      % Modules in parallel per position [-] (1 = single string)
N_sc = n_s * n_p;              % Total modules (= 32) [-]

%% 3. Supercapacitor parameters
C_mod      = 318.9;            % Capacitance of ONE module [F]
R_esr      = 0.7e-3;           % Module ESR [ohm]
R_mosfet   = 0.6e-3;           % On-resistance of one FET switch [ohm]
R_mod_on   = R_esr + R_mosfet; % Module resistance when inserted (ESR + FET) [ohm]
V_sc_limit = 3.1;              % Hard upper module voltage limit [V]
V_sc_min   = 0.1;              % Lowest module voltage we allow discharging to [V]
V_sc_init  = 0.5;              % Module voltage at key-on [V]

% Per-position equivalents (n_p identical modules in parallel act as one)
C_row     = n_p * C_mod;       % Position capacitance [F] (= 318.9 F when n_p = 1)
R_row_on  = R_mod_on / n_p;    % Inserted position resistance [ohm]
R_row_byp = R_mosfet / n_p;    % Bypassed position: current flows through bypass FET only [ohm]

%% 4. Battery parameters (12S4P Li-ion)
n_cells_s   = 12;              % Cells in series [-]
Q_bat_pack  = 12.612;          % Pack capacity [Ah]
SOC_bat_init = 0.9;            % Initial SOC [0..1]
R0_bat      = 0.045;           % Pack internal resistance [ohm]

% OCV vs SOC lookup table for ONE cell.
% !!! PLACEHOLDER NMC-like curve - REPLACE with your measured cell data !!!
soc_tab = 0:0.1:1;
ocv_tab = [3.00 3.35 3.50 3.58 3.64 3.70 3.78 3.88 3.98 4.08 4.18];  % [V]

%% 5. Controller parameters
I_sc_limit = 50;               % Max |SC string current| [A]. Models the switches being
                               % PWM/current-limited. NOTE: with 32 modules, adding or
                               % removing ONE module changes the string voltage by up to
                               % ~3 V, which is ~35-40 A of current because the loop
                               % resistance is only tens of milliohms. So the current can
                               % only be controlled in coarse steps unless one module is
                               % PWM'd. WITHOUT this limit, the inrush is several hundred
                               % amps. (Switch heat from the voltage mismatch is not
                               % modelled in this draft.)
tau_filt   = 10;               % Time constant of the battery current reference [s].
                               % The battery supplies the SLOW part of the load, the SC
                               % the FAST part.

%% 6. Drive cycle definition (load current at the bus)
I_load = 10 * ones(1, num_steps);          % baseline
I_load(time >= 10 & time < 25) = 45;       % hard acceleration (high demand)
I_load(time >= 25 & time < 40) = -15;      % regen braking
I_load(time >= 40)             = 20;       % cruising

%% 7. Initial states & log pre-allocation
V_row       = V_sc_init * ones(n_s, 1);    % Voltage of each module position [V]
SOC_bat     = SOC_bat_init;                % Battery SOC [0..1]
I_bat_ref   = I_load(1);                   % Filtered load current (battery reference) [A]

log_V_bus    = zeros(1, num_steps);
log_I_load   = zeros(1, num_steps);
log_I_sc     = zeros(1, num_steps);
log_I_bat    = zeros(1, num_steps);
log_SOC_bat  = zeros(1, num_steps);
log_V_sc_avg = NaN(1, num_steps);          % NaN where no module is inserted
log_k_ins    = zeros(1, num_steps);        % Number of inserted modules
log_V_str    = zeros(1, num_steps);        % SC string voltage [V]
log_I_mod    = zeros(1, num_steps);        % Current per SC module [A]

%% 8. Main simulation loop
for k = 1:num_steps
    I_L = I_load(k);

    %% i. Battery open-circuit voltage from SOC
    SOC_clamped = min(max(SOC_bat, 0), 1);                  % keep inside table range
    OCV_cell = interp1(soc_tab, ocv_tab, SOC_clamped, 'linear');
    OCV_bat  = n_cells_s * OCV_cell;                        % Pack OCV [V]

    %% ii. Controller: decide HOW MUCH current the SC should take
    % Battery handles the slow average (low-pass of the load),
    % the SC handles the difference (the fast transients).
    I_sc_target = I_L - I_bat_ref;                          % [A], + = SC discharge

    %% iii. Controller: decide WHICH modules to insert
    % V_open is the bus voltage if the battery alone carried the load.
    % The SC string must be ABOVE this to discharge, BELOW it to charge.
    V_open = OCV_bat - I_L * R0_bat;

    % Choose the module ordering and eligibility from the desired direction:
    if I_sc_target >= 0
        % Discharging: use the FULLEST modules first, skip empty ones.
        [~, order] = sort(V_row, 'descend');
        eligible   = V_row > V_sc_min;
    else
        % Charging: use the EMPTIEST modules first (this also balances the modules),
        % skip modules that are already at the voltage limit.
        [~, order] = sort(V_row, 'ascend');
        eligible   = V_row < V_sc_limit;
    end
    order = order(eligible(order));         % keep only eligible modules, in priority order
    m     = numel(order);                   % how many modules could be inserted

    % Try every candidate k_try = 0..m inserted modules and predict the string current.
    % (Vectorised: cumsum gives the string voltage for each k_try.)
    k_try = (0:m)';                                         % candidate module counts
    V_str = [0; cumsum(V_row(order))];                      % string voltage for each k_try [V]
    R_str = k_try * R_row_on + (n_s - k_try) * R_row_byp;   % string resistance [ohm]
    I_pred = (V_str - V_open) ./ (R_str + R0_bat);          % predicted I_sc [A]
    I_pred = min(max(I_pred, -I_sc_limit), I_sc_limit);     % current limiting
    I_pred(1) = 0;                                          % k_try = 0 -> string isolated
                                                            % (needs a pack contactor, which is
                                                            % NOT drawn in the figure; otherwise
                                                            % all-bypassed = short across battery)

    % Pick the module count whose predicted current is closest to the target.
    % min() returns the FIRST minimum, so ties go to fewer modules (less switching).
    [~, idx] = min(abs(I_pred - I_sc_target));
    k_ins = idx - 1;                                        % number of modules inserted

    swt_stat = false(n_s, 1);                               % 1 = inserted, 0 = bypassed
    swt_stat(order(1:k_ins)) = true;                        % (order(1:0) is empty -> all false)

    %% iv. Bus solver (Kirchhoff's laws)
    % Two parallel branches share the bus voltage:
    %   SC branch:      V_bus = V_string - I_sc  * R_string
    %   Battery branch: V_bus = OCV      - I_bat * R0
    % with I_bat = I_L - I_sc, solving for I_sc gives:
    %   I_sc = (V_string - (OCV - I_L*R0)) / (R_string + R0)
    if k_ins > 0
        V_string = sum(V_row(swt_stat));                         % series voltage of inserted modules [V]
        R_string = k_ins * R_row_on + (n_s - k_ins) * R_row_byp; % inserted + bypassed [ohm]
        I_sc = (V_string - V_open) / (R_string + R0_bat);        % [A]
        I_sc = min(max(I_sc, -I_sc_limit), I_sc_limit);          % same limit as the prediction
    else
        V_string = 0;
        I_sc = 0;                                                % string isolated
    end
    I_bat = I_L - I_sc;                                          % battery current from KCL [A]
    V_bus = OCV_bat - I_bat * R0_bat;                            % bus voltage [V]

    %% v. State updates (explicit Euler)
    % Modules are in series so each inserted module carries the full string current
    % (split across n_p parallel modules, which C_row already accounts for).
    % Discharge (I_sc > 0) must LOWER the voltage, hence the minus sign.
    V_row(swt_stat) = V_row(swt_stat) - (I_sc / C_row) * dt;

    % Battery SOC by Coulomb counting (discharge lowers SOC)
    SOC_bat = SOC_bat - (I_bat * dt) / (Q_bat_pack * 3600);

    % Low-pass filter of the load current -> next step's battery reference
    I_bat_ref = I_bat_ref + (dt / tau_filt) * (I_L - I_bat_ref);

    %% vi. Logging
    log_V_bus(k)   = V_bus;
    log_I_load(k)  = I_L;
    log_I_sc(k)    = I_sc;
    log_I_bat(k)   = I_bat;
    log_SOC_bat(k) = SOC_bat;
    log_k_ins(k)   = k_ins;
    log_V_str(k)   = V_string;
    log_I_mod(k)   = I_sc / n_p;                                 % current per parallel module
    if k_ins > 0
        log_V_sc_avg(k) = mean(V_row(swt_stat));                 % avg inserted-module voltage [V]
    end
end

%% 9. Plot results
figure('Name', 'HESS Simulation Results', 'Position', [100, 100, 900, 850]);

subplot(4,1,1);
plot(time, log_I_load, 'k-',  'LineWidth', 2); hold on;
plot(time, log_I_sc,   'r--', 'LineWidth', 2);
plot(time, log_I_bat,  'b-.', 'LineWidth', 2);
grid on; legend('Load Current', 'SC String Current', 'Battery Current', 'Location', 'Best');
ylabel('Current/A'); title('HESS Dynamic Current Distribution');

subplot(4,1,2);
plot(time, log_V_bus,    'm-',  'LineWidth', 2); hold on;
plot(time, log_V_str,    'c-',  'LineWidth', 1.5);
plot(time, log_V_sc_avg, 'g--', 'LineWidth', 2);
grid on; legend('DC Bus Voltage', 'SC String Voltage', 'Avg Inserted SC Module Voltage', 'Location', 'Best');
ylabel('Voltage/V'); title('Bus and Supercapacitor Voltages');

subplot(4,1,3);
stairs(time, log_k_ins, 'LineWidth', 2);
grid on; ylabel('Modules inserted'); ylim([0 n_s + 1]);
title('Number of SC Modules Inserted (0 = string isolated)');

subplot(4,1,4);
plot(time, log_SOC_bat * 100, 'b-', 'LineWidth', 2);
grid on; ylabel('Battery SOC/%'); xlabel('Time/s');
title('Battery Pack State of Charge');