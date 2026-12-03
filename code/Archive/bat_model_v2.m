%% Batter + SC Model draft code v2
clear; clc; close all;

%% 1. Simulation & Time Parameters
dt = 0.05;                  % Time step [s]
t_end = 60;                 % Total simulation time [s]
time = 0:dt:t_end;
num_steps = length(time);

%% 2. Component Parameters Definition
% Supercapacitors (32 count)
N_sc = 32;
C_sc = 318.9 * ones(N_sc, 1);       % Capacitance [F]
R_esr = 0.7e-3;                     % Supercapacitor ESR [ohm]
R_mosfet = 0.6e-3;                  % FET switch resistance [ohm]
R_term_sc = R_esr + R_mosfet;       % Total resistance per SC module when engaged [ohm]
V_sc_rated = 3.0;                   % Rated voltage [V]
V_sc_limit = 3.1;                   % Hard upper voltage limit [V]
V_sc_init = 0.5 * ones(N_sc, 1);    % Initial voltage at key-on [V]

% Fixed Battery Pack (12S4P Li-ion) 
Q_bat_pack = 12.612;                % Pack capacity [Ah]
SOC_bat_init = 0.9;                 % Initial SOC 
R0_bat = 0.045;                     % Equivalent internal resistance of battery pack [ohm]

%% 3. Pre-allocation & Initialization
V_sc = V_sc_init;                   % Voltage vector of SC modules [V]
SOC_bat = SOC_bat_init;             % Battery State of Charge [0 to 1]

% Log vars for plotting
log_V_bus = zeros(1, num_steps);
log_I_load = zeros(1, num_steps);
log_I_sc = zeros(1, num_steps);
log_I_bat = zeros(1, num_steps);
log_SOC_bat = zeros(1, num_steps);
log_V_sc_avg = zeros(1, num_steps);

%% 4. Drive cycle def
I_load = 10 * ones(1, num_steps);
I_load(time >= 10 & time < 25) = 45;   % high  demand
I_load(time >= 25 & time < 40) = -15;  % regen braking
I_load(time >= 40) = 20;               % cruising / no acc

%% 5. Main Simulation Loop
for k = 1:num_steps
    t = time(k);
    I_L = I_load(k);
    
    %% i. Switching Logic (Switch Status)
    swt_stat = double(V_sc < V_sc_limit & V_sc > 0.1); 
    
    %% ii. Battery OCV est - SOC lookup?
    % Need to approximate the OCV curve as a function of SOC somehow...
    % OCV_cell = ; 
    OCV_bat = 12 * OCV_cell; 
    
    %% iii. Parallel Bus Solver (Kirchhoff's Laws)    
    sum_sc_V = sum(swt_stat .* V_sc);
    sum_sc_R = sum(swt_stat * R_term_sc);
    
    numerator = sum_sc_V - (OCV_bat - I_L * R0_bat);
    denominator = sum_sc_R + R0_bat;
    
    % sc string current calc
    if denominator > 0
        I_sc = numerator / denominator;
    else
        I_sc = 0;
    end
    
    I_bat = I_L - I_sc;  % Battery current
    
    % Bus voltage
    V_bus = OCV_bat - I_bat * R0_bat;
    
    %% iv. Euler integration
    % Effective current through each SC module
    I_eff_sc = swt_stat * I_sc;
    
    % Update Supercapacitor voltages
    V_sc = V_sc + (I_eff_sc ./ C_sc) * dt;
    
    % Update Battery SOC via Coulomb Counting
    SOC_bat = SOC_bat - (I_bat * dt) / (Q_bat_pack * 3600);
    
    %% E. Log Data
    log_V_bus(k) = V_bus;
    log_I_load(k) = I_L;
    log_I_sc(k) = I_sc;
    log_I_bat(k) = I_bat;
    log_SOC_bat(k) = SOC_bat;
    log_V_sc_avg(k) = mean(V_sc(swt_stat == 1)); % Average voltage of active SC modules
end

%% 6. Plotting Results
figure('Name', 'HESS Simulation Results', 'Position', [100, 100, 900, 700]);

subplot(3,1,1);
plot(time, log_I_load, 'k-', 'LineWidth', 2); hold on;
plot(time, log_I_sc, 'r--', 'LineWidth', 2);
plot(time, log_I_bat, 'b-.', 'LineWidth', 2);
grid on; legend('Load Current', 'SC String Current', 'Battery Current', 'Location', 'Best');
ylabel('Current/A'); title('HESS Dynamic Current Distribution');

subplot(3,1,2);
plot(time, log_V_bus, 'm-', 'LineWidth', 2); hold on;
plot(time, log_V_sc_avg, 'g--', 'LineWidth', 2);
grid on; legend('DC Bus Voltage', 'Avg SC Module Voltage', 'Location', 'Best');
ylabel('Voltage/V'); title('Bus and Supercapacitor Voltages');

subplot(3,1,3);
plot(time, log_SOC_bat * 100, 'b-', 'LineWidth', 2);
grid on; ylabel('Battery SOC/%'); xlabel('Time/s');
title('Battery Pack State of Charge');