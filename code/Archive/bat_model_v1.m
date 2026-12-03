%% Draft code for first version of the battery + SC model

% Model (Fig 3.2):  V_bus = V_B - R_B*I_B = V_SC - R_SC*I_sc,  I_load = I_B + I_sc
% Run with reconfiguration ON and OFF and compare.
clear; clc; close all;

%% ---------------- Parameters ----------------
p.V_B      = 48;      % battery open-circuit voltage [V] (held constant)
p.R_B      = 0.050;   % battery internal resistance [ohm]
p.C_cell   = 500;     % single SC cell capacitance [F]
p.ESR_cell = 0.002;   % single SC cell ESR [ohm]
p.Vc_max   = 2.7;     % SC cell max voltage [V]
p.Ns_tot   = 24;      % series positions available in pack (Fig 3.1 columns' rows)
p.Np       = 2;       % parallel strings (assumed identical)
p.band     = 2;       % V: add a series cell when V_SC < V_B - band

dt = 1e-3;            % time step [s]
T  = 120;             % sim length [s]
t  = 0:dt:T;

% Load current profile [A]: base load + periodic pulses
I_load = 20*ones(size(t));
pulse  = mod(t,20) > 5 & mod(t,20) < 8;     % 3 s pulse every 20 s
I_load(pulse) = 120;

%% ---------------- Run both cases ----------------
resR = run_hess(t, dt, I_load, p, true);    % reconfigurable
resF = run_hess(t, dt, I_load, p, false);   % fixed series count

%% ---------------- Plots ----------------
figure('Name','HESS simulation','Position',[100 100 1000 800]);
subplot(4,1,1); plot(t, I_load,'k'); grid on; ylabel('I_{load} [A]');
title('HESS: battery + reconfigurable SC pack');

subplot(4,1,2); hold on; grid on;
plot(t, resR.I_B,'b'); plot(t, resR.I_sc,'r');
plot(t, resF.I_B,'b--'); plot(t, resF.I_sc,'r--');
ylabel('Current [A]'); legend('I_B (reconf)','I_{sc} (reconf)','I_B (fixed)','I_{sc} (fixed)');

subplot(4,1,3); hold on; grid on;
plot(t, resR.V_SC,'r'); plot(t, resR.V_bus,'g'); plot(t, resF.V_SC,'r--');
yline(p.V_B,'b:'); ylabel('Voltage [V]');
legend('V_{SC} (reconf)','V_{bus} (reconf)','V_{SC} (fixed)','V_B');

subplot(4,1,4); stairs(t, resR.Ns_act,'m'); grid on;
ylabel('Active series cells'); xlabel('Time [s]');

fprintf('Peak battery current: reconfig %.1f A, fixed %.1f A\n', ...
    max(resR.I_B), max(resF.I_B));
fprintf('Battery I^2R loss:    reconfig %.1f J, fixed %.1f J\n', ...
    sum(resR.I_B.^2)*p.R_B*dt, sum(resF.I_B.^2)*p.R_B*dt);

%% ---------------- Simulation function ----------------
function res = run_hess(t, dt, I_load, p, reconfig)
N = numel(t);
vc = p.Vc_max*ones(p.Ns_tot,1);          % cell voltages (series positions)
if reconfig
    Ns = ceil(p.V_B/p.Vc_max);           % start near battery voltage
else
    Ns = p.Ns_tot;                       % fixed: all cells in series
end
[res.I_B,res.I_sc,res.V_SC,res.V_bus,res.Ns_act] = deal(zeros(1,N));

for k = 1:N
    % Active-pack equivalent circuit
    V_SC = sum(vc(1:Ns));
    R_SC = Ns*p.ESR_cell/p.Np;
    C_eq = p.C_cell*p.Np/Ns;

    % Reconfiguration: add a charged cell in series as V_SC sags
    if reconfig && Ns < p.Ns_tot && V_SC < p.V_B - p.band
        Ns = Ns + 1;
        V_SC = sum(vc(1:Ns)); R_SC = Ns*p.ESR_cell/p.Np; C_eq = p.C_cell*p.Np/Ns; 
    end

    % Solve the two-source parallel circuit (KVL/KCL)
    I_B  = (p.V_B - V_SC + R_SC*I_load(k)) / (p.R_B + R_SC);
    I_sc = I_load(k) - I_B;
    V_bus = V_SC - R_SC*I_sc;

    % Log
    res.I_B(k)=I_B; res.I_sc(k)=I_sc; res.V_SC(k)=V_SC;
    res.V_bus(k)=V_bus; res.Ns_act(k)=Ns;

    % SC state update (forward Euler); I_sc positive = discharging
    vc(1:Ns) = max(vc(1:Ns) - (I_sc/p.Np)/p.C_cell*dt, 0);
    % (bypassed cells hold their charge)
    % Note: C_eq = C_cell*Np/Ns is implied by the per-cell update above.
end
end
