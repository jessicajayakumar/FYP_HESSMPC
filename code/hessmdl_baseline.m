%% HESS electrical model: 48 V battery + 18s2p supercapacitors
% Illustrative parameters only. Quasi-steady resistive network; no switching transients.
clear; clc; close all;

%% Parameters
p.Ns = 21;                    % Modules in series per SC branch
p.Np = 2;                     % Parallel SC branches
p.Vbat_ocv = 48;               % Battery open-circuit voltage [V], held constant
p.Rbat = 0.10;                % Battery internal resistance [ohm]
p.Qbat_Ah = 10;               % Battery capacity [Ah]
p.Csc = 500;                  % Individual SC capacitance [F]
p.Resr = 0.005;               % Individual SC ESR [ohm]
p.Rsw_series = 0.001;         % ON resistance of insertion switch [ohm]
p.Rsw_bypass = 0.001;         % ON resistance of bypass switch [ohm]
p.Vsc_min = 1.5;              % Illustrative SC voltage lower limit [V]
p.Vsc_max = 2.7;              % Illustrative SC voltage upper limit [V]
p.Ibranch_max = 20;           % Illustrative branch current magnitude limit [A]
p.Ibat_max = 20;              % Illustrative battery current magnitude limit [A]
p.Vbus_min = 42;              % Illustrative bus voltage lower limit [V]
p.Vbus_max = 54;              % Illustrative bus voltage upper limit [V]
p.SOC_min = 0.1;              % Illustrative battery SOC lower limit
p.SOC_max = 0.9;              % Illustrative battery SOC upper limit

dt = 0.01;                    % Simulation timestep [s]
Tend = 60;                    % Duration [s]
t = 0:dt:Tend;
N = numel(t);

%% Initial states and fixed switching pattern
Vsc = zeros(p.Ns,p.Np,N);
Vsc(:,:,1) = p.Vbat_ocv/p.Ns;  % Exactly matched initial branch voltage
SOC = zeros(1,N);
SOC(1) = 0.80;
S = ones(p.Ns,p.Np);          % All modules inserted (no bypass transitions)
assert(all(ismember(S(:),[0 1])) && all(sum(S,1)>=1), ...
    'Invalid switching configuration: binary states and >=1 insertion required');

%% Preallocate logged outputs
Vbus = zeros(1,N);
Ibat = zeros(1,N);
Ibranch = zeros(p.Np,N);
Vbranch = zeros(p.Np,N);
Rbranch = zeros(p.Np,N);
Iload = zeros(1,N);
KCLerr = zeros(1,N);
Pload = zeros(1,N);
Ploss = zeros(1,N);
Esc = zeros(1,N);
violation = false(1,N);

%% Main simulation loop
for k = 1:N
    
    % Illustrative demand: discharge, higher discharge, then regeneration
    if t(k) < 20
        Iload(k) = 2;
    elseif t(k) < 40
        Iload(k) = 4;
    else
        Iload(k) = -1;
    end

    % Internal equivalent voltage and resistance of each SC branch
    Vbranch(:,k) = sum(S .* Vsc(:,:,k),1).';
    Rbranch(:,k) = sum(S .* (p.Resr+p.Rsw_series) + ...
                          (1-S).*p.Rsw_bypass,1).';

    % Common DC bus voltage from KCL
    Gbat = 1/p.Rbat;
    Gsc = 1./Rbranch(:,k);
    Vbus(k) = (p.Vbat_ocv*Gbat + sum(Vbranch(:,k).*Gsc) ...
               - Iload(k))/(Gbat+sum(Gsc));

    % Currents: positive means supplying the DC bus
    Ibat(k) = (p.Vbat_ocv-Vbus(k))/p.Rbat;
    Ibranch(:,k) = (Vbranch(:,k)-Vbus(k))./Rbranch(:,k);
    KCLerr(k) = Iload(k)-Ibat(k)-sum(Ibranch(:,k));
    Psource = p.Vbat_ocv*Ibat(k) + ...
        sum(Vbranch(:,k).*Ibranch(:,k));

    PowerErr(k) = Psource - Pload(k) - Ploss(k);

    % Power and energy monitoring
    Pload(k) = Vbus(k)*Iload(k);
    Ploss(k) = Ibat(k)^2*p.Rbat + sum(Ibranch(:,k).^2.*Rbranch(:,k));
    Esc(k) = 0.5*p.Csc*sum(Vsc(:,:,k).^2,'all');

    % Operating-limit flags: report, not enforce (not a safety controller)
    violation(k) = any(Vsc(:,:,k)<p.Vsc_min | Vsc(:,:,k)>p.Vsc_max,'all') ...
        || SOC(k)<p.SOC_min || SOC(k)>p.SOC_max ...
        || any(abs(Ibranch(:,k))>p.Ibranch_max) ...
        || abs(Ibat(k))>p.Ibat_max ...
        || Vbus(k)<p.Vbus_min || Vbus(k)>p.Vbus_max;

    if k < N
        % Capacitor current equals branch current only if inserted
        Imodule = S .* repmat(Ibranch(:,k).',p.Ns,1);
        Vsc(:,:,k+1) = Vsc(:,:,k) - dt*Imodule/p.Csc;
        SOC(k+1) = SOC(k)-dt*Ibat(k)/(3600*p.Qbat_Ah);
    end
end

%% Validation and results
fprintf('Maximum absolute KCL residual: %.3e A\n',max(abs(KCLerr)));
fprintf('Initial Vbus: %.5f V; final Vbus: %.5f V\n',Vbus(1),Vbus(end));
fprintf('Initial currents [battery, SC1, SC2]: %.4f, %.4f, %.4f A\n', ...
    Ibat(1),Ibranch(1,1),Ibranch(2,1));
fprintf('Final battery SOC: %.6f\n',SOC(end));
fprintf('Final total SC energy: %.2f J\n',Esc(end));
if any(violation)
    warning('Illustrative operating limits violated at %d time samples.',nnz(violation));
else
    fprintf('No illustrative operating-limit violations detected.\n');
end
assert(max(abs(KCLerr)) < 1e-8,'KCL validation failed');

%% Plots
figure('Name','HESS electrical dynamics');
tiledlayout(3,2,'TileSpacing','compact');
nexttile; plot(t,Iload,'LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('Load current [A]'); title('Load demand');

nexttile; plot(t,Vbus,'LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('Bus voltage [V]'); title('Common DC bus');

nexttile; plot(t,Ibat,'LineWidth',1.3); hold on;
plot(t,Ibranch(1,:),'LineWidth',1.3);
plot(t,Ibranch(2,:),'LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('Current [A]');

legend('Battery','SC branch 1','SC branch 2','Location','best');

title('Current sharing');
nexttile; plot(t,SOC*100,'LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('Battery SOC [%]'); title('Battery state of charge');

nexttile; plot(t,squeeze(Vsc(1,1,:)),'LineWidth',1.3); hold on;
plot(t,squeeze(Vsc(1,2,:)),'--','LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('Module voltage [V]');
legend('SC 1, branch 1','SC 1, branch 2','Location','best');

title('Representative SC module voltages');
nexttile; plot(t,Esc,'LineWidth',1.3); grid on;
xlabel('Time [s]'); ylabel('SC energy [J]'); title('Total SC stored energy');
