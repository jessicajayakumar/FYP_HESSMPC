%% Basic single-cell simulation: dual-polar Thevenin model (R0 + 2 RC branches)
% Same discrete-time equations as the paper's RBS cell model:
%   v1(k)  = v1(k-1)*(1 - dt/tau1) + Ieff(k)*(dt/tau1)*R1
%   v2(k)  = v2(k-1)*(1 - dt/tau2) + Ieff(k)*(dt/tau2)*R2
%   SoC(k) = SoC(k-1) - Ieff(k)*dt/Q*100
%   v(k)   = OCV(SoC(k)) - v1(k) - v2(k) - I(k)*(R0 + Rterm)
%   Ieff   = Gamma*I     (Gamma = 1 engaged, 0 bypassed)
%
% Parameters are PLACEHOLDER generic LFP-like values - swap in your own.
% Here they are kept constant (no SoC lookup) to keep the first look simple.

clear; clc; close all;

%% Parameters (placeholders)
dt    = 1;            % time step [s]
T     = 3000;         % simulation length [s]
Q     = 100*3600;     % capacity [As] (100 Ah)
R0    = 1.5e-3;       % series resistance [Ohm]
Rterm = 0.2e-3;       % terminal resistance [Ohm]
R1    = 0.8e-3;       % RC branch 1 resistance [Ohm]
tau1  = 20;           % RC branch 1 time constant [s]  (C1 = tau1/R1)
R2    = 0.7e-3;       % RC branch 2 resistance [Ohm]
tau2  = 160;          % RC branch 2 time constant [s]  (C2 = tau2/R2)
OCV   = @(soc) 3.25 + 0.0010*(soc-50) + 0.10*(soc>95).*(soc-95)/5 ...
    - 0.30*(soc<5).*(5-soc)/5;   % crude flat-ish LFP-like curve [V]

%% Inputs: string current I and engage/bypass signal Gamma
N = round(T/dt);
t = (0:N-1)'*dt;
I     = zeros(N,1);        % string current [A], discharge positive
Gamma = ones(N,1);         % 1 = engaged, 0 = bypassed

I(t>=100  & t<700)  = 50;   % 50 A discharge pulse
% 700-1300 s: rest
I(t>=1300 & t<1900) = 50;   % string current flows again...
Gamma(t>=1600 & t<1900) = 0;% ...but the cell is bypassed for the last 300 s of it

%% Simulation
soc = zeros(N,1); v1 = zeros(N,1); v2 = zeros(N,1); v = zeros(N,1);
soc_prev = 80;               % initial SoC [%]
v1_prev = 0; v2_prev = 0;    % RC voltages start relaxed

for k = 1:N
    Ieff = Gamma(k)*I(k);

    v1(k)  = v1_prev*(1 - dt/tau1) + Ieff*(dt/tau1)*R1;
    v2(k)  = v2_prev*(1 - dt/tau2) + Ieff*(dt/tau2)*R2;
    soc(k) = soc_prev - Ieff*dt/Q*100;
    v(k)   = OCV(soc(k)) - v1(k) - v2(k) - I(k)*(R0 + Rterm);

    v1_prev = v1(k); v2_prev = v2(k); soc_prev = soc(k);
end

v_contrib = Gamma.*v;        % what the cell adds to the string voltage

%% Plots
figure('Name','Single cell, 2RC Thevenin');
subplot(4,1,1);
plot(t, I, t, Gamma*10, '--'); ylabel('I [A], \Gamma\times10'); grid on;
legend('string current','\Gamma (x10)');
subplot(4,1,2);
plot(t, 1e3*v1, t, 1e3*v2); ylabel('RC voltages [mV]'); grid on;
legend('v_1 (fast, \tau_1)','v_2 (slow, \tau_2)');
subplot(4,1,3);
plot(t, v, t, v_contrib, '--'); ylabel('Voltage [V]'); grid on;
legend('cell voltage v','contribution \Gamma\cdot v');
subplot(4,1,4);
plot(t, soc); ylabel('SoC [%]'); xlabel('t [s]'); grid on;