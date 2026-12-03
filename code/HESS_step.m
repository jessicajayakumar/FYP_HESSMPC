
function [x_next,y] = HESS_step(x,u,Iload,p,dt)

%% 1. Extract system dimensions

Ns = p.Ns;
Np = p.Np;
Nsc = Ns*Np;

%% 2. Extract current system states

Vsc = reshape(x(1:Nsc),Ns,Np);
SOC = x(end);

%% 3. Extract switching configuration

S = reshape(u,Ns,Np);

%% 4. Calculate equivalent branch properties

Vbranch = sum(S .* Vsc,1).';

Rbranch = sum( ...
    S .* (p.Resr+p.Rsw_series) + ...
    (1-S).*p.Rsw_bypass,1).';

%% 5. Calculate common DC bus voltage

Gbat = 1/p.Rbat;
Gsc = 1./Rbranch;

Vbus = (p.Vbat_oc*Gbat + ...
    sum(Vbranch.*Gsc) - Iload) ...
    /(Gbat+sum(Gsc));

%% 6. Calculate current distribution

Ibat = (p.Vbat_oc-Vbus)/p.Rbat;

Ibranch = (Vbranch-Vbus)./Rbranch;

%% 7. Calculate individual module currents

Imodule = S .* repmat(Ibranch.',Ns,1);

%% 8. Update the system states

Vsc_next = Vsc - dt*Imodule/p.Csc;

SOC_next = SOC - ...
    dt*Ibat/(3600*p.Qbat_Ah);

%% 9. Construct next state vector

x_next = [Vsc_next(:);
    SOC_next];

%% 10. Calculate system outputs

Esc = 0.5*p.Csc*sum(Vsc(:).^2);

Ploss = Ibat^2*p.Rbat + ...
    sum(Ibranch.^2.*Rbranch);

y.Vbus = Vbus;
y.Ibat = Ibat;
y.Ibranch = Ibranch;
y.Vbranch = Vbranch;
y.Rbranch = Rbranch;
y.Esc = Esc;
y.Ploss = Ploss;
y.Pload = Vbus*Iload;

y.KCLerr = Iload-Ibat-sum(Ibranch);

end
