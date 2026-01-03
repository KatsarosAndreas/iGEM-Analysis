clear; close all; clc;

% Make all plots wider (applies to every figure below)
set(groot,'DefaultFigureUnits','pixels',...
          'DefaultFigurePosition',[100 100 1200 500]);

%% ---------- Parameters (per minute) ----------
k1 = 10/60;        % 1/(nM*min) -> treated as 1/(nmol*min) in 1 L
k2 = 0.1/60;       % 1/min
k3 = 1000/60;      % 1/min
rI = 0.5;          % 1/min (initiator decay)

E0_base = 20;      % nmol active enzyme at t=0
TUC0    = 50;      % nmol (tracked only)

useMiRNAtoSetE = false;  % set true to link E0 to TUC via saturation
Emax   = 100;            % nmol
KD_TUC = 50;             % nmol

H0_list = [10 25 50 100 200 500 1000 2000];  % nmol (== nM in 1 L)
t_end   = 60;         % min
estimate_Km_from_sim = true;

%% ---------- Build SimBiology model ----------
m = sbiomodel('Aechmi_Cas13a_H0_fixed');

% Try to enable unit conversion across SimBiology versions
cs = getconfigset(m,'active');
try
    set(cs.CompileOptions,'UnitConversion',true);
    set(cs.CompileOptions,'DimensionalAnalysis',true);
catch
    try, cs.UnitConversion = 'on'; end %#ok<TRYNC>
    try, cs.DimensionalAnalysis = 'on'; end %#ok<TRYNC>
end

% 1-liter compartment (so 1 nM equals 1 nmol numerically)
comp = addcompartment(m,'cell','Capacity',1,'CapacityUnits','liter');
comp.ConstantCapacity = true;

% Species (AMOUNTS)
spE   = addspecies(comp,'E');    spE.InitialAmountUnits   = 'nanomole';
spH0  = addspecies(comp,'H0');   spH0.InitialAmountUnits  = 'nanomole';
spEH0 = addspecies(comp,'EH0');  spEH0.InitialAmountUnits = 'nanomole';
spI   = addspecies(comp,'I');    spI.InitialAmountUnits   = 'nanomole';
spTUC = addspecies(comp,'TUC');  spTUC.InitialAmountUnits = 'nanomole';

% Initial amounts (H0 and E updated inside sweeps)
spE.InitialAmount   = E0_base;
spH0.InitialAmount  = H0_list(1);
spEH0.InitialAmount = 0;
spI.InitialAmount   = 0;
spTUC.InitialAmount = TUC0;

% Parameters with units
p_k1 = addparameter(m,'k1',k1); p_k1.ValueUnits = '1/(nanomole*minute)';
p_k2 = addparameter(m,'k2',k2); p_k2.ValueUnits = '1/minute';
p_k3 = addparameter(m,'k3',k3); p_k3.ValueUnits = '1/minute';
p_rI = addparameter(m,'rI',rI); p_rI.ValueUnits = '1/minute';

% Reactions (amount-based Mass Action)
r1 = addreaction(m,'cell.E + cell.H0 -> cell.EH0');
kl1 = addkineticlaw(r1,'MassAction'); kl1.ParameterVariableNames = {'k1'};

r2 = addreaction(m,'cell.EH0 -> cell.E + cell.H0');
kl2 = addkineticlaw(r2,'MassAction'); kl2.ParameterVariableNames = {'k2'};

r3 = addreaction(m,'cell.EH0 -> cell.E + cell.I');
kl3 = addkineticlaw(r3,'MassAction'); kl3.ParameterVariableNames = {'k3'};

r4 = addreaction(m,'cell.I -> null');
kl4 = addkineticlaw(r4,'MassAction'); kl4.ParameterVariableNames = {'rI'};

% Solver
cs.StopTime   = t_end;
cs.TimeUnits  = 'minute';
cs.SolverType = 'ode15s';
set(cs.SolverOptions,'AbsoluteTolerance',1e-12,'RelativeTolerance',1e-9);

%% ================================================================
%% === SWEEP OVER [H0]0  (kept from your version) =================
numH = numel(H0_list);
T_all  = cell(numH,1);
I_all  = cell(numH,1);
v0_all = zeros(numH,1);

for i = 1:numH
    % E0 from TUC (optional) or fixed
    if useMiRNAtoSetE
        E0i = Emax * (TUC0 / (KD_TUC + TUC0));
    else
        E0i = E0_base;
    end
    spE.InitialAmount   = E0i;
    spH0.InitialAmount  = H0_list(i);
    spEH0.InitialAmount = 0;
    spI.InitialAmount   = 0;

    sd = sbiosimulate(m);
    T  = sd.Time;
    I  = sd.Data(:, strcmp(sd.DataNames,'I'));  % nmol (== nM in 1 L)

    T_all{i} = T;  I_all{i} = I;

    % Initial slope v0 from first 0.2 min
    early = T <= 0.2;
    if nnz(early) < 2, early = 1:min(3,numel(T)); end
    p = polyfit(T(early), I(early), 1);
    v0_all(i) = p(1);  % nmol/min (== nM/min in 1 L)
end

% --- Mass-balance sanity check
for i = 1:numH
    Imax = max(I_all{i});
    if Imax > H0_list(i) * (1 + 1e-6)
        warning('Imax (%.3f) exceeds H0_0 (%.3f) at case %d', Imax, H0_list(i), i);
    end
end

% --- Plot I(t) for H0 sweep
figure('Color','w','Name','Initiator production over time');
hold on; cmap = lines(numH);
for i = 1:numH
    plot(T_all{i}, I_all{i}, 'LineWidth', 1.8, 'Color', cmap(i,:));
end
xlabel('Time (min)'); ylabel('[I] (nM eq.)');
title('Initiator I produced by Cas13a hairpin cleavage (mass-conserving)');
legend(arrayfun(@(x) sprintf('[H0]_0 = %g nM',x), H0_list,'UniformOutput',false), ...
       'Location','northwestoutside'); grid on; hold off;

% --- v0 vs H0 + Michaelis–Menten overlay (kept)
E0_theory = useMiRNAtoSetE * (Emax*TUC0/(KD_TUC+TUC0)) + (~useMiRNAtoSetE)*E0_base;
Vmax      = k3 * E0_theory;            % nM/min
Km_theory = (k2 + k3)/k1;              % nM
Hfine = linspace(min(H0_list)*0.8, max(H0_list)*1.2, 300);
v_the = Vmax .* Hfine ./ (Km_theory + Hfine);

figure('Color','w','Name','Initial rate vs [H0]');
plot(H0_list, v0_all, 'ko','MarkerFaceColor','k','MarkerSize',6); hold on;
plot(Hfine, v_the, 'r-', 'LineWidth', 2);
xlabel('[H0]_0 (nM)'); ylabel('Initial rate v_0 (nM/min)');
title(sprintf('v_0 vs [H0]_0  (V_{max}=k_3[E]_0=%.2f,  K_m=(k_2+k_3)/k_1=%.2f nM)', ...
              Vmax, Km_theory));
legend('simulated v_0','MM (theory)','Location','northwest'); grid on;

% --- Optional: fit Km (kept)
if estimate_Km_from_sim
    Hcol = H0_list(:); vcol = v0_all(:);
    obj  = @(Km) sum( ( vcol - Vmax .* (Hcol ./ (Km + Hcol)) ).^2 );
    Km_fit = fminbnd(obj, 1e-6, 1e7, optimset('TolX',1e-8));
    v_fit  = Vmax .* Hfine ./ (Km_fit + Hfine);
    plot(Hfine, v_fit, 'b--', 'LineWidth', 1.8);
    legend('simulated v_0','MM (theory)','MM (Km fit)','Location','northwest');

    fprintf('\n--- Parameter summary (per minute; amounts model) ---\n');
    fprintf('k1 = %.6f 1/(nmol*min),  k2 = %.6f 1/min,  k3 = %.6f 1/min,  rI = %.3f 1/min\n',k1,k2,k3,rI);
    fprintf('E0 = %.2f nM eq. (1 L volume)\n',E0_theory);
    fprintf('Vmax = %.3f nM/min,  Km(theory) = %.3f nM,  Km(fit) = %.3f nM\n\n',Vmax,Km_theory,Km_fit);
end

%% ================================================================
%% === NEW: Simple "China-style" figures adapted to Aechmi ========
% To mimic their parameter-sensitivity plots but for initiator I.

% Cache base parameter values
k1_base = p_k1.Value; k2_base = p_k2.Value;
k3_base = p_k3.Value; rI_base = p_rI.Value;

% Common settings for these sweeps
H0_ref = 1000;      % nM hairpin (substrate)
E0_ref = E0_base;   % enzyme

% ---------- A) Different association rates k1 ----------
k1_mult = [0.2 0.5 1 2 5];   % relative to base
figure('Color','w','Name','I(t) with different k1');
hold on; cmap = lines(numel(k1_mult));
for i=1:numel(k1_mult)
    p_k1.Value = k1_base * k1_mult(i);
    spE.InitialAmount = E0_ref; spH0.InitialAmount = H0_ref;
    spEH0.InitialAmount = 0; spI.InitialAmount = 0;
    sd = sbiosimulate(m);
    T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
    plot(T, I, 'LineWidth',1.8, 'Color',cmap(i,:));
end
xlabel('Time (min)'); ylabel('[I] (nM eq.)');
title('Initiator production for different association rates k_1');
legend(arrayfun(@(x) sprintf('k_1 × %.1f',x), k1_mult,'UniformOutput',false), ...
       'Location','northeast'); grid on; hold off;
p_k1.Value = k1_base;

% ---------- B) Different cleavage rates k3 ----------
k3_vals_hr = [200 400 600 800 1000];   % hr^-1 like the paper
k3_vals = k3_vals_hr/60;               % 1/min
figure('Color','w','Name','I(t) with different k3');
hold on; cmap = lines(numel(k3_vals));
for i=1:numel(k3_vals)
    p_k3.Value = k3_vals(i);
    spE.InitialAmount = E0_ref; spH0.InitialAmount = H0_ref;
    spEH0.InitialAmount = 0; spI.InitialAmount = 0;
    sd = sbiosimulate(m);
    T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
    plot(T, I, 'LineWidth',1.8, 'Color',cmap(i,:));
end
xlabel('Time (min)'); ylabel('[I] (nM eq.)');
title('Initiator production for different cleavage rates k_3');
legend(arrayfun(@(x) sprintf('k_3=%g hr^{-1}',x), k3_vals_hr,'UniformOutput',false), ...
       'Location','northeast'); grid on; hold off;
p_k3.Value = k3_base;

% ---------- C) Different initiator decay rates rI ----------
rI_vals = [0 0.1 0.3 0.5 0.8 1.0];   % 1/min
figure('Color','w','Name','I(t) with different rI');
hold on; cmap = lines(numel(rI_vals));
for i=1:numel(rI_vals)
    p_rI.Value = rI_vals(i);
    spE.InitialAmount = E0_ref; spH0.InitialAmount = H0_ref;
    spEH0.InitialAmount = 0; spI.InitialAmount = 0;
    sd = sbiosimulate(m);
    T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
    plot(T, I, 'LineWidth',1.8, 'Color',cmap(i,:));
end
xlabel('Time (min)'); ylabel('[I] (nM eq.)');
title('Initiator production for different decay rates r_I');
legend(arrayfun(@(x) sprintf('r_I = %.1f min^{-1}',x), rI_vals,'UniformOutput',false), ...
       'Location','northeast'); grid on; hold off;
p_rI.Value = rI_base;

% ---------- D) Experimental-style plots (optional) ----------
% 1) "Different reporter concentrations" -> here: different H0, no decay
H0_list_exp = [0 100 125 250 500]; % nM
p_rI.Value  = 0;                   % no decay => plateaus
t_end_save = cs.StopTime; cs.StopTime = 30;  % 30 min window like their figure
figure('Color','w','Name','Exp-style: different H0 (no decay)');
hold on; cmap = lines(numel(H0_list_exp));
for i=1:numel(H0_list_exp)
    spE.InitialAmount = E0_base; spH0.InitialAmount = H0_list_exp(i);
    spEH0.InitialAmount = 0; spI.InitialAmount = 0;
    sd = sbiosimulate(m);
    T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
    plot(T, I, 'LineWidth',1.8, 'Color',cmap(i,:));
end
xlabel('Time (min)'); ylabel('[I] (nM eq.)');
title('Initiator vs time at different H0 (r_I=0)');
legend(arrayfun(@(x) sprintf('H0=%g nM',x), H0_list_exp,'UniformOutput',false), ...
       'Location','southeast'); grid on; hold off;

% 2) "Different miRNA concentrations" -> vary TUC, map to E0 via saturation
useDoseRespMiRNA = true;
if useDoseRespMiRNA
    TUC_grid = 0:25:200;                % nM
    E_from_TUC = Emax .* (TUC_grid ./ (KD_TUC + TUC_grid));  % nM
    cs.StopTime = 20;  % fixed readout time
    spH0.InitialAmount = 100;   % a fixed hairpin level (like reporter=100 nM)

    I_end = zeros(size(TUC_grid));
    for i=1:numel(TUC_grid)
        spE.InitialAmount = E_from_TUC(i);
        spEH0.InitialAmount = 0; spI.InitialAmount = 0;
        sd = sbiosimulate(m);
        T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
        I_end(i) = I(end);   % "final intensity" proxy
    end
    figure('Color','w','Name','Exp-style: dose response vs miRNA (via E0)');
    plot(TUC_grid, I_end, 'r.-','LineWidth',2,'MarkerSize',18);
    xlabel('miRNA (TUC) (nM)'); ylabel('Final initiator [I] at 20 min (nM eq.)');
    title('Dose response vs miRNA via E_0 = E_{max}\cdot TUC/(K_D + TUC)');
    grid on;
end

% Restore base settings
p_rI.Value = rI_base; cs.StopTime = t_end;
p_k1.Value = k1_base; p_k2.Value = k2_base; p_k3.Value = k3_base;

% ---------------- END OF SCRIPT ----------------
% === v0 vs E0 (linearity) ===
E0_grid  = [5 10 20 50 100];   % nM
H0_fixed = 1000;               % nM   <-- to get slope ~15.15
stop_bak = cs.StopTime; cs.StopTime = 1.0;

v0_E = zeros(size(E0_grid));
Km_now   = (p_k2.Value + p_k3.Value)/p_k1.Value;                 % current Km
slope_th = p_k3.Value * H0_fixed / (Km_now + H0_fixed);
E_line   = linspace(min(E0_grid), max(E0_grid)*1.2, 200);
v_line   = slope_th * E_line;

for j = 1:numel(E0_grid)
    % quasi–steady state initialization for fast binding
    EH0_qss = (E0_grid(j) * H0_fixed) / (Km_now + H0_fixed);
    spEH0.InitialAmount = EH0_qss;
    spE.InitialAmount   = E0_grid(j) - EH0_qss;
    spH0.InitialAmount  = H0_fixed  - EH0_qss;
    spI.InitialAmount   = 0;

    sd = sbiosimulate(m);
    T = sd.Time; I = sd.Data(:, strcmp(sd.DataNames,'I'));
    early = T <= 0.2; if nnz(early) < 2, early = 1:min(3,numel(T)); end
    pfit = polyfit(T(early), I(early), 1);
    v0_E(j) = pfit(1);
end

figure('Color','w','Name','v0 vs E0');
plot(E0_grid, v0_E, 'ko','MarkerFaceColor','k','MarkerSize',7); hold on;
plot(E_line, v_line, 'r-','LineWidth',2);
xlabel('E_0 (nM)'); ylabel('Initial rate v_0 (nM/min)');
title(sprintf('v_0 vs E_0  (theory slope =  k_3·H_0/(K_m+H_0) = %.2f)', slope_th));
legend('simulated v_0','theory (linear)','Location','northwest'); grid on; hold off;

cs.StopTime = stop_bak;