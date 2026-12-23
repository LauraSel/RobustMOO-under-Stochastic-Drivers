%% VALIDAZIONE_SFM.m - validation of the stock-and-flow model (Section 3.1)
%  (1) Groundwater budget under current management (Table 1)
%  (2) Prior-predictive checks and activation of the storage threshold
%  (3) Extreme-condition tests
% Run from the main folder. Requires budget_025, budget_050 and budget_100.
% x(i) in the code is lever x_{i-1} of the paper; printed labels follow the paper.
clearvars; clc;
diary('VALIDAZIONE_SFM_log.txt');
if isempty(gcp('nocreate')), parpool('Processes',8); end

th0   = default_theta();
x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];   % current management
x_one = [0.87 ones(1,9)];   % all levers at their upper bound
A     = 75;   % area of the Delta sub-system (km2)
J     = 500;
rng(1); Thetas = sample_theta(J);   % same draws as Stage C
budgets = {'budget_025','budget_050','budget_100'};
tol = 1e-9;

% The budget copy in gw_fluxes must match obj_fun3
[~, G0] = obj_fun3(x_cur, th0);
[S0, ~] = gw_fluxes(x_cur, th0);
assert(max(abs(G0 - S0)) < 1e-9, 'gw_fluxes differs from obj_fun3');

%% 1) Groundwater budget under current management (mm/year)
nomi = {'Recharge','Drinking water','Irrigation','Industry','Capillary rise','Outflow (above k1)'};
mmy  = @(FL) 12*mean(FL,1)/A*1000;   % Mm3/month -> mm/year
[~, FLn] = gw_fluxes(x_cur, th0);
FLd = zeros(J,6,2);
parfor j = 1:J
    [~, F_] = gw_fluxes(x_cur, Thetas(j));
    FLd(j,:,:) = cat(3, mmy(F_), mmy(F_(61:360,:)));
end
fprintf('\n===== (1) GROUNDWATER BUDGET, current management (mm/year, area %g km2) =====\n', A);
fprintf('%-24s %12s %12s %24s\n','Flux','base 1-30','base 6-30','draws 6-30: med (p5-p95)');
for c = 1:6
    q = prctile(FLd(:,c,2),[50 5 95]);
    fprintf('%-24s %12.1f %12.1f %10.1f (%.1f-%.1f)\n', nomi{c}, mmy(FLn(:,c)), ...
        mmy(FLn(61:360,c)), q);
end
fprintf('Total withdrawals + capillary rise: baseline %.1f mm/year (years 6-30)\n', ...
        sum(mmy(FLn(61:360,2:5))));
Airr = sum(th0.k29(th0.k19 > 0))/100;   % km2, crops with capillary rise
fprintf('Capillary rise over the area of the crops involved (%.1f km2): %.0f mm/year (baseline, years 6-30)\n', ...
        Airr, 12*mean(FLn(61:360,5))/Airr*1000);
fprintf('Net storage change: %.2f Mm3 over 30 years (baseline)\n', S0(end) - th0.k0);

%% 2) Prior-predictive checks
pol = struct('nome',{},'X',{});
pol(1).nome = 'Current management';      pol(1).X = x_cur;
pol(2).nome = 'All levers at 1';     pol(2).X = x_one;
for b = 1:numel(budgets)
    SB = load(fullfile(budgets{b},'STEP_B_outputs.mat'),'X_S');
    pol(end+1).nome = ['Candidate set, ' budgets{b}]; pol(end).X = SB.X_S;
end

fprintf('\n===== (2) PRIOR-PREDICTIVE CHECKS (%d draws) =====\n', J);
R = struct();
for p = 1:numel(pol)
    X = pol(p).X;  n = size(X,1);
    neg = false(n,J); minG = zeros(n,J); thrA = zeros(n,J); thrB = zeros(n,J);
    sq = zeros(n,J);  aas = zeros(n,J);  g7 = zeros(n,J);  gb7 = zeros(n,J);
    Xb = X; Xb(:,7) = min(1, X(:,7) + 0.1);   % irrigation efficiency increased by 0.1
    parfor j = 1:J
        th = Thetas(j);
        c = zeros(n,8);
        for i = 1:n
            [F, G] = obj_fun3(X(i,:), th);
            Fb     = obj_fun3(Xb(i,:), th);
            c(i,:) = [any(G < 0), min(G), ...
                      mean(G >= th.k1 - tol), ...
                      mean(G(61:360) >= th.k1 - tol), ...
                      -F(2), -F(3), -F(1), -Fb(1)];
        end
        neg(:,j) = c(:,1) > 0;  minG(:,j) = c(:,2);  thrA(:,j) = c(:,3);  thrB(:,j) = c(:,4);
        sq(:,j)  = c(:,5);      aas(:,j)  = c(:,6);  g7(:,j)   = c(:,7);  gb7(:,j)  = c(:,8);
    end
    bump = X(:,7) < 1;   % only where it can increase
    v7   = (gb7 < g7 - tol) & bump;
    fprintf('\n-- %s (%d policies)\n', pol(p).nome, n);
    fprintf('  negative storage: %.2f%% of policy-draw pairs; policies with at least one negative draw: %d; minimum storage %.2f Mm3\n', ...
            100*mean(neg(:)), sum(any(neg,2)), min(minG(:)));
    fprintf('  threshold k1 active: %.1f%% of months (years 1-30), %.1f%% (years 6-30)  [median over policies]\n', ...
            100*median(mean(thrA,2)), 100*median(mean(thrB,2)));
    fprintf('  SQ: min %.3f, max %.3f, non-finite %d | AAS: min %.3f, max %.3f, non-finite %d\n', ...
            min(sq(:)), max(sq(:)), sum(~isfinite(sq(:))), min(aas(:)), max(aas(:)), sum(~isfinite(aas(:))));
    fprintf('  x6 + 0.1 does not worsen GWA: violations %d of %d pairs (%.2f%%)\n', ...
            sum(v7(:)), sum(bump)*J, 100*sum(v7(:))/max(1,sum(bump)*J));
    R(p).nome = pol(p).nome; R(p).neg = neg; R(p).minG = minG; R(p).thrA = thrA; R(p).thrB = thrB;
    R(p).sq = sq; R(p).aas = aas; R(p).viol_x7 = v7;
end

%% 3) Extreme-condition tests: one lever at a time from its current level to 1
tests = {7,1,'(a) x6 -> GWA'; 4,2,'(b) x3 -> SQ'; 8,2,'(b) x7 -> SQ'; 6,3,'(c) x5 -> AAS'};
nv = 11;
fprintf('\n===== (3) EXTREME-CONDITION TESTS (from current management) =====\n');
for k = 1:size(tests,1)
    i = tests{k,1}; o = tests{k,2};
    v = linspace(x_cur(i), 1, nv);
    viol = false(J,1);
    parfor j = 1:J
        f = zeros(1,nv);
        for m = 1:nv
            xx = x_cur; xx(i) = v(m);
            F = obj_fun3(xx, Thetas(j)); f(m) = -F(o);
        end
        viol(j) = any(diff(f) < -tol*max(1,max(abs(f))));
    end
    f0 = zeros(1,nv);
    for m = 1:nv, xx = x_cur; xx(i) = v(m); F = obj_fun3(xx, th0); f0(m) = -F(o); end
    fprintf('  %-16s baseline: %s (from %.4f to %.4f) | draws with violations: %d of %d\n', tests{k,3}, ...
            ifelse(any(diff(f0) < -tol*max(1,max(abs(f0)))),'VIOLATED','ok'), f0(1), f0(end), sum(viol), J);
end

save('VALIDAZIONE_SFM.mat','R','FLn','FLd','nomi','A','x_cur','x_one');
fprintf('\nSaved: VALIDAZIONE_SFM.mat\n');
diary off;

% Groundwater budget of obj_fun3 with separate fluxes (Mm3/month):
% [recharge, drinking water, irrigation, industry, capillary rise, outflow]
function [S, FL] = gw_fluxes(x, theta)

aa = theta.k29;
scal_irr_wu = (theta.k9*(1-0.15*x(5)-0.05*theta.k15-0.15*x(6))*(2-x(7))*theta.k6);
irr_wu = scal_irr_wu*aa.*(1-x(3)*theta.k11-x(4)*theta.k12).*theta.k13.*(1-theta.k14);
capil  = theta.k19 .* theta.k13 .* aa;
k7m = theta.k7_month;  k10m = theta.k10_month;
if size(k7m,1)  == 1, k7m  = repmat(k7m, 30, 1);  end
if size(k10m,1) == 1, k10m = repmat(k10m, 30, 1); end
GWa = theta.k0;  S = zeros(1,360);  FL = zeros(360,6);
for t = 1:360
    mese = mod(t-1,12) + 1;  anno = floor((t-1)/12) + 1;
    k7 = k7m(anno,mese);  k10 = k10m(anno,mese);
    ir  = x(1)*theta.k2*(1 + theta.C*theta.k3*t/12);
    pot = ((1+theta.kL*(1-x(2)))*theta.k4*theta.k5*theta.k6*k7)*(1-theta.k8);
    irr = k10*sum(irr_wu)*(1-theta.k16);
    ind = theta.k17*(1-theta.k18);
    cap = theta.k6*k10*sum(capil);
    GWa = GWa + ir - pot - irr - ind - cap;
    out = max(GWa - theta.k1, 0);
    GWa = GWa - out;
    S(t) = GWa;
    FL(t,:) = [ir pot irr ind cap out];
end
end

function o = ifelse(c,a,b), if c, o = a; else, o = b; end, end
