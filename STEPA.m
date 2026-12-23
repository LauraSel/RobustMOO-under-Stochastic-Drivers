%% STEP A - nominal multi-objective optimization (minimization)
% Ten gamultiobj runs with different seeds under baseline drivers and a budget constraint.
% Output: STEP_A_outputs.mat
clearvars; clc;

theta0  = default_theta();
fun_nom = @(x) obj_fun3(x, theta0);

%% 1) Budget constraint: sum(x - x_cur) <= B
ub = ones(1,10);

x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];   % current management: x(1) = k17, x(2:10) = levers x1..x9
lb    = x_cur;   % existing measures are not reduced
ub(1) = x_cur(1);   % recharge coefficient fixed
frac  = 1;   % budget level beta
if exist('budget_cfg.mat','file')==2, load('budget_cfg.mat','frac'); end
B     = frac * sum(ub - x_cur);   % maximum additional effort
Alin  = ones(1,10);  blin = sum(x_cur) + B;
pesiNorm = false;
if exist('budget_cfg.mat','file')==2, S_ = load('budget_cfg.mat'); if isfield(S_,'pesiNorm'), pesiNorm = S_.pesiNorm; end, end
if pesiNorm
    rg_ = ub - lb;  Alin = zeros(1,10);  Alin(rg_>0) = 1 ./ rg_(rg_>0);   % a fully implemented lever costs 1
    B   = frac * sum(rg_ > 0);  blin = Alin*x_cur' + B;
    fprintf('[STEP A] normalized weights -> weighted effort <= %.3f\n', B);
end
fprintf('[STEP A] frac = %.2f -> additional effort <= %.3f\n', frac, B);

%% 2) Genetic algorithm settings
popSize = 500;
nGen    = 400;
opts_ga = optimoptions('gamultiobj', ...
    'PopulationSize',        popSize, ...
    'MaxGenerations',        nGen, ...
    'FunctionTolerance',     1e-6, ...
    'CrossoverFraction',     0.9, ...
    'MutationFcn',           @mutationadaptfeasible, ...
    'UseVectorized',         false, ...
    'UseParallel',           true, ...
    'Display',               'off');

%% 3) Optimization runs
seeds  = 1:10;
X_runs = cell(numel(seeds),1);
F_runs = cell(numel(seeds),1);

Pop_runs    = cell(numel(seeds),1);
Scores_runs = cell(numel(seeds),1);

pf = @(F) is_non_dominated_min(F);

for i = 1:numel(seeds)
    rng(seeds(i));

    fprintf('  seed %2d/%d started at %s\n', i, numel(seeds), datestr(now,'HH:MM:SS'));
    P0 = pop_iniziale(popSize, lb, ub, B, Alin);
    opts_i = optimoptions(opts_ga, 'InitialPopulationMatrix', P0);
    [X,F,exitflag,output,Pop,Scores] = gamultiobj(fun_nom, 10, Alin, blin, [],[], lb, ub, [], opts_i);
    fprintf('  seed %2d/%d: %d generations, exitflag %d, at %s\n', i, numel(seeds), ...
            output.generations, exitflag, datestr(now,'HH:MM:SS'));

    Pop_runs{i}    = Pop;
    Scores_runs{i} = Scores;

    isND      = pf(F);
    X_runs{i} = X(isND,:);
    F_runs{i} = F(isND,:);
end

nd_sizes = cellfun(@(A) size(A,1), F_runs);
fprintf('[STEP A] Per-seed ND size (mean ± sd): %.1f ± %.1f\n', mean(nd_sizes), std(nd_sizes));

%% 4) Reference point (10% margin)
allF       = vertcat(F_runs{:});

ref_global = max(allF,[],1) + 0.10*(max(allF,[],1) - min(allF,[],1));

if any((ref_global - allF) <= 0, 'all')
    warning('HV reference too tight, margin increased to 20%%.');
    ref_global = max(allF,[],1) + 0.20*(max(allF,[],1) - min(allF,[],1));
end

%% 5) Candidate set: union, removal of duplicates, nondominated filter
XS = vertcat(X_runs{:});
FS = vertcat(F_runs{:});

tol = 1e-6;
[FS, ia] = dedup_rows(FS, tol);
XS       = XS(ia,:);

isNDc = pf(FS);
FS    = FS(isNDc,:);
XS    = XS(isNDc,:);

fprintf('Candidate set size (after dedup & ND): %d\n', size(FS,1));

%% 6) Hypervolume and spread of each run
haveHV = exist('hv3d_min','file')==2;
HV   = nan(numel(seeds),1);
spr  = nan(numel(seeds),1);

for i = 1:numel(seeds)
    Fi = F_runs{i};

    if haveHV
        HV(i) = hv3d_min(Fi, ref_global);
    end

    fmin = min(Fi,[],1); fmax = max(Fi,[],1);
    Fn   = (Fi - fmin) ./ max(fmax - fmin, 1e-12);
    D    = pdist2(Fn, Fn);
    D(1:size(D,1)+1:end) = inf;
    dmin = min(D,[],2);
    spr(i) = std(dmin);   % sd of nearest-neighbour distances (normalized objectives)
end

if haveHV
    fprintf('HV across seeds (mean ± sd)   = %.6f ± %.6f\n', mean(HV), std(HV));
end
fprintf('Spread across seeds (mean ± sd)= %.6f ± %.6f\n', mean(spr), std(spr));

save STEP_A_outputs.mat X_runs F_runs XS FS ref_global lb ub theta0 seeds HV spr Pop_runs Scores_runs x_cur frac B Alin blin

% Nondominated rows (minimization)
function isND = is_non_dominated_min(F)
    n = size(F,1); isND = true(n,1);
    for i = 1:n
        if ~isND(i), continue; end
        dom = all(bsxfun(@le, F, F(i,:)), 2) & any(bsxfun(@lt, F, F(i,:)), 2);
        dom(i) = false;
        if any(dom), isND(i) = false; end
    end
end

% Removes rows equal within the tolerance
function [A, ia] = dedup_rows(A, tol)
    if nargin<2, tol=0; end
    [n, ~] = size(A); keep = true(n,1); ia = zeros(0,1);
    for i = 1:n
        if ~keep(i), continue; end
        ia(end+1,1) = i;
        d = max(abs(A - A(i,:)), [], 2);
        dup = d <= tol; dup(1:i) = false; keep(dup) = false;
    end
    A = A(ia,:);
end

% Feasible initial population: lb <= x <= ub and w*(x - lb) <= B
function P0 = pop_iniziale(n, lb, ub, B, w)

    D = rand(n, numel(lb)) .* (ub - lb);
    s = D * w(:);
    over = s > B;
    D(over,:) = D(over,:) .* (B * rand(sum(over),1) ./ s(over));
    P0 = lb + D;
end
