%% STEP_CROSSED.m - crossed design: optimizer seeds x driver draws
% Each cell (s,d) is a full optimization with seed s and drivers fixed at draw d.
% The draws are the first nD of the 500 draws of Stage C.
clear; clc;

nS = 5;  nD = 20;
seedsX  = 1:nS;
drawIdx = 1:nD;

rng(1);
% Same draws as Stage C
Th_all = sample_theta(500);
Th     = Th_all(drawIdx);

% Same problem as Stage A, including the budget
ub    = ones(1,10);
x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];
lb    = x_cur;
ub(1) = x_cur(1);   % recharge coefficient fixed
frac  = 1; if exist('budget_cfg.mat','file')==2, load('budget_cfg.mat','frac'); end
B     = frac * sum(ub - x_cur);
Alin  = ones(1,10);  blin = sum(x_cur) + B;

pesiNorm = false;
if exist('budget_cfg.mat','file')==2, S_ = load('budget_cfg.mat'); if isfield(S_,'pesiNorm'), pesiNorm = S_.pesiNorm; end, end
if pesiNorm
    rg_ = ub - lb;  Alin = zeros(1,10);  Alin(rg_>0) = 1 ./ rg_(rg_>0);   % normalized weights: a fully implemented lever costs 1
    B   = frac * sum(rg_ > 0);  blin = Alin*x_cur' + B;
end

% Genetic algorithm settings
popSize = 500;  nGen = 400;
opts_ga = optimoptions('gamultiobj', ...
    'PopulationSize', popSize, 'MaxGenerations', nGen, 'FunctionTolerance', 1e-6, ...
    'CrossoverFraction', 0.9, 'MutationFcn', @mutationadaptfeasible, ...
    'UseVectorized', false, 'UseParallel', true, 'Display', 'off');

F_cross = cell(nS,nD);  X_cross = cell(nS,nD);  gens = nan(nS,nD);
t0 = tic;
for d = 1:nD
    fun = @(x) obj_fun3(x, Th(d));
    for s = 1:nS
        rng(seedsX(s));   % same initial population in every draw
        P0 = pop_iniziale(popSize, lb, ub, B, Alin);
        [X,F,~,output] = gamultiobj(fun, 10, Alin, blin, [],[], lb, ub, [], ...
                                    optimoptions(opts_ga, 'InitialPopulationMatrix', P0));
        isND = pf_min(F);
        F_cross{s,d} = F(isND,:);  X_cross{s,d} = X(isND,:);
        gens(s,d) = output.generations;
    end
    fprintf('  draw %2d/%d completed (%.1f min)\n', d, nD, toc(t0)/60);
end

save('STEP_CROSSED_outputs.mat','F_cross','X_cross','seedsX','drawIdx','gens','frac','B');
fprintf('Saved: STEP_CROSSED_outputs.mat\n');

% Feasible initial population: lb <= x <= ub and w*(x - lb) <= B
function P0 = pop_iniziale(n, lb, ub, B, w)
    D = rand(n, numel(lb)) .* (ub - lb);
    s = D * w(:);  over = s > B;
    D(over,:) = D(over,:) .* (B * rand(sum(over),1) ./ s(over));
    P0 = lb + D;
end
function mask = pf_min(F)
    % logical mask of the nondominated rows (minimization)
    n=size(F,1); mask=true(n,1);
    for i=1:n
        if ~mask(i), continue; end
        Fi=F(i,:);
        for j=1:n
            if j==i || ~mask(j), continue; end
            Fj=F(j,:);
            if all(Fj<=Fi) && any(Fj<Fi), mask(i)=false; break; end
        end
    end
end
