function CONVERGENCE_CHECK(nGen, step, seeds)
% Convergence of Stage A at the tightest budget (Table S4).
% Repeats the Stage A runs for beta = 0.25, storing the front every "step" generations.
%   CONVERGENCE_CHECK(400, 50)     Table S4
%   CONVERGENCE_CHECK(800, 100)    extension to 800 generations
% Requires budget_025/STEP_A_outputs.mat and budget_025/HV_common.mat.

if nargin < 1, nGen = 400; end
if nargin < 2, step = 50; end
if nargin < 3, seeds = 1:10; end
global CONV_GEN CONV_F
root = fileparts(mfilename('fullpath'));  addpath(root);
old  = cd(fullfile(root,'budget_025'));
chk  = step:step:nGen;

load('budget_cfg.mat','frac');
H = load('HV_common.mat','ref','ideal','box');
A = load('STEP_A_outputs.mat','F_runs');

theta0  = default_theta();
fun_nom = @(x) obj_fun3(x, theta0);
ub = ones(1,10); x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2]; lb = x_cur; ub(1) = x_cur(1);
B  = frac*sum(ub - x_cur); Alin = ones(1,10); blin = sum(x_cur) + B;
fprintf('[CONV] frac = %.2f, B = %.3f, %d generations\n', frac, B, nGen);

popSize = 500;
opts_ga = optimoptions('gamultiobj', 'PopulationSize',popSize, 'MaxGenerations',nGen, ...
    'FunctionTolerance',1e-6, 'CrossoverFraction',0.9, 'MutationFcn',@mutationadaptfeasible, ...
    'UseVectorized',false, 'UseParallel',true, 'Display','off', 'OutputFcn',@store_front);

nS = numel(seeds); nC = numel(chk);
F_chk = cell(nS,nC); gens = zeros(nS,1);
for i = 1:nS
    rng(seeds(i));   % same initial population as Stage A
    CONV_GEN = chk; CONV_F = cell(1,nC);
    P0 = pop_iniziale(popSize, lb, ub, B);
    t0 = tic;
    [~,F,exitflag,output] = gamultiobj(fun_nom,10,Alin,blin,[],[],lb,ub,[], ...
        optimoptions(opts_ga,'InitialPopulationMatrix',P0));
    gens(i) = output.generations;
    Fnd = F(pf_min(F),:);
    for c = 1:nC, if isempty(CONV_F{c}), CONV_F{c} = Fnd; end, end   % if the run stops early
    F_chk(i,:) = CONV_F;
    fprintf('  seed %2d/%d: %d generations, exitflag %d (%.1f min)\n', i, nS, gens(i), exitflag, toc(t0)/60);
end

% Hypervolume normalized with the common reference point
hvn = @(F) hv3d_min(F, H.ref) / H.box;
HVc = cellfun(hvn, F_chk);
HVu = zeros(1,nC);
for c = 1:nC
    U = vertcat(F_chk{:,c}); HVu(c) = hvn(U(pf_min(U),:));
end
HVA = cellfun(hvn, A.F_runs);

fprintf('\nNormalized HV by generation\n');
fprintf(' gen    mean       sd     CV%%   union of runs\n');
for c = 1:nC
    fprintf('%4d   %.4f   %.4f   %5.1f      %.4f\n', chk(c), mean(HVc(:,c)), std(HVc(:,c)), ...
        100*std(HVc(:,c))/mean(HVc(:,c)), HVu(c));
end
fprintf('Stage A (400 generations): mean %.4f, sd %.4f\n', mean(HVA), std(HVA));
c400 = find(chk==400);
if ~isempty(c400)
    same = cellfun(@(a,b) isequal(size(a),size(b)) && max(abs(sortrows(a)-sortrows(b)),[],'all')<1e-9, F_chk(:,c400), A.F_runs(seeds(:)));
    fprintf('Fronts at 400 generations identical to Stage A: %d of %d\n', sum(same), nS);
end
save(sprintf('CONV_CHECK_%d.mat',nGen),'chk','F_chk','HVc','HVu','HVA','gens','frac');

figure('Color','w'); hold on; grid on; box on;
errorbar(chk, mean(HVc,1), std(HVc,0,1), '-o', 'LineWidth',1.2);
plot(chk, HVu, 'k-s', 'LineWidth',1.2);
xlabel('Generation'); ylabel('Normalized HV');
legend({'single run (mean \pm sd)','union of 10 seeds'}, 'Location','southeast');
exportgraphics(gca, sprintf('CONV_CHECK_%d.png',nGen), 'Resolution',300);
cd(old);
end

function [state,options,optchanged] = store_front(options,state,flag)
    global CONV_GEN CONV_F
    optchanged = false;
    c = find(CONV_GEN == state.Generation, 1);
    if ~isempty(c)
        % nondominated front of the current population
        S = state.Score(state.Rank==1,:);
        CONV_F{c} = S(pf_min(S),:);
    end
end

function m = pf_min(F)
    n = size(F,1); m = true(n,1);
    for i = 1:n
        if ~m(i), continue; end
        dom = all(F <= F(i,:), 2) & any(F < F(i,:), 2); dom(i) = false;
        if any(dom), m(i) = false; end
    end
end

% Feasible initial population
function P0 = pop_iniziale(n, lb, ub, B)
    D = rand(n, numel(lb)) .* (ub - lb);  s = sum(D,2);  over = s > B;
    D(over,:) = D(over,:) .* (B*rand(sum(over),1) ./ s(over));
    P0 = lb + D;
end
