%% STEP C - prior-predictive robustness analysis
% Evaluates the candidate set on 500 driver draws and ranks the solutions by PND, regret and CVaR.
% Input: STEP_B_outputs.mat, REF_global.mat. Output: STEP_C_outputs_fix.mat, STEP_C_summary_fix.csv
clear; clc;

SB = load('STEP_B_outputs.mat','X_S','F_S');
XS = SB.X_S;
FS = SB.F_S;

RR = load('REF_global.mat','ref_global');
ref_global = RR.ref_global;
fprintf('[STEP C] Candidate set size: %d\n', size(FS,1));
fprintf('STEP C: using fixed REF = [%.6g %.6g %.6g]\n', ref_global);

if any((ref_global - FS) <= 0, 'all')
    warning('Some points reach or exceed the reference point.');
end

Ntheta   = 500;   % driver draws
alphaCVaR= [0.90 0.95];
rng(1);

assert(exist('sample_theta','file')==2, 'Missing sample_theta.m');
assert(exist('obj_fun3','file')==2, 'Missing obj_fun3.m');
assert(exist('hv3d_min','file')==2, 'Missing hv3d_min.m');

nSol = size(XS,1);
nObj = size(FS,2);
Frob = nan(nSol, nObj, Ntheta);

Thetas = sample_theta(Ntheta);

parfor j = 1:Ntheta
    th = Thetas(j);
    Fj = nan(nSol, nObj);
    for i = 1:nSol
        Fj(i,:) = obj_fun3(XS(i,:), th);
    end
    Frob(:,:,j) = Fj;
end
fprintf('Evaluations completed: %d sol x %d obj x %d draws\n', nSol, nObj, Ntheta);

% 1) Probability of non-dominance (PND)
P_nondom = zeros(nSol,1);
for j = 1:Ntheta
    Fj = Frob(:,:,j);
    maskND = pf_min(Fj);
    P_nondom = P_nondom + double(maskND);
end
P_nondom = P_nondom / Ntheta;

% 2) Regret: distance from the best equal-weight compromise in each draw
regret = zeros(nSol,1);
for j = 1:Ntheta
    Fj = Frob(:,:,j);
    fmin = min(Fj,[],1); fmax = max(Fj,[],1);
    Fn = (Fj - fmin) ./ max(fmax - fmin, 1e-12);
    s = mean(Fn,2);
    rj = s - min(s);
    regret = regret + rj;
end
regret = regret / Ntheta;

% 3) CVaR: mean of the worst (1-alpha) outcomes
CVaR = struct();
for a = 1:numel(alphaCVaR)
    alpha = alphaCVaR(a);
    cvarMat = nan(nSol, nObj);
    for m = 1:nObj
        Y = squeeze(Frob(:,m,:));
        q = quantile(Y, alpha, 2);
        for i = 1:nSol
            tail = Y(i, Y(i,:) >= q(i));
            cvarMat(i,m) = mean(tail);
        end
    end
    CVaR.(sprintf('a%02d',round(alpha*100))) = cvarMat;
end

% 4) Expected hypervolume
HV_draw = zeros(Ntheta,1);
nOut = zeros(Ntheta,1);
parfor j = 1:Ntheta
    Fj = Frob(:,:,j);
    Fj = Fj(pf_min(Fj),:);
    nOut(j) = sum(any(Fj > ref_global, 2));
    HV_draw(j) = hv3d_min(Fj, ref_global);
end
EHV_mean = mean(HV_draw);
EHV_sd   = std(HV_draw);
fprintf('Expected HV across prior draws: mean = %.6f, sd = %.6f\n', EHV_mean, EHV_sd);

fprintf('ND points beyond the reference (per draw): mean %.1f, max %d; draws with at least one: %.1f%%\n', ...
        mean(nOut), max(nOut), 100*mean(nOut>0));

% PND filter
delta = 0.5;
keep_delta = P_nondom >= delta;
idx_keep   = find(keep_delta);
if isempty(idx_keep)
    error('No solution with P_nondom >= %.2f: lower delta.', delta);
end

% Composite ranking on the retained solutions: high PND, low regret, low CVaR
cvar95 = CVaR.a95;
zP  =  zscore(P_nondom(idx_keep));
zRg = -zscore(regret(idx_keep));

C  = cvar95(idx_keep,:);
Cn = (C - min(C)) ./ max(max(C) - min(C), 1e-12);   % normalized over the retained solutions
zC = -zscore(mean(Cn,2));

score_keep = normalize(zP + zRg + zC, 'range');

score = nan(nSol,1);   % NaN for the excluded solutions
score(idx_keep) = score_keep;

% Top-10
k = min(10, numel(idx_keep));
[~, ord_keep] = sort(score_keep, 'descend');
topk_idx = idx_keep(ord_keep(1:k));

save('STEP_C_outputs_fix.mat', 'XS','FS','Frob','P_nondom','regret','CVaR','HV_draw', ...
     'EHV_mean','EHV_sd','delta','keep_delta','score','topk_idx','ref_global', 'nOut');

T = table((1:nSol)', P_nondom, regret, score, keep_delta, ...
    'VariableNames', {'Sol','P_nonDom','Regret','Score','Keep_delta'});
writetable(T, 'STEP_C_summary_fix.csv');

fprintf('\n[STEP C - SUMMARY]\n');
fprintf('  E[HV] = %.6f (sd = %.6f) over %d draws\n', EHV_mean, EHV_sd, Ntheta);
fprintf('  PND filter delta = %.2f: kept %d/%d solutions\n', delta, sum(keep_delta), nSol);
fprintf('  Top-%d indices (by composite score, among kept): %s\n', k, mat2str(topk_idx));
fprintf('  P_nondom of top-%d: %s\n', k, mat2str(P_nondom(topk_idx)', 3));

function mask = pf_min(F)
    % logical mask of the nondominated rows (minimization)
    n=size(F,1); mask=true(n,1);
    for i=1:n
        if ~mask(i), continue; end
        Fi=F(i,:);
        for j=1:n
            if j==i || ~mask(j), continue; end
            Fj=F(j,:);
            if all(Fj<=Fi) && any(Fj<Fi)
                mask(i)=false; break;
            end
        end
    end
end
