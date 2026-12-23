%% RANK_SENS.m - sensitivity of the ranking and adequacy of runs and draws (Tables S5-S6)
%  (1) Top-10 for different PND thresholds and alternative ranking specifications.
%  (2) Number of draws: Monte Carlo error of the expected HV and top-10 on subsamples.
%  (3) Number of runs: normalized HV of the union of k runs, k = 1..10.
% Run from the main folder. Uses saved results only.
clear; clc;
diary('RANK_SENS_log.txt'); diary on;
cart = {'budget_025','budget_050','budget_100'};

for c = 1:numel(cart)
    S  = load(fullfile(cart{c},'STEP_C_outputs_fix.mat'),'Frob','topk_idx');
    Hc = load(fullfile(cart{c},'HV_common.mat'),'ref','box','HV_draw');
    A  = load(fullfile(cart{c},'STEP_A_outputs.mat'),'F_runs');
    Frob = S.Frob;  J = size(Frob,3);  allD = 1:J;

    % Reference ranking (Stage C)
    base = rank_top10(Frob, allD, 0.5, 'base');
    fprintf('===== %s =====\n', cart{c});
    fprintf('Stage C top-10 reproduced: %d/10\n', numel(intersect(base, S.topk_idx)));

    % (1) PND threshold
    fprintf('(1) PND threshold: top-10 in common with delta = 0.5 | retained solutions\n');
    PND = pnd(Frob, allD);
    for dl = [0 0.25 0.5 0.75 0.9 1]
        t = rank_top10(Frob, allD, dl, 'base');
        fprintf('    delta = %.2f: %2d/10 | %d\n', dl, numel(intersect(t, base)), sum(PND >= dl));
    end

    % Alternative specifications
    fprintf('(1b) Alternative specifications (delta = 0.5): top-10 in common | same top-1\n');
    var = {'cvar90','noPND','noRegret','noCVaR','ranks'};
    for v = 1:numel(var)
        t = rank_top10(Frob, allD, 0.5, var{v});
        fprintf('    %-9s %2d/10 | %d\n', var{v}, numel(intersect(t, base)), t(1) == base(1));
    end

    % (2) Number of draws
    hv = Hc.HV_draw(:);
    fprintf('(2) EHV = %.4f, Monte Carlo standard error = %.4f (%.2f%% of the mean), sd = %.4f\n', ...
        mean(hv), std(hv)/sqrt(numel(hv)), 100*std(hv)/sqrt(numel(hv))/mean(hv), std(hv));
    rng(2);
    for Jsub = [100 250]
        ov = zeros(50,1); t1 = zeros(50,1);
        for b = 1:50
            D = randperm(J, Jsub);
            t = rank_top10(Frob, D, 0.5, 'base');
            ov(b) = numel(intersect(t, base)); t1(b) = t(1) == base(1);
        end
        fprintf('    J = %3d (50 subsamples): common top-10 mean %.1f, min %d; same top-1 %.0f%%\n', ...
            Jsub, mean(ov), min(ov), 100*mean(t1));
    end

    % (3) Number of runs
    R = numel(A.F_runs);  rng(3);  nPerm = 50;
    hvk = zeros(nPerm, R);
    for p = 1:nPerm
        ord = randperm(R);
        for k = 1:R
            U = vertcat(A.F_runs{ord(1:k)});
            U = U(pf_min(U),:);
            hvk(p,k) = hv3d_min(U, Hc.ref) / Hc.box;
        end
    end
    m = mean(hvk,1);
    fprintf('(3) Normalized HV of the union of k runs (mean over %d permutations):\n    ', nPerm);
    fprintf('k=%d: %.3f  ', [1:R; m]);
    fprintf('\n    increase from 5 to 10 runs: %.1f%%; from 9 to 10 runs: %.2f%%\n\n', ...
        100*(m(R)-m(5))/m(5), 100*(m(R)-m(R-1))/m(R-1));
end
diary off;

% Probability of non-dominance over the draws D
function P = pnd(Frob, D)

    persistent ND key
    if isempty(key) || ~isequal(key, size(Frob)) || ND.sum ~= sum(Frob(:))
        n = size(Frob,1); J = size(Frob,3); M = false(n,J);
        parfor j = 1:J, M(:,j) = pf_min(Frob(:,:,j)); end
        ND.M = M; ND.sum = sum(Frob(:)); key = size(Frob);
    end
    P = mean(ND.M(:,D), 2);
end

% Top-10 ranking of Stage C and its variants
function top = rank_top10(Frob, D, delta, variant)
    n = size(Frob,1); nObj = size(Frob,2);
    P = pnd(Frob, D);
    reg = zeros(n,1);
    for j = D
        Fj = Frob(:,:,j);
        Fn = (Fj - min(Fj)) ./ max(max(Fj) - min(Fj), 1e-12);
        s = mean(Fn,2); reg = reg + (s - min(s));
    end
    reg = reg / numel(D);
    alpha = 0.95; if strcmp(variant,'cvar90'), alpha = 0.90; end
    cv = nan(n,nObj);
    for m = 1:nObj
        Y = squeeze(Frob(:,m,D)); q = quantile(Y, alpha, 2);
        for i = 1:n, cv(i,m) = mean(Y(i, Y(i,:) >= q(i))); end
    end
    k = find(P >= delta);
    C = cv(k,:); Cn = (C - min(C)) ./ max(max(C) - min(C), 1e-12); cbar = mean(Cn,2);
    switch variant
        case 'ranks'   % rank aggregation instead of z-scores
            sc = -(tiedrank(-P(k)) + tiedrank(reg(k)) + tiedrank(cbar));
        otherwise
            zP = zs(P(k)); zR = -zs(reg(k)); zC = -zs(cbar);
            if strcmp(variant,'noPND'),    zP = 0; end
            if strcmp(variant,'noRegret'), zR = 0; end
            if strcmp(variant,'noCVaR'),   zC = 0; end
            sc = zP + zR + zC;
    end
    [~, o] = sort(sc, 'descend');
    top = k(o(1:min(10,numel(k))));
end

% z-score, zero if the standard deviation is zero
function z = zs(v)
    s = std(v); if s > 0, z = (v - mean(v)) / s; else, z = zeros(size(v)); end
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
