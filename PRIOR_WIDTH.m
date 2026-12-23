%% PRIOR_WIDTH.m - sensitivity to the width of the priors
% Each uncertain parameter is rescaled around its baseline, th_w = nom + w*(th - nom),
% using the 500 draws of Stage C. For each budget and width w:
%  - sd of the normalized HV of the candidate set across draws vs across seeds;
%  - top-10 ranking, compared with w = 1.
% Run from the main folder. No new optimizations.
clear; clc;
if exist('PRIOR_WIDTH_log.txt','file'), delete('PRIOR_WIDTH_log.txt'); end
diary('PRIOR_WIDTH_log.txt');
cart = {'budget_025','budget_050','budget_100'};
W    = [0.25 0.5 1 1.5];
N    = 500;
rng(1);  Th1 = sample_theta(N);   % same draws as Stage C
nom  = default_theta();
R = struct();
for c = 1:numel(cart)
    t0 = tic;
    A  = load(fullfile(cart{c},'STEP_A_outputs.mat'),'F_runs');
    SB = load(fullfile(cart{c},'STEP_B_outputs.mat'),'X_S');
    C  = load(fullfile(cart{c},'STEP_C_outputs_fix.mat'),'Frob','topk_idx');
    XS = SB.X_S;  nSol = size(XS,1);  nW = numel(W);
    Fw = cell(nW,1);
    for k = 1:nW
        if W(k) == 1, Fw{k} = C.Frob; continue; end   % w = 1 is Stage C
        Th = riscala(Th1, nom, W(k));
        Fk = nan(nSol,3,N);
        parfor j = 1:N
            th = Th(j);  Fj = nan(nSol,3);
            for i = 1:nSol, Fj(i,:) = obj_fun3(XS(i,:), th); end
            Fk(:,:,j) = Fj;
        end
        Fw{k} = Fk;
    end
    Fnd = cell(N,nW);  M = cell(1,nW);
    for k = 1:nW
        Fk = Fw{k};  Mk = false(nSol,N);  Fc = cell(N,1);
        parfor j = 1:N
            Fj = Fk(:,:,j);  mk = pf_min(Fj);  Mk(:,j) = mk;  Fc{j} = Fj(mk,:);
        end
        Fnd(:,k) = Fc;  M{k} = Mk;
    end

    % Common reference point (HV_COMMON); points beyond it do not contribute to HV
    Hc    = load(fullfile(cart{c},'HV_common.mat'),'ref','box');
    ref   = Hc.ref;  box = Hc.box;
    Fall  = vertcat(Fnd{:});
    for k = 1:nW
        Fk = vertcat(Fnd{:,k});
        fprintf('%s  w = %.2f: ND points beyond the reference = %.2f%%\n', cart{c}, W(k), ...
                100*mean(any(Fk > ref, 2)));
    end
    hvn   = @(F) hv3d_min(F, ref) / box;
    HVs   = cellfun(hvn, A.F_runs(:));
        HVd = nan(N,nW);
    for k = 1:nW
        Fc = Fnd(:,k);  h = nan(N,1);
        parfor j = 1:N, h(j) = hv3d_min(Fc{j}, ref) / box; end
        HVd(:,k) = h;
    end
    sd_s  = std(HVs);  sd_d = std(HVd,0,1);
    top   = cell(1,nW);
    for k = 1:nW, top{k} = top10(Fw{k}, M{k}); end
    k1 = find(W == 1);
    fprintf('\n%s (%.0f min) | sd across seeds = %.4f | top-10 at w=1 equal to Stage C: %d\n', ...
            cart{c}, toc(t0)/60, sd_s, isequal(sort(top{k1}(:)), sort(C.topk_idx(:))));
    fprintf('    w   sd driver      ratio   common top-10   mean top-10 values (k17, x1..x9)\n');
    for k = 1:nW
        fprintf('%5.2f   %8.4f   %8.1f   %6d/10       %s\n', W(k), sd_d(k), sd_d(k)/sd_s, ...
                numel(intersect(top{k}, top{k1})), sprintf('%.2f ', mean(XS(top{k},:),1)));
    end
    R.(cart{c}) = struct('HVs',HVs,'HVd',HVd,'sd_s',sd_s,'sd_d',sd_d,'top',{top},'ref',ref,'box',box);
end
save('PRIOR_WIDTH.mat','R','W');
diary off;

% Rescales the draws around the baseline
function Th = riscala(Th, nom, w)
    f = fieldnames(nom);
    for j = 1:numel(Th)
        for m = 1:numel(f)
            x = Th(j).(f{m});
            if isnumeric(x), Th(j).(f{m}) = nom.(f{m}) + w*(x - nom.(f{m})); end
        end
        Th(j).k3       = min(Th(j).k3, 0);   % recharge trend <= 0
        Th(j).k7_month = max(Th(j).k7_month, 1);   % tourism multiplier >= 1
        Th(j).k14      = 0.88 * Th(j).k19;   % fixed model relationship
    end
end
% Same ranking as Stage C
function top = top10(Frob, Mk)
    [nSol,~,N] = size(Frob);
    P = zeros(nSol,1);  rg = zeros(nSol,1);
    for j = 1:N
        Fj = Frob(:,:,j);
        Fn = (Fj - min(Fj)) ./ max(max(Fj) - min(Fj), 1e-12);
        s = mean(Fn,2);  rg = rg + (s - min(s));
    end
    P = mean(Mk,2);  rg = rg/N;
    cv = nan(nSol,3);
    for m = 1:3
        Y = squeeze(Frob(:,m,:));  q = quantile(Y,0.95,2);
        for i = 1:nSol, cv(i,m) = mean(Y(i, Y(i,:) >= q(i))); end
    end
    keep = find(P >= 0.5);
    Ck = cv(keep,:);  Cn = (Ck - min(Ck)) ./ max(max(Ck) - min(Ck), 1e-12);
    sc = zscore(P(keep)) - zscore(rg(keep)) - zscore(mean(Cn,2));
    [~,o] = sort(sc,'descend');  top = keep(o(1:min(10,numel(keep))));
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
