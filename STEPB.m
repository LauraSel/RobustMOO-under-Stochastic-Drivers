%% STEP B - optimizer-induced variability and candidate set
% Hypervolume of each run, candidate set S and attainment level sets (L50, L90).
% Input: STEP_A_outputs.mat, REF_global.mat. Output: STEP_B_outputs.mat, EAF3D_figs/EAF3D_L50_L90.mat
clear; clc;

S = load('STEP_A_outputs.mat','F_runs','X_runs','seeds');
R = load('REF_global.mat','ref_global');
ref_global = R.ref_global;
F_runs = S.F_runs;
X_runs = S.X_runs;
seeds  = S.seeds;

%% 1) Candidate set: union of the runs, removal of duplicates, nondominated filter
nd_sizes = cellfun(@(A) size(A,1), F_runs);
tol    = 1e-6;
Fall   = vertcat(F_runs{:});
Xall   = vertcat(X_runs{:});
[FSu, XSu] = dedup_FX(Fall, Xall, tol);
isNDg = pf_min(FSu);
F_S   = FSu(isNDg,:);
X_S   = XSu(isNDg,:);

if any((ref_global - Fall) <= 0, 'all')
    warning('Some points reach or exceed the reference point.');
end

%% 2) Hypervolume of each run
HV_seed = nan(numel(seeds),1);
for i=1:numel(seeds)
    Fi = F_runs{i};
    Fi = Fi(pf_min(Fi),:);
    HV_seed(i) = hv3d_min(Fi, ref_global);
end

save('STEP_B_outputs.mat','F_S','X_S','ref_global','HV_seed','nd_sizes','F_runs','X_runs');

%% 3) Empirical attainment function: 50% and 90% level sets
levels   = [0.5, 0.9];
outdir   = 'EAF3D_figs'; if ~exist(outdir,'dir'); mkdir(outdir); end
[L50, L90, info] = eaf3d_L_levels_array(F_runs, levels);
save(fullfile(outdir,'EAF3D_L50_L90.mat'), 'L50','L90','info');

fprintf('\n[STEP B - SUMMARY]\n');
fprintf('  Candidate set size: %d\n', size(F_S,1));
fprintf('  Front size per run: mean = %.2f, sd = %.2f\n', mean(nd_sizes), std(nd_sizes));
fprintf('  HV per run: mean = %.6f, sd = %.6f\n', mean(HV_seed), std(HV_seed));
fprintf('  EAF: runs = %d | t50 = %d, |L50| = %d | t90 = %d, |L90| = %d\n', ...
    info.nRuns, info.tIdx(1), size(L50,1), info.tIdx(2), size(L90,1));

%% ===== helpers =====
% Removes solutions equal within the tolerance
function [Fo,Xo] = dedup_FX(F,X,tol)
    if nargin<3, tol=1e-6; end
    sc = 1/tol;
    key = round([F X]*sc)/sc;
    [~,ia] = unique(key,'rows','stable');
    Fo = F(ia,:); Xo = X(ia,:);
end

% Discrete attainment level sets in 3D, exact on the observed points: for each observed z,
% the 2D attainment boundary of the truncated fronts is computed; the union over z is filtered.
function [L50, L90, info] = eaf3d_L_levels_array(F_runs, levels)

    if nargin<2 || isempty(levels), levels = [0.5 0.9]; end
    levels = levels(:)';
    nRuns  = numel(F_runs);
    tIdx   = max(1, min(nRuns, ceil(levels * nRuns)));

    for r=1:nRuns
        F = F_runs{r};
        if isempty(F), continue; end
        F_runs{r} = F(pf_min(F),:);
    end

    Zall = vertcat(F_runs{:});
    if isempty(Zall)
        L50 = []; L90 = [];
        info = struct('nRuns',nRuns,'levels',levels,'tIdx',tIdx,'nZ',0);
        return;
    end
    Zvals = unique(Zall(:,3), 'sorted');

    Lcell = cell(1, numel(tIdx));
    for k=1:numel(tIdx)
        t = tIdx(k);
        Lcell{k} = compute_Lt_3D_via_slices(F_runs, t, Zvals);
        Lcell{k} = Lcell{k}(pf_min(Lcell{k}),:);
    end

    L50 = Lcell{1};
    L90 = Lcell{2};

    info = struct('nRuns',nRuns,'levels',levels,'tIdx',tIdx,'nZ',numel(Zvals));
end

% Level set attained by at least t runs, built slice by slice along z
function Lt3 = compute_Lt_3D_via_slices(F_runs, t, Zvals)

    nRuns = numel(F_runs);

    Xall = vertcat(F_runs{:});
    xVals = unique(Xall(:,1), 'sorted');
    Kx = numel(xVals);

    R = cell(nRuns,1);
    for r=1:nRuns
        F = F_runs{r};
        if isempty(F)
            R{r} = zeros(0,3);
        else
            [~,ix] = sort(F(:,3),'ascend');
            R{r} = F(ix,:);
        end
    end

    Lt3_acc = zeros(0,3);

    for iz = 1:numel(Zvals)
        Z = Zvals(iz);

        % Minimum y attained by each run for x <= xVals, with z <= Z
        yminMat = inf(nRuns, Kx);

        for r = 1:nRuns
            F = R{r};
            if isempty(F), continue; end

            last = find(F(:,3) <= Z, 1, 'last');
            if isempty(last), continue; end
            Fz = F(1:last, 1:2);

            Fz = Fz(pf_min_2d(Fz),:);

            [xs,ord] = sort(Fz(:,1),'ascend');
            ys = Fz(ord,2);
            ypref = cummin(ys);

            idx = arrayfun(@(x) find(xs<=x,1,'last'), xVals, 'UniformOutput', false);
            idx = cellfun(@(u) iff(isempty(u),0,u), idx);

            yv = inf(1,Kx);
            ok = idx>0;
            yv(ok) = ypref(idx(ok));
            yminMat(r,:) = yv;
        end

        % Attained by t runs
        y_t = kth_smallest_per_column(yminMat, t);

        y_t = enforce_monotone_nonincreasing(y_t);

        y_t = y_t(:);
        xv  = xVals(:);

        % Breakpoints of the boundary
        chg  = [true; abs(diff(y_t))>0];
        keep = chg & isfinite(y_t);

        P2 = [xv(keep), y_t(keep)];

        if ~isempty(P2)
            P3 = [P2, Z*ones(size(P2,1),1)];
            Lt3_acc = [Lt3_acc; P3];
        end
    end

    Lt3 = Lt3_acc;
    if ~isempty(Lt3)
        Lt3 = Lt3(pf_min(Lt3),:);
    end
end

% k-th smallest value of each column
function yk = kth_smallest_per_column(M, k)

    [n, K] = size(M);
    if k>n, yk = inf(1,K); return; end
    Ms = sort(M, 1, 'ascend');
    yk = Ms(k,:);
end

% Makes y non-increasing (guards against numerical noise)
function y = enforce_monotone_nonincreasing(y)

    y = y(:)';
    for i=2:numel(y)
        if y(i) > y(i-1)
            y(i) = y(i-1);
        end
    end
end

% Nondominated rows (minimization)
function m = pf_min(F)

    n=size(F,1); m=true(n,1);
    for i=1:n
        if ~m(i), continue; end
        Fi=F(i,:);
        for j=1:n
            if j==i||~m(j), continue; end
            Fj=F(j,:);
            if all(Fj<=Fi) && any(Fj<Fi)
                m(i)=false; break;
            end
        end
    end
end

% Nondominated rows in 2D (minimization)
function m = pf_min_2d(F2)

    n=size(F2,1); m=true(n,1);
    for i=1:n
        if ~m(i), continue; end
        Fi=F2(i,:);
        for j=1:n
            if j==i||~m(j), continue; end
            Fj=F2(j,:);
            if all(Fj<=Fi) && any(Fj<Fi)
                m(i)=false; break;
            end
        end
    end
end

function out = iff(cond, a, b)
    if cond, out = a; else, out = b; end
end
