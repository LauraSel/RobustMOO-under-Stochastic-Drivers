%% CROSSED_ANALYSIS.m - variance decomposition and value of re-optimization (VoR)
clear; clc;
R = load('HV_common.mat','ref','box');
X = load('STEP_CROSSED_outputs.mat','F_cross','drawIdx','gens');
C = load('STEP_C_outputs_fix.mat','Frob');
[nS,nD] = size(X.F_cross);
hvn = @(F) hv3d_min(F, R.ref) / R.box;

%% 1) Two-way ANOVA without replication on the seed x draw HV table
H  = cellfun(hvn, X.F_cross);
mu = mean(H(:));
a  = mean(H,2) - mu;   % seed effects
b  = mean(H,1) - mu;   % draw effects
E  = H - mu - a - b;   % residuals

SSs = nD*sum(a.^2);  SSd = nS*sum(b.^2);  SSr = sum(E(:).^2);  SSt = sum((H(:)-mu).^2);
dfs = nS-1;  dfd = nD-1;  dfr = (nS-1)*(nD-1);
MSs = SSs/dfs;  MSd = SSd/dfd;  MSr = SSr/dfr;
Fs = MSs/MSr;  Fd = MSd/MSr;
ps = 1 - fcdf(Fs, dfs, dfr);  pd = 1 - fcdf(Fd, dfd, dfr);

% Variance components (random effects)
v_s = max((MSs - MSr)/nD, 0);  v_d = max((MSd - MSr)/nS, 0);  v_r = MSr;
vt  = v_s + v_d + v_r;

fprintf('Generations: min %d, max %d\n', min(X.gens(:)), max(X.gens(:)));
fprintf('\nTwo-way ANOVA (normalized HV), %d seed x %d draw\n', nS, nD);
fprintf('%-10s %10s %4s %10s %8s %8s %10s %7s\n','Source','SS','df','MS','F','p','Var.comp','Share');
fprintf('%-10s %10.3g %4d %10.3g %8.2f %8.4f %10.3g %6.1f%%\n','Seed',    SSs,dfs,MSs,Fs,ps,v_s,100*v_s/vt);
fprintf('%-10s %10.3g %4d %10.3g %8.2f %8.4f %10.3g %6.1f%%\n','Draw',    SSd,dfd,MSd,Fd,pd,v_d,100*v_d/vt);
fprintf('%-10s %10.3g %4d %10.3g %8s %8s %10.3g %6.1f%%\n','Residual', SSr,dfr,MSr,'','',v_r,100*v_r/vt);
fprintf('%-10s %10.3g %4d\n','Total', SSt, nS*nD-1);
fprintf('Share of total SS: seed %.1f%% | draw %.1f%% | residual %.1f%%\n', ...
        100*SSs/SSt, 100*SSd/SSt, 100*SSr/SSt);

% Tukey's one-degree-of-freedom test for non-additivity
SSn  = (sum(sum((a*b) .* H)))^2 / (sum(a.^2)*sum(b.^2));
SSrr = SSr - SSn;  dfrr = dfr - 1;
Fn   = SSn / (SSrr/dfrr);  pn = 1 - fcdf(Fn, 1, dfrr);
fprintf('Tukey non-additivity: F(1,%d) = %.2f, p = %.4f  -> %s\n', dfrr, Fn, pn, ...
        ifelse(pn < 0.05, 'interaction detected', ...
                          'no interaction detected'));

%% 2) Value of re-optimization
HV_fix = nan(1,nD);  HV_uni = nan(1,nD);
for d = 1:nD
    Fj = C.Frob(:,:,X.drawIdx(d));  Fj = Fj(pf_min(Fj),:);   % candidate set S under draw d
    HV_fix(d) = hvn(Fj);
    Fu = vertcat(X.F_cross{:,d});   Fu = Fu(pf_min(Fu),:);   % union of the re-optimized fronts
    HV_uni(d) = hvn(Fu);
end
HV_avg   = mean(H,1);
VoR_uni  = HV_uni - HV_fix;   rel_uni = VoR_uni ./ HV_uni;
VoR_avg  = HV_avg - HV_fix;

fprintf('\nValue of re-optimization (normalized HV)\n');
fprintf('%5s %9s %9s %9s %9s %8s %9s\n','draw','HV(S|d)','HV reopt','VoR','VoR %','mean HV','mean VoR');
[~, ord] = sort(HV_fix);
for d = ord
    fprintf('%5d %9.4f %9.4f %9.4f %8.1f%% %8.4f %9.4f\n', X.drawIdx(d), HV_fix(d), HV_uni(d), ...
            VoR_uni(d), 100*rel_uni(d), HV_avg(d), VoR_avg(d));
end
fprintf('VoR (union): mean %.4f (%.1f%% of re-optimized HV), min %.4f, max %.4f; draws with VoR < 0: %d\n', ...
        mean(VoR_uni), 100*mean(rel_uni), min(VoR_uni), max(VoR_uni), sum(VoR_uni < 0));
fprintf('VoR (mean of single runs): mean %.4f; draws with VoR < 0: %d\n', mean(VoR_avg), sum(VoR_avg < 0));
fprintf('Spearman correlation between HV(S|d) and VoR: %.2f\n', ...
        corr(HV_fix(:), VoR_uni(:), 'type','Spearman'));

save('CROSSED_analysis.mat','H','a','b','E','SSs','SSd','SSr','SSt','v_s','v_d','v_r', ...
     'Fn','pn','HV_fix','HV_uni','HV_avg','VoR_uni','VoR_avg');

function o = ifelse(c,a,b), if c, o = a; else, o = b; end, end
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
