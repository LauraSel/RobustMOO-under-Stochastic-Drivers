%% BOOT_VARCOMP.m - bootstrap confidence intervals of the variance shares and of VoR
% Seeds and draws (rows and columns of the crossed design) are resampled with replacement.
% Run from the main folder. Uses saved results only.
clear; clc;
if exist('BOOT_VARCOMP_log.txt','file'), delete('BOOT_VARCOMP_log.txt'); end
diary('BOOT_VARCOMP_log.txt');
cart = {'budget_025','budget_050','budget_100'};
nomi = {'Seed','Draw','Residual'};
NB = 5000;  rng(2026);
Q = struct();
for c = 1:numel(cart)
    L = load(fullfile(cart{c},'CROSSED_analysis.mat'),'H','VoR_uni','VoR_avg');
    H = L.H;  [nS,nD] = size(H);
    q0 = quote(H);
    qb = nan(NB,3);
    for b = 1:NB
        i = randi(nS,nS,1);  j = randi(nD,nD,1);
        qb(b,:) = quote(H(i,j));
    end
    ci = prctile(qb,[2.5 97.5]);
    fprintf('\n%s\n', cart{c});
    for k = 1:3
        fprintf('  %-8s %6.1f%%   95%% CI [%5.1f%% , %5.1f%%]\n', nomi{k}, 100*q0(k), 100*ci(1,k), 100*ci(2,k));
    end
    vb  = bootstrp(NB, @mean, L.VoR_uni(:));
    vb1 = bootstrp(NB, @mean, L.VoR_avg(:));
    fprintf('  VoR union    mean  %+.4f   95%% CI [%+.4f , %+.4f]\n', mean(L.VoR_uni), prctile(vb,2.5),  prctile(vb,97.5));
    fprintf('  VoR 1 run    mean  %+.4f   95%% CI [%+.4f , %+.4f]\n', mean(L.VoR_avg), prctile(vb1,2.5), prctile(vb1,97.5));
    Q.(cart{c}) = struct('q0',q0,'qb',qb,'ci',ci, ...
                         'vor_ci',prctile(vb,[2.5 97.5]),'vor1_ci',prctile(vb1,[2.5 97.5]));
end
fprintf('\nP(draw share 50%% > 25%%)  = %.3f\n', mean(Q.budget_050.qb(:,2) > Q.budget_025.qb(:,2)));
fprintf('P(draw share 100%% > 50%%) = %.3f\n', mean(Q.budget_100.qb(:,2) > Q.budget_050.qb(:,2)));
save('BOOT_VARCOMP.mat','Q','NB');
diary off;

% Variance shares: seed, draw, residual
function q = quote(H)
    [nS,nD] = size(H);  mu = mean(H(:));
    a = mean(H,2) - mu;  b = mean(H,1) - mu;  E = H - mu - a - b;
    MSs = nD*sum(a.^2)/(nS-1);  MSd = nS*sum(b.^2)/(nD-1);  MSr = sum(E(:).^2)/((nS-1)*(nD-1));
    v = [max((MSs-MSr)/nD,0), max((MSd-MSr)/nS,0), MSr];
    if sum(v) == 0, q = nan(1,3); else, q = v/sum(v); end
end
