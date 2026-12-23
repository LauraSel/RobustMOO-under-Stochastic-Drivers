%% CI_CHECK.m - confidence interval of the driver share, residual normality, critical prior width
% Run from the main folder after PRIOR_WIDTH.m. Uses saved results only.
%  (1) Exact 95% CI of theta = sigma2_D/sigma2_E (normal random effects), truncated at 0
%      and converted into the share theta/(1+theta).
%  (2) Anderson-Darling test on the residuals of the additive model.
%  (3) Critical prior width w*, at which sd(HV across draws) = sd(HV across seeds): linear
%      interpolation, or extrapolation if the ratio does not cross 1 in the analysed range.
clear; clc;
if exist('CI_CHECK_log.txt','file'), delete('CI_CHECK_log.txt'); end
diary('CI_CHECK_log.txt');

cart = {'budget_025','budget_050','budget_100','budget_025_pesi','budget_050_pesi'};
fprintf('%-16s %8s %8s %8s %18s %9s\n','Config','F_D','thetaL','thetaU','driver share CI','AD p');
for c = 1:numel(cart)
    L = load(fullfile(cart{c},'CROSSED_analysis.mat'),'H');
    H = L.H;  [nS,nD] = size(H);  mu = mean(H(:));
    a = mean(H,2) - mu;  b = mean(H,1) - mu;  E = H - mu - a - b;
    dfd = nD-1;  dfr = (nS-1)*(nD-1);
    MSd = nS*sum(b.^2)/dfd;  MSr = sum(E(:).^2)/dfr;  FD = MSd/MSr;
    thL = max((FD/finv(0.975,dfd,dfr) - 1)/nS, 0);
    thU = max((FD/finv(0.025,dfd,dfr) - 1)/nS, 0);
    [~, pAD] = adtest(E(:));
    fprintf('%-16s %8.2f %8.3f %8.3f   %5.1f%% - %5.1f%% %9.3f\n', cart{c}, FD, thL, thU, ...
            100*thL/(1+thL), 100*thU/(1+thU), pAD);
end

fprintf('\nCritical prior width w* (sd across draws = sd across seeds)\n');
P = load('PRIOR_WIDTH.mat','R','W');  W = P.W(:)';
for c = 1:3
    r = P.R.(cart{c}).sd_d(:)' / P.R.(cart{c}).sd_s;   % sd ratio for each width
    k = find(diff(sign(r - 1)) ~= 0, 1);
    if ~isempty(k),       i = [k k+1];  how = 'interpolation';
    elseif all(r < 1),    i = numel(W)-1:numel(W);  how = 'extrapolation (above)';
    else,                 i = 1:2;  how = 'extrapolation (below)';
    end
    ws = W(i(1)) + (1 - r(i(1))) * (W(i(2)) - W(i(1))) / (r(i(2)) - r(i(1)));
    fprintf('%-12s ratio = %s | w* = %.2f (%s)\n', cart{c}, sprintf('%.2f ', r), ws, how);
end
diary off;
