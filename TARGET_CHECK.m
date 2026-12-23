%% TARGET_CHECK.m - robust interventions vs current management
% On the 500 draws of Stage C, for each budget:
%  - percentage of draws in which the top-1 and top-10 solutions improve on current management;
%  - percentage of draws in which GWA reaches the baseline value of current management;
%  - median and mean of the worst 5% of each objective.
% Run from the main folder. Output: TARGET_CHECK_log.txt, TARGET_CHECK.mat.
clear; clc;
diary('TARGET_CHECK_log.txt'); diary on;

cart  = {'budget_025','budget_050','budget_100'};
x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];   % x(1) = k17, x(2:10) = levers x1..x9
N     = 500;

rng(1);
Thetas = sample_theta(N);   % same draws as Stage C

theta0 = default_theta();
Fcur0  = obj_fun3(x_cur, theta0);   % [-GWA -SQ -AAS]
Fcur   = nan(N,3);
parfor j = 1:N
    Fcur(j,:) = obj_fun3(x_cur, Thetas(j));
end
fprintf('x_cur, baseline drivers: GWA = %.2f, SQ = %.3f, AAS = %.3f\n\n', -Fcur0);

nm  = {'GWA','SQ','AAS'};
q05 = @(v) mean(v(v <= quantile(v,0.05)));   % mean of the worst 5%

for c = 1:numel(cart)
    S = load(fullfile(cart{c},'STEP_C_outputs_fix.mat'),'XS','Frob','topk_idx');
    top = S.topk_idx(:)';

    % Check that the draws are those of Stage C
    for j = 1:3
        Fchk = obj_fun3(S.XS(top(1),:), Thetas(j));
        assert(max(abs(Fchk - S.Frob(top(1),:,j))) < 1e-9, ...
            'The draws differ from those of Stage C (%s, draw %d).', cart{c}, j);
    end

    F1  = squeeze(S.Frob(top(1),:,:))';   % top-1 solution
    imp1 = F1 < Fcur;
    impK = false(N,3,numel(top));
    for k = 1:numel(top)
        impK(:,:,k) = squeeze(S.Frob(top(k),:,:))' < Fcur;
    end

    fprintf('===== %s =====\n', cart{c});
    fprintf('%% of draws in which the solution improves on x_cur\n');
    fprintf('            GWA      SQ     AAS   all three\n');
    fprintf('top-1    %6.1f  %6.1f  %6.1f   %6.1f\n', 100*mean(imp1), 100*mean(all(imp1,2)));
    mK = squeeze(mean(impK,1));
    aK = squeeze(mean(all(impK,2),1));
    fprintf('top-10   %6.1f  %6.1f  %6.1f   %6.1f   (mean of the 10)\n', 100*mean(mK,2), 100*mean(aK));
    fprintf('top-10   %6.1f  %6.1f  %6.1f   %6.1f   (minimum of the 10)\n', 100*min(mK,[],2), 100*min(aK));

    fprintf('%% of draws with GWA >= baseline GWA of x_cur (%.2f): top-1 %.1f%%, x_cur %.1f%%\n', ...
        -Fcur0(1), 100*mean(-F1(:,1) >= -Fcur0(1)), 100*mean(-Fcur(:,1) >= -Fcur0(1)));

    fprintf('                 median             mean of worst 5%%\n');
    fprintf('              x_cur    top-1        x_cur    top-1\n');
    for m = 1:3
        fprintf('%-6s     %7.3f  %7.3f      %7.3f  %7.3f\n', nm{m}, ...
            median(-Fcur(:,m)), median(-F1(:,m)), q05(-Fcur(:,m)), q05(-F1(:,m)));
    end
    fprintf('Difference top-1 - x_cur in the same draw (GWA): min %.2f, median %.2f\n\n', ...
        min(Fcur(:,1)-F1(:,1)), median(Fcur(:,1)-F1(:,1)));

    R.(cart{c}).imp1 = imp1; R.(cart{c}).impK = impK; R.(cart{c}).F1 = F1;
end

save('TARGET_CHECK.mat','Fcur','Fcur0','R');
diary off;
