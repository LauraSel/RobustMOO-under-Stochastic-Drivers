%% COMPROMISE_CHECK.m - robust vs deterministic selection (Table S7)
% Compares, on the 500 draws of Stage C: current management, the top-ranked robust
% intervention, the equal-weight compromise and the solution closest to the ideal point.
% P is the percentage of draws in which each objective reaches the baseline value of
% current management. Run from the main folder.
clear; clc;
x_cur = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];   % x(1) = k17, x(2:10) = levers x1..x9
rng(1);  Th = sample_theta(500);
F0 = -obj_fun3(x_cur, default_theta());   % baseline values of current management
G  = zeros(500,3);
for j = 1:500, G(j,:) = -obj_fun3(x_cur, Th(j)); end
show('Current management', F0, G, F0, NaN);
folders = {'budget_025','budget_050','budget_100'};
for b = 1:3
    S  = load(fullfile(folders{b},'STEP_C_outputs_fix.mat'),'FS','Frob','score','topk_idx');
    Fn = (S.FS - min(S.FS)) ./ (max(S.FS) - min(S.FS));   % 0 = ideal
    [~,iE] = min(mean(Fn,2));   % equal-weight compromise
    [~,iD] = min(vecnorm(Fn,2,2));   % closest to the ideal point
    idx = [S.topk_idx(1) iE iD];  lab = {'top-ranked robust','equal-weight compromise','closest to ideal'};
    fprintf('\n%s\n', folders{b});
    for k = 1:3
        G = -squeeze(S.Frob(idx(k),:,:))';
        show(lab{k}, -S.FS(idx(k),:), G, F0, sum(S.score > S.score(idx(k))) + 1);
    end
end

function show(name, base, G, F0, rk)
    w5 = zeros(1,3);
    for m = 1:3, v = G(:,m); w5(m) = mean(v(v <= quantile(v,0.05))); end
    fprintf('%-24s rank %3g | base %.2f %.3f %.3f | median %.2f %.3f %.3f | worst 5%% %.2f %.3f %.3f | P %3.0f %3.0f %3.0f %%\n', ...
        name, rk, base, median(G), w5, 100*mean(G >= F0));
end
