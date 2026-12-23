function RUN_BUDGET(frac, doCrossed, pesiNorm)
% Runs Stages A-C (and, optionally, the crossed design) for one budget level.
%   frac      budget level beta (0.25, 0.5, 1)
%   doCrossed true to run also the crossed design and its analysis (default false)
%   pesiNorm  true for normalized effort weights (default false)
% Results are saved in budget_XXX (or budget_XXX_pesi for normalized weights).

if nargin < 2, doCrossed = false; end
if nargin < 3, pesiNorm = false; end
root = fileparts(mfilename('fullpath'));  addpath(root);
dirB = fullfile(root, sprintf('budget_%03d%s', round(100*frac), repmat('_pesi',1,pesiNorm)));
if ~exist(dirB,'dir'), mkdir(dirB); end
old = cd(dirB);
save('budget_cfg.mat','frac','pesiNorm');
steps = {'STEPA_t1','make_ref','STEPB_t1','STEPC_fix'};
if doCrossed, steps{end+1} = 'STEP_CROSSED'; end
steps{end+1} = 'HV_COMMON';
if doCrossed, steps{end+1} = 'CROSSED_ANALYSIS'; end
if exist('log.txt','file'), delete('log.txt'); end
diary('log.txt');
try
    for k = 1:numel(steps)
        fprintf('\n===== %s (frac = %.2f) =====\n', steps{k}, frac);
        run_step(steps{k});  close all
    end
    summary_budget();
catch ME
    diary off; cd(old); rethrow(ME);
end
diary off; cd(old);
end

% Each script runs in its own workspace
function run_step(name)
    eval(name);
end

function summary_budget()
    S  = load('STEP_C_outputs_fix.mat','XS','FS','topk_idx','P_nondom');
    xc = [0.87 0 0 0 0 0 0.65 0.5 0.1 0.2];
    fprintf('\n===== SUMMARY =====\n|S| = %d\n', size(S.FS,1));
    fprintf('Front range: GWA %.3f-%.3f | SQ %.3f-%.3f | AAS %.3f-%.3f\n', ...
        [-max(S.FS(:,1)) -min(S.FS(:,1)) -max(S.FS(:,2)) -min(S.FS(:,2)) -max(S.FS(:,3)) -min(S.FS(:,3))]);
    fprintf('PND: =1 %d | >=0.9 %d | >=0.5 %d\n', sum(S.P_nondom==1), sum(S.P_nondom>=0.9), sum(S.P_nondom>=0.5));
    fprintf('Top-10:  ID |   GWA     SQ     AAS  | effort | k17, x1 ... x9\n');
    for i = S.topk_idx(:)'
        fprintf('%4d | %8.4f %6.4f %6.4f | %5.2f | %s\n', i, -S.FS(i,:), ...
            sum(S.XS(i,:) - xc), sprintf('%.3f ', S.XS(i,:)));
    end
end
