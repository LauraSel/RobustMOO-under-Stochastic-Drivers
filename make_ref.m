%% MAKE_REF.m - fixed reference point for the hypervolume (minimization)
% ref = nadir + 10% of the range of each objective, on the union of the fronts of all runs.
% Input: STEP_B_outputs.mat or STEP_A_outputs.mat. Output: REF_global.mat
clear; clc;

Fall = [];
src  = '';

if exist('STEP_B_outputs.mat','file')==2
    S = load('STEP_B_outputs.mat','F_runs');
    if isfield(S,'F_runs') && ~isempty(S.F_runs)
        Fall = vertcat(S.F_runs{:}); src = 'STEP_B_outputs.mat : vertcat(F_runs{:})';
    end
end

if isempty(Fall) && exist('STEP_A_outputs.mat','file')==2
    S = load('STEP_A_outputs.mat');
    if isfield(S,'F_runs') && ~isempty(S.F_runs)
        Fall = vertcat(S.F_runs{:});
        src  = 'STEP_A_outputs.mat : vertcat(F_runs{:})';
    elseif isfield(S,'FS') && ~isempty(S.FS)
        Fall = S.FS;
        src  = 'STEP_A_outputs.mat : FS';
    end
end

if isempty(Fall)
    error('No fronts found: run STEP A first.');
end

% Remove NaN/Inf
Fall = Fall(~any(~isfinite(Fall),2),:);

margin = 0.10;   % 10% of the range of each objective
Fmax   = max(Fall,[],1);   % approximate nadir
Fmin   = min(Fall,[],1);   % approximate ideal
ref_global = Fmax + margin*(Fmax - Fmin);

viol = any((ref_global - Fall) <= 0, 'all');
fprintf('Source: %s\n', src);
fprintf('REF = [%.6g  %.6g  %.6g]\n', ref_global);
if viol
    warning('Some points reach or exceed the reference: consider margin > %.2f.', margin);
end

ideal_global = Fmin;
save('REF_global.mat','ref_global','ideal_global');
fprintf('Saved: REF_global.mat\n');
