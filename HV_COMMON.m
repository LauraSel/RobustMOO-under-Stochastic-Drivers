%% HV_COMMON.m - normalized hypervolumes with a common reference point
% The reference point is computed on the union of all nondominated fronts of a budget level:
% Stage A (seeds), Stage C (draws) and, if available, the crossed design.
% Normalized HV = HV / prod(ref - ideal), in [0,1].
clear; clc;

A = load('STEP_A_outputs.mat','F_runs');
C = load('STEP_C_outputs_fix.mat','Frob');
F_seed = A.F_runs(:);

J = size(C.Frob,3);
F_draw = cell(J,1);
for j = 1:J
    Fj = C.Frob(:,:,j);
    F_draw{j} = Fj(pf_min(Fj),:);   % front of the candidate set under draw j
end

F_cross = {};
if exist('STEP_CROSSED_outputs.mat','file')==2
    X = load('STEP_CROSSED_outputs.mat','F_cross');  F_cross = X.F_cross(:);
end

% Common reference point
Fall  = vertcat(F_seed{:}, F_draw{:}, F_cross{:});
Fall  = Fall(all(isfinite(Fall),2),:);
eta   = 0.10;
ideal = min(Fall,[],1);  nadir = max(Fall,[],1);
ref   = nadir + eta*(nadir - ideal);
box   = prod(ref - ideal);
fprintf('Common reference = [%.6g %.6g %.6g] | ideal = [%.6g %.6g %.6g]\n', ref, ideal);
fprintf('Points beyond the reference: %d (expected 0)\n', sum(any(Fall >= ref, 2)));

% Normalized hypervolumes
hvn = @(F) hv3d_min(F, ref) / box;
HV_seed = cellfun(hvn, F_seed);
HV_draw = cellfun(hvn, F_draw);

row = @(nm,h) fprintf('%-24s n=%3d   HVn mean = %.4f   sd = %.4f\n', nm, numel(h), mean(h), std(h));
fprintf('\n');
row('Seed-only (Stage A/B)', HV_seed);
row('Driver-only (Stage C)', HV_draw);
fprintf('sd driver / sd seed = %.1f\n', std(HV_draw)/std(HV_seed));
save('HV_common.mat','ref','ideal','eta','box','HV_seed','HV_draw');
fprintf('Saved: HV_common.mat\n');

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
