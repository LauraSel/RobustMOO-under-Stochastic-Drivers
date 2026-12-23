% MAKE_REF.m — creates a fixed reference for HV (MIN) starting from B or A
clear; clc;

Fall = [];
src  = '';

% 1)STEP_B_outputs.mat 
if exist('STEP_B_outputs.mat','file')==2
    S = load('STEP_B_outputs.mat','F_runs');
    if isfield(S,'F_runs') && ~isempty(S.F_runs)
        Fall = vertcat(S.F_runs{:}); src = 'STEP_B_outputs.mat : vertcat(F_runs{:})';
    end
end

% STEP_A_outputs.mat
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
    error('Nessun set di punti trovato. Esegui almeno lo STEP A per avere FS o F_runs.');
end

% (Optional) robustness: remove NaN/Inf and re-filter global 
Fall = Fall(~any(~isfinite(Fall),2),:);

% ---- Reference fisso (MIN) ----
margin = 0.10;                          % 10 per cent of the range of each target
Fmax   = max(Fall,[],1);                % approximate nadir (MIN)
Fmin   = min(Fall,[],1);                % approximate ideal
ref_global = Fmax + margin*(Fmax - Fmin);

% Check
viol = any((ref_global - Fall) <= 0, 'all');
fprintf('Source: %s\n', src);
fprintf('REF = [%.6g  %.6g  %.6g]\n', ref_global);
if viol
    warning('Alcuni punti toccano/superano il reference: valuta margin > %.2f.', margin);
end

ideal_global = Fmin;                                
save('REF_global.mat','ref_global','ideal_global');
fprintf('Salvato: REF_global.mat\n');

% ===== helper =====
function m = pf_min(F)
    n=size(F,1); m=true(n,1);
    for i=1:n
        if ~m(i), continue; end
        Fi=F(i,:);
        for j=1:n
            if j==i || ~m(j), continue; end
            Fj=F(j,:);
            if all(Fj<=Fi) && any(Fj<Fi)
                m(i)=false; break;
            end
        end
    end
end

