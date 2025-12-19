% CTOSO_
% Clean simplified version of ETOSO for 1000 FEs (short runs)
% - No feasibility archive
% - No recovery mechanisms
% - No mutation clamp
% - Preserves original performance

function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    CTOSO(I, D, lb, ub, max_FE, feas_tol, ps, seed)

rng(seed);
if mod(ps, 2) ~= 0, ps = ps + 1; end  % Ensure even population

% --- Initialization ---
pos = lb + rand(ps, D) .* (ub - lb);
objectives = inf(ps, 1);
violations = inf(ps, 1);
convergence_trace = inf(1, max_FE);
total_evals = 0;
best_feasible_so_far = inf;

% --- Initial Evaluation ---
for i = 1:ps
    if total_evals >= max_FE, break; end
    [f, g, h] = EngineeringBenchmarks(pos(i,:), I);
    total_evals = total_evals + 1;
    vio = sqrt(sum(max(0,g).^2) + sum(h.^2));
    objectives(i) = f;
    violations(i) = vio;
    if vio <= feas_tol
        best_feasible_so_far = min(best_feasible_so_far, f);
    end
    convergence_trace(total_evals) = best_feasible_so_far;
end

% --- Identify Initial gbest ---
feas_idx = find(violations <= feas_tol);
if ~isempty(feas_idx)
    [~, idx] = min(objectives(feas_idx));
    gbest_idx = feas_idx(idx);
else
    [~, gbest_idx] = min(violations);
end

gbest_pos = pos(gbest_idx, :);
gbest_obj = objectives(gbest_idx);
gbest_vio = violations(gbest_idx);

% --- Split Teams ---
exploiters = 1:(ps/2);
explorers = (ps/2 + 1):ps;

% --- Main Loop ---
while total_evals < max_FE
    spiralConstant = -1 * (1 - (total_evals / max_FE));

    % --- Exploiters: MFO-style Spiral ---
    for j = exploiters
        if total_evals >= max_FE, break; end
        for d = 1:D
            dist = abs(gbest_pos(d) - pos(j,d));
            t = 2 * rand - 1;
            pos(j,d) = max(min(dist * exp(spiralConstant * t) * cos(2*pi*t) + gbest_pos(d), ub(d)), lb(d));
        end
        [f, g, h] = EngineeringBenchmarks(pos(j,:), I);
        total_evals = total_evals + 1;
        vio = sqrt(sum(max(0,g).^2) + sum(h.^2));
        objectives(j) = f; violations(j) = vio;
        if vio <= feas_tol && f < best_feasible_so_far
            best_feasible_so_far = f;
        end
        convergence_trace(total_evals) = best_feasible_so_far;

        % gbest Update
        if (vio <= feas_tol && gbest_vio <= feas_tol && f < gbest_obj) || ...
           (vio <= feas_tol && gbest_vio > feas_tol) || ...
           (vio > feas_tol && gbest_vio > feas_tol && vio < gbest_vio)
            gbest_pos = pos(j,:);
            gbest_obj = f;
            gbest_vio = vio;
        end
    end

    % --- Explorers: ETOSO-style Neighbor Move ---
    for j = explorers
        if total_evals >= max_FE, break; end
        prev = explorers(end) * (j == explorers(1)) + (j - 1) * (j ~= explorers(1));
        next = explorers(1) * (j == explorers(end)) + (j + 1) * (j ~= explorers(end));
        neighbors = [pos(prev,:); pos(j,:); pos(next,:)];
        objs = [objectives(prev); objectives(j); objectives(next)];
        vios = [violations(prev); violations(j); violations(next)];
        [~, bidx] = min(objs + 1e6 * (vios > feas_tol));
        nbest = neighbors(bidx,:);

        w = abs(gbest_obj) / (1 + max(abs(objectives(explorers))));
        mv = w * rand(1,D) .* (nbest - pos(j,:));
        pos(j,:) = max(min(pos(j,:) + mv, ub), lb);

        [f, g, h] = EngineeringBenchmarks(pos(j,:), I);
        total_evals = total_evals + 1;
        vio = sqrt(sum(max(0,g).^2) + sum(h.^2));
        objectives(j) = f; violations(j) = vio;
        if vio <= feas_tol && f < best_feasible_so_far
            best_feasible_so_far = f;
        end
        convergence_trace(total_evals) = best_feasible_so_far;

        if (vio <= feas_tol && gbest_vio <= feas_tol && f < gbest_obj) || ...
           (vio <= feas_tol && gbest_vio > feas_tol) || ...
           (vio > feas_tol && gbest_vio > feas_tol && vio < gbest_vio)
            gbest_pos = pos(j,:);
            gbest_obj = f;
            gbest_vio = vio;
        end
    end
end

% --- Final Outputs ---
best_obj_found = gbest_obj;
best_sol_found = gbest_pos;
final_violation = gbest_vio;
total_evals_used = total_evals;

if total_evals < max_FE
    convergence_trace(total_evals+1:end) = best_feasible_so_far;
end

end