function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    EHO(I, D, lb, ub, max_FE, feas_tol, ps, seed)

rng(seed);

VRmin = lb;
VRmax = ub;

pos = repmat(VRmin, ps, 1) + rand(ps, D) .* (repmat(VRmax - VRmin, ps, 1));
obj = NaN(ps, 1);
vio = NaN(ps, 1);
best_feasible_so_far = Inf;

% Initial evaluation
total_evals_used = 0;
convergence_trace = NaN(1, max_FE);

for i = 1:ps
    if total_evals_used >= max_FE, break; end
    [f, g, h] = EngineeringBenchmarks(pos(i,:), I);
    obj(i) = f;
    vio(i) = sum(abs(max(0, g))) + sum(abs(h));
    if vio(i) <= feas_tol && f < best_feasible_so_far
        best_feasible_so_far = f;
    end
    total_evals_used = total_evals_used + 1;
    convergence_trace(total_evals_used) = best_feasible_so_far;
end

[~, best_idx] = min(obj + vio .* 1e6);
best_obj_found = obj(best_idx);
best_sol_found = pos(best_idx,:);
final_violation = vio(best_idx);

% Main loop
while total_evals_used < max_FE
    alpha = rand();
    beta = rand();

    for i = 1:ps
        if total_evals_used >= max_FE, break; end

        if rand() < 0.5
            r_idx = randi(ps);
            candidate = pos(r_idx,:) + beta * (pos(r_idx,:) - pos(i,:));
        else
            candidate = pos(i,:) + alpha * (best_sol_found - pos(i,:));
        end
        candidate = max(min(candidate, VRmax), VRmin);

        [f_new, g_new, h_new] = EngineeringBenchmarks(candidate, I);
        candidate_obj = f_new;
        candidate_vio = sum(abs(max(0, g_new))) + sum(abs(h_new));

        % Deb's rules
        if (candidate_vio < feas_tol && vio(i) < feas_tol && candidate_obj < obj(i)) || ...
           (candidate_vio < feas_tol && vio(i) >= feas_tol) || ...
           (candidate_vio < vio(i) && candidate_vio >= feas_tol && vio(i) >= feas_tol)

            pos(i,:) = candidate;
            obj(i) = candidate_obj;
            vio(i) = candidate_vio;

            if candidate_vio <= feas_tol && candidate_obj < best_feasible_so_far
                best_feasible_so_far = candidate_obj;
            end
        end

        [~, best_idx] = min(obj + vio .* 1e6);
        best_obj_found = obj(best_idx);
        best_sol_found = pos(best_idx,:);
        final_violation = vio(best_idx);

        % ✅ Per-evaluation trace update
        total_evals_used = total_evals_used + 1;
        if total_evals_used <= max_FE
            convergence_trace(total_evals_used) = best_feasible_so_far;
        end
    end
end

% ✅ Fill remaining if early exit
if total_evals_used < max_FE
    convergence_trace(total_evals_used+1:end) = best_feasible_so_far;
end

end
