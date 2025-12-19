% ===================== CSA FIXED =====================
function [best_obj, best_sol, convergence_trace, total_evals, final_vio] = CSA(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    rng(seed);

    convergence_trace = NaN(1, max_FE);
    total_evals = 0;
    best_feasible_so_far = Inf;

    % === Initial Population ===
    pos = repmat(lb, ps, 1) + rand(ps, D) .* (repmat(ub - lb, ps, 1));
    memory = pos;
    [obj, vio] = evaluate(pos);
    total_evals = total_evals + ps;

    for i = 1:ps
        if vio(i) <= feas_tol && obj(i) < best_feasible_so_far
            best_feasible_so_far = obj(i);
        end
        if total_evals - ps + i <= max_FE
            convergence_trace(total_evals - ps + i) = best_feasible_so_far;
        end
    end

    [best_obj, best_idx] = min(obj + 1e6 * (vio > feas_tol));
    best_sol = pos(best_idx, :);
    final_vio = vio(best_idx);

    while total_evals < max_FE
        new_pos = pos;
        for i = 1:ps
            if rand < 0.1
                new_pos(i,:) = pos(i,:) + 2 * rand(1,D) .* (memory(i,:) - pos(i,:));
            else
                j = randi(ps); while j == i, j = randi(ps); end
                new_pos(i,:) = pos(i,:) + 2 * rand(1,D) .* (memory(j,:) - pos(i,:));
            end
            new_pos(i,:) = min(max(new_pos(i,:), lb), ub);
        end

        [new_obj, new_vio] = evaluate(new_pos);

        for i = 1:ps
            total_evals = total_evals + 1;
            if (new_vio(i) <= feas_tol && vio(i) <= feas_tol && new_obj(i) < obj(i)) || ...
               (new_vio(i) <= feas_tol && vio(i) > feas_tol) || ...
               (new_vio(i) < vio(i) && new_vio(i) > feas_tol && vio(i) > feas_tol)
                pos(i,:) = new_pos(i,:);
                obj(i)   = new_obj(i);
                vio(i)   = new_vio(i);
            end

            if vio(i) <= feas_tol && obj(i) < best_feasible_so_far
                best_feasible_so_far = obj(i);
            end

            if total_evals <= max_FE
                convergence_trace(total_evals) = best_feasible_so_far;
            end
        end

        for i = 1:ps
            [mem_obj, g, h] = EngineeringBenchmarks(memory(i,:), I);
            mem_vio = sum(max(0, g).^2) + sum(h.^2);
            if (vio(i) <= feas_tol && mem_vio > feas_tol) || ...
               (vio(i) <= feas_tol && mem_vio <= feas_tol && obj(i) < mem_obj) || ...
               (vio(i) > feas_tol && mem_vio > feas_tol && vio(i) < mem_vio)
                memory(i,:) = pos(i,:);
            end
        end

        [gen_best_obj, gen_best_idx] = min(obj + 1e6 * (vio > feas_tol));
        if gen_best_obj < best_obj + 1e6 * (final_vio > feas_tol)
            best_obj   = obj(gen_best_idx);
            best_sol   = pos(gen_best_idx, :);
            final_vio  = vio(gen_best_idx);
        end
    end

    if total_evals < max_FE && best_feasible_so_far < Inf
        convergence_trace(total_evals+1:end) = best_feasible_so_far;
    end

    function [f, v] = evaluate(X)
        n = size(X, 1);
        f = zeros(n,1);
        v = zeros(n,1);
        for j = 1:n
            [f_temp, g, h] = EngineeringBenchmarks(X(j,:), I);
            f(j) = f_temp;
            v(j) = sum(max(0, g).^2) + sum(h.^2);
        end
    end
end


% ===================== EHO FIXED =====================
function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    EHO(I, D, lb, ub, max_FE, feas_tol, ps, seed)

rng(seed);
VRmin = lb; VRmax = ub;
pos = repmat(VRmin, ps, 1) + rand(ps, D) .* (repmat(VRmax - VRmin, ps, 1));
obj = NaN(ps, 1); vio = NaN(ps, 1);
best_feasible_so_far = Inf;

for i = 1:ps
    [f, g, h] = EngineeringBenchmarks(pos(i,:), I);
    obj(i) = f;
    vio(i) = sum(abs(max(0, g))) + sum(abs(h));
    if vio(i) <= feas_tol && f < best_feasible_so_far
        best_feasible_so_far = f;
    end
end

[best_obj_found, best_idx] = min(obj + vio .* 1e6);
best_sol_found = pos(best_idx,:);
final_violation = vio(best_idx);

convergence_trace = NaN(1, max_FE);
total_evals_used = ps;

for k = 1:total_evals_used
    convergence_trace(k) = best_feasible_so_far;
end

while total_evals_used < max_FE
    alpha = rand(); beta = rand();
    for i = 1:ps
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
        total_evals_used = total_evals_used + 1;

        if (candidate_vio < feas_tol && vio(i) < feas_tol && candidate_obj < obj(i)) || ...
           (candidate_vio < feas_tol && vio(i) >= feas_tol) || ...
           (candidate_vio < vio(i) && candidate_vio >= feas_tol && vio(i) >= feas_tol)
            if candidate_vio <= feas_tol && candidate_obj < best_feasible_so_far
                best_feasible_so_far = candidate_obj;
            end
            pos(i,:) = candidate;
            obj(i) = candidate_obj;
            vio(i) = candidate_vio;
        end

        [~, best_idx] = min(obj + vio .* 1e6);
        best_obj_found = obj(best_idx);
        best_sol_found = pos(best_idx,:);
        final_violation = vio(best_idx);

        if total_evals_used <= max_FE
            convergence_trace(total_evals_used) = best_feasible_so_far;
        end
        if total_evals_used >= max_FE
            break;
        end
    end
end

if total_evals_used < max_FE && best_feasible_so_far < Inf
    convergence_trace(total_evals_used+1:end) = best_feasible_so_far;
end

end
