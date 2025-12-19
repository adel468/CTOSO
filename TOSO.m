function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    TOSO(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    % TOSO_Constrained - Team Oriented Swarm Optimization for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator
    if mod(ps, 2) ~= 0
        ps = ps + 1; % Make population size even
    end
    n_mut = round((ps/2) * 0.1); % Percentage of worst explorers to be randomized (e.g., 10%)

    % Initialize positions and variables
    pos = lb + rand(ps, D) .* (ub - lb);
    fitness = Inf(ps, 1);
    objectives = Inf(ps, 1);
    violations = Inf(ps, 1);
    convergence_trace = NaN(1, max_FE); % Track best feasible objective (NaN initialized)
    total_evals = 0;
    best_feasible_objective_so_far = Inf;

    % Initial evaluation
    for i = 1:ps
        if total_evals >= max_FE, break; end
        [f_i, g_i, h_i] = EngineeringBenchmarks(pos(i, :), I);
        total_evals = total_evals + 1;
        objectives(i) = f_i;
        violation_g = sum(max(0, g_i).^2);
        violation_h = sum(abs(h_i).^2);
        violations(i) = sqrt(violation_g + violation_h);
        if violations(i) <= feas_tol
            fitness(i) = f_i;
            if f_i < best_feasible_objective_so_far
                best_feasible_objective_so_far = f_i;
            end
        else
            fitness(i) = Inf;
        end
        convergence_trace(total_evals) = best_feasible_objective_so_far;
    end

    % Determine initial best solution
    feasible_idx = find(violations <= feas_tol);
    infeasible_idx = find(violations > feas_tol);
    if ~isempty(feasible_idx)
        [~, best_feasible_local_idx] = min(objectives(feasible_idx));
        best_idx_overall = feasible_idx(best_feasible_local_idx);
    else
        [~, best_infeasible_local_idx] = min(violations(infeasible_idx));
        best_idx_overall = infeasible_idx(best_infeasible_local_idx);
    end
    gbest_pos = pos(best_idx_overall, :);
    gbest_objective = objectives(best_idx_overall);
    gbest_violation = violations(best_idx_overall);

    % Initialize personal bests
    pbest_pos = pos;
    pbest_fitness = fitness;
    pbest_objective = objectives;
    pbest_violation = violations;

    % Split into explorers and exploiters
    exploiters_idx = 1:ps/2;
    explorers_idx = (ps/2 + 1):ps;

    % Linear weight increment factors
    hhh = 1:ps/2;
    a1 = 0.996 / (ps - 2 + eps);
    a2 = 0.001;
    WI = a1 * (hhh - 1) + a2;

    % Main optimization loop
    while total_evals < max_FE
        current_exploiters_fitness = pbest_fitness(exploiters_idx);
        [~, sorted_exploiter_indices] = sort(current_exploiters_fitness);
        wnew = WI(sorted_exploiter_indices);
        updated_pos = pos;

        for jj = 1:ps/2
            if total_evals >= max_FE, break; end
            exploiter_global_idx = exploiters_idx(jj);
            explorer_global_idx = explorers_idx(jj);

            % Exploiter movement
            d = randi([1 D]);
            mv_xplt = wnew(jj) .* randn .* (ub(d) - lb(d));
            updated_pos(exploiter_global_idx, d) = gbest_pos(d) + mv_xplt;

            % Explorer neighbor selection
            prev_explorer_global_idx = explorers_idx(mod(jj - 2, ps/2) + 1);
            next_explorer_global_idx = explorers_idx(mod(jj, ps/2) + 1);
            neighbor_indices = [prev_explorer_global_idx, explorer_global_idx, next_explorer_global_idx];
            neighbor_fitness = pbest_fitness(neighbor_indices);
            [~, best_neighbor_local_idx] = min(neighbor_fitness);
            best_neighbor_global_idx = neighbor_indices(best_neighbor_local_idx);
            nbest_pos_current = pbest_pos(best_neighbor_global_idx, :);

            % Explorer movement
            w_xplr_num = abs(gbest_objective);
            w_xplr_den = 1 + max(abs(pbest_objective(explorers_idx)));
            w_xplr = w_xplr_num / (w_xplr_den + eps);
            mv_xplr = w_xplr .* rand(1, D) .* (nbest_pos_current - pos(explorer_global_idx, :));
            updated_pos(explorer_global_idx, :) = pos(explorer_global_idx, :) + mv_xplr;

            % Mutation for some worst explorers
            if jj > (ps/2 - n_mut)
                updated_pos(explorer_global_idx, :) = lb + rand(1, D) .* (ub - lb);
            end

            % Boundary enforcement
            updated_pos(exploiter_global_idx, :) = max(min(updated_pos(exploiter_global_idx, :), ub), lb);
            updated_pos(explorer_global_idx, :) = max(min(updated_pos(explorer_global_idx, :), ub), lb);
        end
        pos = updated_pos;

        % Evaluate new positions
        for k = 1:ps
            if total_evals >= max_FE, break; end
            [f_k, g_k, h_k] = EngineeringBenchmarks(pos(k, :), I);
            total_evals = total_evals + 1;
            objectives(k) = f_k;
            violation_g = sum(max(0, g_k).^2);
            violation_h = sum(abs(h_k).^2);
            violations(k) = sqrt(violation_g + violation_h);
            is_feasible_current = (violations(k) <= feas_tol);

            % Update convergence trace
            if is_feasible_current
                if f_k < best_feasible_objective_so_far
                    best_feasible_objective_so_far = f_k;
                end
            end
            convergence_trace(total_evals) = best_feasible_objective_so_far;

            % Update personal best
            is_feasible_pbest_k = (pbest_violation(k) <= feas_tol);
            if is_feasible_current && is_feasible_pbest_k
                if objectives(k) < pbest_objective(k)
                    pbest_pos(k, :) = pos(k, :);
                    pbest_objective(k) = objectives(k);
                    pbest_violation(k) = violations(k);
                    pbest_fitness(k) = objectives(k);
                end
            elseif is_feasible_current && ~is_feasible_pbest_k
                pbest_pos(k, :) = pos(k, :);
                pbest_objective(k) = objectives(k);
                pbest_violation(k) = violations(k);
                pbest_fitness(k) = objectives(k);
            elseif ~is_feasible_current && ~is_feasible_pbest_k
                if violations(k) < pbest_violation(k)
                    pbest_pos(k, :) = pos(k, :);
                    pbest_objective(k) = objectives(k);
                    pbest_violation(k) = violations(k);
                    pbest_fitness(k) = Inf;
                end
            end

            % Update global best
            is_feasible_gbest = (gbest_violation <= feas_tol);
            if is_feasible_current && is_feasible_gbest
                if objectives(k) < gbest_objective
                    gbest_pos = pos(k, :);
                    gbest_objective = objectives(k);
                    gbest_violation = violations(k);
                    gbest_fitness = objectives(k);
                end
            elseif is_feasible_current && ~is_feasible_gbest
                gbest_pos = pos(k, :);
                gbest_objective = objectives(k);
                gbest_violation = violations(k);
                gbest_fitness = objectives(k);
            elseif ~is_feasible_current && ~is_feasible_gbest
                if violations(k) < gbest_violation
                    gbest_pos = pos(k, :);
                    gbest_objective = objectives(k);
                    gbest_violation = violations(k);
                    gbest_fitness = Inf;
                end
            end
        end
        if total_evals >= max_FE, break; end
    end

    % Finalize convergence trace
    last_valid_index = find(~isnan(convergence_trace), 1, 'last');
    if ~isempty(last_valid_index)
        convergence_trace(last_valid_index + 1:end) = convergence_trace(last_valid_index);
    else
        convergence_trace = NaN(1, max_FE);
    end

    % Ensure convergence_trace has exactly max_FE entries
    if length(convergence_trace) > max_FE
        convergence_trace = convergence_trace(1:max_FE);
    elseif length(convergence_trace) < max_FE
        if ~isempty(convergence_trace)
            last_value = convergence_trace(end);
            convergence_trace(length(convergence_trace) + 1:max_FE) = last_value;
        else
            convergence_trace = NaN(1, max_FE);
        end
    end

    % Final output
    best_obj_found = gbest_objective;
    best_sol_found = gbest_pos;
    total_evals_used = total_evals;
    final_violation = gbest_violation;
end

function sorted_indices = sort_population(objectives, violations, feas_tol)
    num_individuals = length(objectives);
    comparison_values = zeros(num_individuals, 1);

    for i = 1:num_individuals
        if violations(i) <= feas_tol
            comparison_values(i) = objectives(i);
        else
            comparison_values(i) = Inf;
        end
    end

    [~, sorted_indices] = sort(comparison_values);

    infeasible_indices = find(violations(sorted_indices) > feas_tol);
    if ~isempty(infeasible_indices)
        infeasible_subset_indices = sorted_indices(infeasible_indices);
        [~, order] = sort(violations(infeasible_subset_indices));
        sorted_indices(infeasible_indices) = infeasible_subset_indices(order);
    end
end