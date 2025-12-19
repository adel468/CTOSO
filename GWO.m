function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    GWO(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    % Grey Wolf Optimizer (GWO) for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator

    % Initialize parameters
    pop_size = ps;                    % Population size

    % Initialize grey wolf pack and evaluate initial fitness
    pos = lb + rand(pop_size, D) .* (ub - lb);
    fitness = Inf(pop_size, 1);       % Store fitness (objective for feasible, Inf for infeasible)
    objectives = Inf(pop_size, 1);    % Store raw objective values
    violations = Inf(pop_size, 1);    % Store constraint violation magnitudes
    best_feasible_objective_so_far = Inf;

    convergence_trace = NaN(1, max_FE); % Track best feasible objective (NaN initialized)
    total_evals = 0;

    for i = 1:pop_size
        if total_evals >= max_FE, break; end
        [f_i, g_i, h_i] = EngineeringBenchmarks(pos(i, :), I);
        total_evals = total_evals + 1;
        objectives(i) = f_i;
        violation_g = sum(abs(max(0, g_i)));
        violation_h = sum(abs(h_i));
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

    % Determine initial alpha, beta, and delta wolves (based on Deb's rules)
    sorted_indices = sort_population(objectives, violations, feas_tol);
    alpha_idx = sorted_indices(1);
    beta_idx = sorted_indices(2);
    delta_idx = sorted_indices(3);

    alpha_pos = pos(alpha_idx, :);
    alpha_objective = objectives(alpha_idx);
    alpha_violation = violations(alpha_idx);

    beta_pos = pos(beta_idx, :);
    beta_objective = objectives(beta_idx);
    beta_violation = violations(beta_idx);

    delta_pos = pos(delta_idx, :);
    delta_objective = objectives(delta_idx);
    delta_violation = violations(delta_idx);

    best_sol_found = alpha_pos;
    best_obj_found = alpha_objective;
    final_violation = alpha_violation;

    % --- Main Optimization Loop ---
    while total_evals < max_FE
        a = 2 * (1 - total_evals / max_FE); % Update parameter `a` linearly
        new_pos = pos; % Initialize new positions matrix
        for i = 1:pop_size
            if total_evals >= max_FE, break; end
            % Calculate position updates relative to alpha, beta, and delta
            for j = 1:D
                r1 = rand; r2 = rand;
                A1 = 2 * a * r1 - a;
                C1 = 2 * r2;
                D_alpha = abs(C1 * alpha_pos(j) - pos(i, j));
                X1 = alpha_pos(j) - A1 * D_alpha;

                r1 = rand; r2 = rand;
                A2 = 2 * a * r1 - a;
                C2 = 2 * r2;
                D_beta = abs(C2 * beta_pos(j) - pos(i, j));
                X2 = beta_pos(j) - A2 * D_beta;

                r1 = rand; r2 = rand;
                A3 = 2 * a * r1 - a;
                C3 = 2 * r2;
                D_delta = abs(C3 * delta_pos(j) - pos(i, j));
                X3 = delta_pos(j) - A3 * D_delta;

                % New position calculation
                new_pos(i, j) = (X1 + X2 + X3) / 3;
            end
            % Ensure the new position is within bounds
            new_pos(i, :) = max(min(new_pos(i, :), ub), lb);

            % Evaluate new position
            [new_f, new_g, new_h] = EngineeringBenchmarks(new_pos(i, :), I);
            total_evals = total_evals + 1;
            new_violation_g = sum(abs(max(0, new_g)));
            new_violation_h = sum(abs(new_h));
            new_violation = sqrt(new_violation_g + new_violation_h);

            is_feasible_new = (new_violation <= feas_tol);
            is_feasible_current = (violations(i) <= feas_tol);

            % Selection using Deb's Rules
            if is_feasible_new && is_feasible_current
                if new_f < objectives(i)
                    pos(i, :) = new_pos(i, :);
                    objectives(i) = new_f;
                    violations(i) = new_violation;
                    % Update best feasible objective
                    if new_f < best_feasible_objective_so_far
                        best_feasible_objective_so_far = new_f;
                    end
                end
            elseif is_feasible_new && ~is_feasible_current
                pos(i, :) = new_pos(i, :);
                objectives(i) = new_f;
                violations(i) = new_violation;
                % Update best feasible objective
                if new_f < best_feasible_objective_so_far
                    best_feasible_objective_so_far = new_f;
                end
            elseif ~is_feasible_new && ~is_feasible_current
                if new_violation < violations(i)
                    pos(i, :) = new_pos(i, :);
                    objectives(i) = new_f;
                    violations(i) = new_violation;
                end
            end

            % Update convergence trace
            convergence_trace(total_evals) = best_feasible_objective_so_far;

            % Update alpha, beta, and delta wolves (based on Deb's rules)
            sorted_indices = sort_population(objectives, violations, feas_tol);
            alpha_idx = sorted_indices(1);
            beta_idx = sorted_indices(2);
            delta_idx = sorted_indices(3);

            alpha_pos = pos(alpha_idx, :);
            alpha_objective = objectives(alpha_idx);
            alpha_violation = violations(alpha_idx);

            beta_pos = pos(beta_idx, :);
            beta_objective = objectives(beta_idx);
            beta_violation = violations(beta_idx);

            delta_pos = pos(delta_idx, :);
            delta_objective = objectives(delta_idx);
            delta_violation = violations(delta_idx);

            % Update best solution found
            is_feasible_alpha = (alpha_violation <= feas_tol);
            if is_feasible_alpha
                if alpha_objective < best_obj_found || final_violation > feas_tol
                    best_obj_found = alpha_objective;
                    best_sol_found = alpha_pos;
                    final_violation = alpha_violation;
                end
            elseif final_violation > feas_tol
                if alpha_violation < final_violation
                    best_obj_found = alpha_objective;
                    best_sol_found = alpha_pos;
                    final_violation = alpha_violation;
                end
            end
        end
        if total_evals >= max_FE, break; end
    end

    % --- Finalize Convergence Trace ---
    % Fill remaining entries with the last valid value
    last_valid_index = find(~isnan(convergence_trace), 1, 'last');
    if ~isempty(last_valid_index)
        convergence_trace(last_valid_index + 1:end) = convergence_trace(last_valid_index);
    else
        convergence_trace = NaN(1, max_FE);
    end

    % Ensure the convergence_trace has exactly max_FE entries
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
    total_evals_used = total_evals;
end

function sorted_indices = sort_population(objectives, violations, feas_tol)
    % Sort population based on Deb's feasibility rules
    num_individuals = length(objectives);
    comparison_values = zeros(num_individuals, 1);

    for i = 1:num_individuals
        if violations(i) <= feas_tol
            comparison_values(i) = objectives(i);
        else
            comparison_values(i) = Inf; % Treat infeasible as having infinite objective
        end
    end

    [~, sorted_indices] = sort(comparison_values);

    % Refine sorting for infeasible solutions based on violation
    infeasible_indices = find(violations(sorted_indices) > feas_tol);
    if ~isempty(infeasible_indices)
        infeasible_subset_indices = sorted_indices(infeasible_indices);
        [~, order] = sort(violations(infeasible_subset_indices));
        sorted_indices(infeasible_indices) = infeasible_subset_indices(order);
    end
end