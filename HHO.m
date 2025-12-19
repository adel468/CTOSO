function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    HHO(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    % Harris Hawks Optimization (HHO) for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator

    % Initialize hawk population and evaluate initial fitness
    pos = lb + rand(ps, D) .* (ub - lb);
    fitness = Inf(ps, 1);       % Store fitness (objective for feasible, Inf for infeasible)
    objectives = Inf(ps, 1);    % Store raw objective values
    violations = Inf(ps, 1);    % Store constraint violation magnitudes
    best_feasible_objective_so_far = Inf;

    convergence_trace = NaN(1, max_FE); % Track best feasible objective (NaN initialized)
    total_evals = 0;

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

    % Determine initial best position (using Deb's rules)
    sorted_indices = sort_population(objectives, violations, feas_tol);
    best_idx = sorted_indices(1);
    best_pos = pos(best_idx, :);
    best_objective = objectives(best_idx);
    best_violation = violations(best_idx);

    best_sol_found = best_pos;
    best_obj_found = best_objective;
    final_violation = best_violation;

    % --- Main Optimization Loop ---
    while total_evals < max_FE
        E0 = 2 * rand() - 1;                    % Initial energy
        E = 2 * E0 * (1 - total_evals / max_FE); % Decreasing energy
        new_pos = pos; % Initialize new positions matrix
        for i = 1:ps
            if total_evals >= max_FE, break; end
            r = rand();
            if abs(E) >= 1
                % Exploration phase
                if r < 0.5
                    % Random exploration
                    rand_hawk = randi(ps);
                    new_pos(i, :) = pos(rand_hawk, :) - rand() * abs(pos(rand_hawk, :) - 2 * rand() * pos(i, :));
                else
                    % Exploiting the best
                    new_pos(i, :) = best_pos - rand() * abs(best_pos - pos(i, :));
                end
            else
                % Exploitation phase
                q = rand();
                if q < 0.5 && abs(E) < 0.5
                    % Soft besiege
                    new_pos(i, :) = best_pos - E * abs(best_pos - pos(i, :));
                elseif q >= 0.5 && abs(E) >= 0.5
                    % Hard besiege
                    new_pos(i, :) = best_pos - E * abs(best_pos - mean(pos));
                else
                    % Rapid dives
                    X_rand = lb + rand(1, D) .* (ub - lb);
                    if r < 0.5
                        new_pos(i, :) = X_rand + E * abs(E * best_pos - X_rand);
                    else
                        new_pos(i, :) = X_rand - E * abs(E * best_pos - X_rand);
                    end
                end
            end
            % Ensure the new position is within bounds
            new_pos(i, :) = max(min(new_pos(i, :), ub), lb);

            % Evaluate new position
            [new_f, new_g, new_h] = EngineeringBenchmarks(new_pos(i, :), I);
            total_evals = total_evals + 1;
            new_violation_g = sum(max(0, new_g).^2);
            new_violation_h = sum(abs(new_h).^2);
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

            % Update global best (using Deb's rules)
            is_feasible_best = (best_violation <= feas_tol);
            if is_feasible_new && is_feasible_best
                if new_f < best_objective
                    best_objective = new_f;
                    best_pos = new_pos(i, :);
                    best_violation = new_violation;
                end
            elseif is_feasible_new && ~is_feasible_best
                best_objective = new_f;
                best_pos = new_pos(i, :);
                best_violation = new_violation;
            elseif ~is_feasible_new && ~is_feasible_best
                if new_violation < best_violation
                    best_objective = new_f;
                    best_pos = new_pos(i, :);
                    best_violation = new_violation;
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
    best_obj_found = best_objective;
    best_sol_found = best_pos;
    final_violation = best_violation;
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