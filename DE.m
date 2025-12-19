function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    DE(I, D, lb, ub, max_fe, feas_tol, ps, seed)
    % Differential Evolution (DE) for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator

    % Initialize parameters
    pop_size = ps;  % Population size
    CR = 0.9;       % Crossover probability
    F = 0.8;        % Mutation factor

    % Initialize population and evaluate fitness
    pos = lb + rand(pop_size, D) .* (ub - lb);
    fitness = Inf(pop_size, 1);
    objectives = Inf(pop_size, 1);
    violations = Inf(pop_size, 1);
    best_feasible_objective_so_far = Inf;

    total_evals = 0;
    convergence_trace = NaN(1, max_fe); % Track best feasible objective (NaN initialized)

    for i = 1:pop_size
        if total_evals >= max_fe, break; end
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

    % Find initial best solution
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

    % --- Main DE Loop ---
    while total_evals < max_fe
        for i = 1:pop_size
            if total_evals >= max_fe, break; end
            % Mutation
            idxs = randperm(pop_size, 3);
            v = pos(idxs(1), :) + F * (pos(idxs(2), :) - pos(idxs(3), :));
            v = max(min(v, ub), lb); % Boundary control

            % Crossover
            cross_points = rand(1, D) < CR;
            if ~any(cross_points)
                cross_points(randi(D)) = true;
            end
            trial = pos(i, :);
            trial(cross_points) = v(cross_points);

            % Evaluate trial vector
            [trial_f, trial_g, trial_h] = EngineeringBenchmarks(trial, I);
            total_evals = total_evals + 1;
            trial_violation_g = sum(max(0, trial_g).^2);
            trial_violation_h = sum(abs(trial_h).^2);
            trial_violation = sqrt(trial_violation_g + trial_violation_h);
            is_feasible_trial = (trial_violation <= feas_tol);

            % Selection using Deb's Rules
            is_feasible_current = (violations(i) <= feas_tol);
            if is_feasible_trial && is_feasible_current
                if trial_f < objectives(i)
                    pos(i, :) = trial;
                    objectives(i) = trial_f;
                    violations(i) = trial_violation;
                    % Update best feasible objective
                    if trial_f < best_feasible_objective_so_far
                        best_feasible_objective_so_far = trial_f;
                    end
                end
            elseif is_feasible_trial && ~is_feasible_current
                pos(i, :) = trial;
                objectives(i) = trial_f;
                violations(i) = trial_violation;
                % Update best feasible objective
                if trial_f < best_feasible_objective_so_far
                    best_feasible_objective_so_far = trial_f;
                end
            elseif ~is_feasible_trial && ~is_feasible_current
                if trial_violation < violations(i)
                    pos(i, :) = trial;
                    objectives(i) = trial_f;
                    violations(i) = trial_violation;
                end
            end

            % Update convergence trace
            convergence_trace(total_evals) = best_feasible_objective_so_far;

            % Update global best (using Deb's rules)
            is_feasible_gbest = (gbest_violation <= feas_tol);
            if is_feasible_trial && is_feasible_gbest
                if trial_f < gbest_objective
                    gbest_pos = trial;
                    gbest_objective = trial_f;
                    gbest_violation = trial_violation;
                end
            elseif is_feasible_trial && ~is_feasible_gbest
                gbest_pos = trial;
                gbest_objective = trial_f;
                gbest_violation = trial_violation;
            elseif ~is_feasible_trial && ~is_feasible_gbest
                if trial_violation < gbest_violation
                    gbest_pos = trial;
                    gbest_objective = trial_f;
                    gbest_violation = trial_violation;
                end
            end
        end
        if total_evals >= max_fe, break; end
    end

    % --- Finalize Convergence Trace ---
    % Fill remaining entries with the last valid value
    last_valid_index = find(~isnan(convergence_trace), 1, 'last');
    if ~isempty(last_valid_index)
        convergence_trace(last_valid_index + 1:end) = convergence_trace(last_valid_index);
    else
        convergence_trace = NaN(1, max_fe);
    end

    % Ensure the convergence_trace has exactly max_fe entries
    if length(convergence_trace) > max_fe
        convergence_trace = convergence_trace(1:max_fe);
    elseif length(convergence_trace) < max_fe
        if ~isempty(convergence_trace)
            last_value = convergence_trace(end);
            convergence_trace(length(convergence_trace) + 1:max_fe) = last_value;
        else
            convergence_trace = NaN(1, max_fe);
        end
    end

    % Final output
    best_obj_found = gbest_objective;
    best_sol_found = gbest_pos;
    final_violation = gbest_violation;
    total_evals_used = total_evals;
end