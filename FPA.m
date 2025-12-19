function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    FPA(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    % Flower Pollination Algorithm (FPA) for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator

    % Initialize parameters
    sfn = I;              % Problem identifier
    p = 0.8;              % Switch probability between global and local pollination

    % Initialize flower population and evaluate initial fitness
    pos = lb + rand(ps, D) .* (ub - lb);
    fitness = Inf(ps, 1); % Store fitness (objective for feasible, Inf for infeasible)
    objectives = Inf(ps, 1); % Store raw objective values
    violations = Inf(ps, 1); % Store constraint violation magnitudes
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

    % Initialize best solution found so far
    feasible_idx = find(violations <= feas_tol);
    infeasible_idx = find(violations > feas_tol);
    if ~isempty(feasible_idx)
        [~, best_feasible_local_idx] = min(objectives(feasible_idx));
        best_idx_overall = feasible_idx(best_feasible_local_idx);
    else
        [~, best_infeasible_local_idx] = min(violations(infeasible_idx));
        best_idx_overall = infeasible_idx(best_infeasible_local_idx);
    end
    best_sol_found = pos(best_idx_overall, :);
    best_obj_found = objectives(best_idx_overall);
    final_violation = violations(best_idx_overall);

    % --- Main Optimization Loop ---
    while total_evals < max_FE
        for i = 1:ps
            if total_evals >= max_FE, break; end
            % Pollination process (Global or Local)
            if rand < p
                % Global pollination using Levy flight
                L = levy_flight(D);
                new_pos = pos(i, :) + L .* (best_sol_found - pos(i, :));
            else
                % Local pollination
                j = randi(ps);
                k = randi(ps);
                while j == i, j = randi(ps); end
                while k == i || k == j, k = randi(ps); end
                new_pos = pos(i, :) + rand * (pos(j, :) - pos(k, :));
            end
            % Ensure the new position is within bounds
            new_pos = max(min(new_pos, ub), lb);

            % Evaluate new solution
            [new_f, new_g, new_h] = EngineeringBenchmarks(new_pos, I);
            total_evals = total_evals + 1;
            new_violation_g = sum(max(0, new_g).^2);
            new_violation_h = sum(abs(new_h).^2);
            new_violation = sqrt(new_violation_g + new_violation_h);

            is_feasible_new = (new_violation <= feas_tol);
            is_feasible_current = (violations(i) <= feas_tol);

            % Selection using Deb's Rules
            if is_feasible_new && is_feasible_current
                if new_f < objectives(i)
                    pos(i, :) = new_pos;
                    objectives(i) = new_f;
                    violations(i) = new_violation;
                    % Update best feasible objective
                    if new_f < best_feasible_objective_so_far
                        best_feasible_objective_so_far = new_f;
                    end
                end
            elseif is_feasible_new && ~is_feasible_current
                pos(i, :) = new_pos;
                objectives(i) = new_f;
                violations(i) = new_violation;
                % Update best feasible objective
                if new_f < best_feasible_objective_so_far
                    best_feasible_objective_so_far = new_f;
                end
            elseif ~is_feasible_new && ~is_feasible_current
                if new_violation < violations(i)
                    pos(i, :) = new_pos;
                    objectives(i) = new_f;
                    violations(i) = new_violation;
                end
            end

            % Update convergence trace
            convergence_trace(total_evals) = best_feasible_objective_so_far;

            % Update global best (using Deb's rules)
            is_feasible_best = (final_violation <= feas_tol);
            if is_feasible_new && is_feasible_best
                if new_f < best_obj_found
                    best_obj_found = new_f;
                    best_sol_found = new_pos;
                    final_violation = new_violation;
                end
            elseif is_feasible_new && ~is_feasible_best
                best_obj_found = new_f;
                best_sol_found = new_pos;
                final_violation = new_violation;
            elseif ~is_feasible_new && ~is_feasible_best
                if new_violation < final_violation
                    best_obj_found = new_f;
                    best_sol_found = new_pos;
                    final_violation = new_violation;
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

function L = levy_flight(D)
    % Levy flight calculation
    beta = 1.5;
    sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
            (gamma((1 + beta) / 2) * beta * 2^((beta - 1) / 2)))^(1 / beta);
    u = randn(1, D) * sigma;
    v = randn(1, D);
    L = u ./ abs(v).^(1 / beta);
end