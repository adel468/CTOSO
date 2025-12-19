function [best_obj_found, best_sol_found, convergence_trace, total_evals_used, final_violation] = ...
    MFO(I, D, lb, ub, max_FE, feas_tol, ps, seed)
    % Moth-Flame Optimization (MFO) Algorithm for Constrained Problems
    % Modified to use Deb's rules for constraint handling and accept a random seed.

    rng(seed); % Initialize random number generator

    % Initialize parameters
    populationSize = ps;                % Number of moths (population size)
    spiralConstant = -1;                % Constant for defining the spiral shape

    % Initialize moth population positions and calculate initial fitness
    positions = lb + rand(populationSize, D) .* (ub - lb);
    fitness = Inf(populationSize, 1);   % Store fitness (objective for feasible, Inf for infeasible)
    objectives = Inf(populationSize, 1);% Store raw objective values
    violations = Inf(populationSize, 1);% Store constraint violation magnitudes
    best_feasible_objective_so_far = Inf;

    convergence_trace = NaN(1, max_FE); % Track best feasible objective (NaN initialized)
    total_evals = 0;

    for i = 1:populationSize
        if total_evals >= max_FE, break; end

        [f_i, g_i, h_i] = EngineeringBenchmarks(positions(i, :), I);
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

        % Update convergence trace
        convergence_trace(total_evals) = best_feasible_objective_so_far;
    end

    % Determine initial best position (using Deb's rules)
    sorted_indices = sort_population(objectives, violations, feas_tol);
    bestIdx = sorted_indices(1);
    bestPosition = positions(bestIdx, :);
    bestObjective = objectives(bestIdx);
    bestViolation = violations(bestIdx);

    best_sol_found = bestPosition;
    best_obj_found = bestObjective;
    final_violation = bestViolation;

    % --- Main Optimization Loop ---
    while total_evals < max_FE
        flameCount = round(populationSize - (total_evals / max_FE) * (populationSize - 1));
        % Update positions of each moth
        new_positions = positions;
        for moth = 1:populationSize
            if total_evals >= max_FE, break; end

            for dim = 1:D
                % Calculate new position using a logarithmic spiral
                distanceToFlame = abs(bestPosition(dim) - positions(moth, dim));
                spiralFactor = (2 * rand - 1);
                newPosition = distanceToFlame * exp(spiralConstant * spiralFactor) * cos(spiralFactor * 2 * pi) + bestPosition(dim);
                % Ensure the new position is within bounds
                new_positions(moth, dim) = max(min(newPosition, ub(dim)), lb(dim));
            end

            % Evaluate the new position
            [new_f, new_g, new_h] = EngineeringBenchmarks(new_positions(moth, :), I);
            total_evals = total_evals + 1;
            new_violation_g = sum(max(0, new_g).^2);
            new_violation_h = sum(abs(new_h).^2);
            new_violation = sqrt(new_violation_g + new_violation_h);

            is_feasible_new = (new_violation <= feas_tol);
            is_feasible_current = (violations(moth) <= feas_tol);

            % Selection using Deb's Rules
            if is_feasible_new && is_feasible_current
                if new_f < objectives(moth)
                    positions(moth, :) = new_positions(moth, :);
                    objectives(moth) = new_f;
                    violations(moth) = new_violation;
                    % Update best feasible objective
                    if new_f < best_feasible_objective_so_far
                        best_feasible_objective_so_far = new_f;
                    end
                end
            elseif is_feasible_new && ~is_feasible_current
                positions(moth, :) = new_positions(moth, :);
                objectives(moth) = new_f;
                violations(moth) = new_violation;
                % Update best feasible objective
                if new_f < best_feasible_objective_so_far
                    best_feasible_objective_so_far = new_f;
                end
            elseif ~is_feasible_new && ~is_feasible_current
                if new_violation < violations(moth)
                    positions(moth, :) = new_positions(moth, :);
                    objectives(moth) = new_f;
                    violations(moth) = new_violation;
                end
            end

            % Update convergence trace
            if ~isnan(best_feasible_objective_so_far)
                convergence_trace(total_evals) = best_feasible_objective_so_far;
            else
                convergence_trace(total_evals) = NaN;
            end

            % Update global best (using Deb's rules)
            is_feasible_best = (bestViolation <= feas_tol);
            if is_feasible_new && is_feasible_best
                if new_f < bestObjective
                    bestObjective = new_f;
                    bestPosition = new_positions(moth, :);
                    bestViolation = new_violation;
                end
            elseif is_feasible_new && ~is_feasible_best
                bestObjective = new_f;
                bestPosition = new_positions(moth, :);
                bestViolation = new_violation;
            elseif ~is_feasible_new && ~is_feasible_best
                if new_violation < bestViolation
                    bestObjective = new_f;
                    bestPosition = new_positions(moth, :);
                    bestViolation = new_violation;
                end
            end
        end
        % Sort moths based on fitness to determine flames for the next epoch (using Deb's rules)
        sorted_indices = sort_population(objectives, violations, feas_tol);
        flames = positions(sorted_indices(1:flameCount), :);
        if total_evals >= max_FE
            break;
        end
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
    best_obj_found = bestObjective;
    best_sol_found = bestPosition;
    total_evals_used = total_evals;
    final_violation = bestViolation;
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