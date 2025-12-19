% BOA_Constrained.m – Butterfly Optimization Algorithm (with Deb’s Rule)
% ==== CONVERGENCE TRACE FIX (2025-05-14) ====
% Uses the ETOSO-style best-feasible-so-far mechanism.

function [best_obj_found, best_sol_found, convergence_trace, ...
          total_evals_used, final_violation] = ...
          BOA(I, D, lb, ub, max_FE, feas_tol, ps, seed)

rng(seed);

% ----------------------- parameters -----------------------
c = 0.01;  a = 0.1;  p = 0.8;

VRmin = lb;  VRmax = ub;

% ----------------------- initialise -----------------------
pos = VRmin + rand(ps, D) .* (VRmax - VRmin);
obj = NaN(ps,1);  vio = NaN(ps,1);

best_feasible_so_far = inf;             % <-- NEW
total_evals_used     = 0;
convergence_trace    = inf(1, max_FE);  % <-- NEW

for i = 1:ps
    if total_evals_used >= max_FE, break; end
    [f, g, h] = EngineeringBenchmarks(pos(i,:), I);
    total_evals_used = total_evals_used + 1;
    obj(i) = f;
    vio(i) = sum(abs(max(0,g))) + sum(abs(h));
    if vio(i) <= feas_tol
        best_feasible_so_far = min(best_feasible_so_far, f);
    end
    convergence_trace(total_evals_used) = best_feasible_so_far;  % <-- NEW
end

[~, best_idx]   = min(obj + vio * 1e6);
best_obj_found  = obj(best_idx);
best_sol_found  = pos(best_idx,:);
final_violation = vio(best_idx);

% ----------------------- main loop ------------------------
while total_evals_used < max_FE
    for i = 1:ps
        if total_evals_used >= max_FE, break; end

        f_i = c * abs(obj(i))^a;
        if rand < p
            cand = best_sol_found + f_i * (rand(1,D)-0.5) .* (VRmax-VRmin);
        else
            j = randi(ps);  while j==i, j=randi(ps); end
            cand = pos(j,:) + f_i * (rand(1,D)-0.5) .* (VRmax-VRmin);
        end
        cand = max(min(cand, VRmax), VRmin);

        [f_new, g_new, h_new] = EngineeringBenchmarks(cand, I);
        vio_new = sum(abs(max(0,g_new))) + sum(abs(h_new));
        total_evals_used = total_evals_used + 1;

        % replacement rules (unchanged)
        if (vio_new<=feas_tol && vio(i)<=feas_tol && f_new<obj(i)) || ...
           (vio_new<=feas_tol && vio(i)>feas_tol) || ...
           (vio_new<vio(i)   && vio_new>feas_tol && vio(i)>feas_tol)
            pos(i,:) = cand;  obj(i) = f_new;  vio(i) = vio_new;
        end

        % update global best (unchanged)
        [~, best_idx]   = min(obj + vio*1e6);
        best_obj_found  = obj(best_idx);
        best_sol_found  = pos(best_idx,:);
        final_violation = vio(best_idx);

        % ---------- ETOSO-style trace update ----------
        if vio_new <= feas_tol
            best_feasible_so_far = min(best_feasible_so_far, f_new);
        end
        convergence_trace(total_evals_used) = best_feasible_so_far;
    end
end

% pad remaining cells (if any)
if total_evals_used < max_FE
    convergence_trace(total_evals_used+1:end) = best_feasible_so_far;
end
end
