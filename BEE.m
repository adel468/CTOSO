% BEE_Constrained.m – Bee Colony Optimization (with Deb’s Rule)
% ==== CONVERGENCE TRACE FIX (2025-05-14) ====
% Uses the ETOSO-style best-feasible-so-far mechanism.

function [best_obj_found, best_sol_found, convergence_trace, ...
          total_evals_used, final_violation] = ...
          BEE(I, D, lb, ub, max_FE, feas_tol, ps, seed)

rng(seed);

% ----------------------- parameters -----------------------
n   = ps;             m   = min(5,n);
e   = 2;              nep = 5;
nsp = 2;              ngh = 0.1;

VRmin = lb;  VRmax = ub;

% ----------------------- initialise -----------------------
pos = VRmin + rand(n, D) .* (VRmax - VRmin);
obj = NaN(n,1);  vio = NaN(n,1);

best_feasible_so_far = inf;                 % <-- NEW
total_evals_used     = 0;
convergence_trace    = inf(1, max_FE);      % <-- NEW

for i = 1:n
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

% best so far (unchanged)
[~, best_idx]   = min(obj + vio*1e6);
best_obj_found  = obj(best_idx);
best_sol_found  = pos(best_idx,:);
final_violation = vio(best_idx);

% ----------------------- main loop ------------------------
while total_evals_used < max_FE
    [~, idx]   = sort(obj + vio*1e6);
    selected   = pos(idx(1:m),:);
    sel_obj    = obj(idx(1:m));
    sel_vio    = vio(idx(1:m));

    % ----- elite sites -----
    for i = 1:min(e,m)
        for j = 1:nep
            if total_evals_used >= max_FE, break; end
            cand = selected(i,:) + ngh*randn(1,D);
            cand = max(min(cand,VRmax),VRmin);

            [f_new,g_new,h_new] = EngineeringBenchmarks(cand,I);
            vio_new = sum(abs(max(0,g_new))) + sum(abs(h_new));
            total_evals_used = total_evals_used + 1;

            % replacement (unchanged)
            if (vio_new<=feas_tol && sel_vio(i)<=feas_tol && f_new<sel_obj(i)) || ...
               (vio_new<=feas_tol && sel_vio(i)>feas_tol) || ...
               (vio_new<sel_vio(i) && vio_new>feas_tol && sel_vio(i)>feas_tol)
                selected(i,:) = cand;  sel_obj(i)=f_new; sel_vio(i)=vio_new;
            end

            % trace update
            if vio_new <= feas_tol
                best_feasible_so_far = min(best_feasible_so_far, f_new);
            end
            convergence_trace(total_evals_used) = best_feasible_so_far;
        end
    end

    % ----- non-elite sites -----
    for i = e+1:m
        for j = 1:nsp
            if total_evals_used >= max_FE, break; end
            cand = selected(i,:) + ngh*randn(1,D);
            cand = max(min(cand,VRmax),VRmin);

            [f_new,g_new,h_new] = EngineeringBenchmarks(cand,I);
            vio_new = sum(abs(max(0,g_new))) + sum(abs(h_new));
            total_evals_used = total_evals_used + 1;

            if (vio_new<=feas_tol && sel_vio(i)<=feas_tol && f_new<sel_obj(i)) || ...
               (vio_new<=feas_tol && sel_vio(i)>feas_tol) || ...
               (vio_new<sel_vio(i) && vio_new>feas_tol && sel_vio(i)>feas_tol)
                selected(i,:) = cand;  sel_obj(i)=f_new; sel_vio(i)=vio_new;
            end

            if vio_new <= feas_tol
                best_feasible_so_far = min(best_feasible_so_far, f_new);
            end
            convergence_trace(total_evals_used) = best_feasible_so_far;
        end
    end

    pos = selected;  obj = sel_obj;  vio = sel_vio;
end

if total_evals_used < max_FE
    convergence_trace(total_evals_used+1:end) = best_feasible_so_far;
end
end
