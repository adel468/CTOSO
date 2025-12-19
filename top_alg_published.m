%=======================================================================
% MAIN_prog_TopAlgs.m
% Cleaned Version using only the Top 10 Selected Algorithms
% Adhering to GPT prompt specifications (2 Excel outputs only)
% Modified to include KnownBestObj in Metric Results
%=======================================================================

clear; close all; clc;
warning('on','MATLAB:legend:IgnoringExtraEntries');
format compact; format longE;
do_filtering = true;  % Set to false to skip filtering

% Main Parameters
plotfcn = 2;                 % 1=no plots, 2=convergence plots only, 3=extra plots
nr = 30;                     % Number of replications
ps = 100;                     % Population size
feasibility_tolerance = 1e-6; % Constraint tolerance
master_seed = 12345;
rng(master_seed);
% ✅ Ensure algorithm folder is on path
% alg_folder = 'C:\Users\ayhem\Dropbox\IUM\Research\CTOSO_ENG';
% if exist(alg_folder, 'dir') && ~contains(path, alg_folder)
%     addpath(alg_folder);
% end
%cd ..
% ✅ 1. Use Only the Top 10 Selected Algorithms
% Extracted from the filtered table based on "Selected in Top 10" column.
algorithms = { ...
    'CTOSO'     , ...
    'BEE'      , ... 
    'BOA'       , ...
    'CSA'       , ...
    'DE'        , ...
    'EHO'       , ...
    'FPA'       , ...
    'GWO'       , ...
    'MFO'       , ...
    'TLBO'      , ...
        };

engineeringProblemNames = { ...
    'Speed Reducer';
    'Tension/Compression Spring';
    'Pressure Vessel Design';
    'Welded Beam Design';
    'Himmelblau''s Beam';
    'Cantilever Beam';
    'Tubular Column';
    'Piston Lever Design';
    'Car Side Impact';
    'Corrugated Bulkhead';
     'Three-Bar Truss Design';
    'Reinforced Concrete Beam';
    %    'Design of Gear Train';

};

fc = numel(engineeringProblemNames);
num_algorithms = numel(algorithms);

% Preallocate arrays for storing results
best_feasible_obj = NaN(num_algorithms, fc);
avg_feasible_obj = NaN(num_algorithms, fc);
std_feasible_obj = NaN(num_algorithms, fc);
median_feasible_obj = NaN(num_algorithms, fc); % Keep for process_results internal use if needed
avg_speed = NaN(num_algorithms, fc);
feasibility_rate = NaN(num_algorithms, fc);
std_time = NaN(num_algorithms, fc);
all_run_convergence_data = cell(fc, num_algorithms); % Keep for plotting if plotfcn > 1
best_solutions = cell(num_algorithms, fc); % Keep for process_results internal use if needed
avg_constraint_violation = NaN(num_algorithms, fc); % Keep for process_results internal use if needed

knownBestValues = NaN(1, fc); % Initialize knownBestValues

% Main Optimization Loop
for n_func = 1:fc
    disp(['Optimizing Problem ', num2str(n_func), ': ', engineeringProblemNames{n_func}]);
    [D, lb, ub, knownOptimumValue, knownOptimumVector, max_fe] = EngineeringBenchmarks('get_details', n_func);

    if strcmpi(engineeringProblemNames{n_func}, 'Design of Gear Train')
        knownOptimumValue = 2.7009e-12; % Ensure this is handled if Gear Train is ever included
    end
    knownBestValues(n_func) = knownOptimumValue;

    for n_alg = 1:num_algorithms
        algoName = algorithms{n_alg};
        disp(['  Running Algorithm: ', algoName]);

        [run_obj, run_feas_obj, run_viol, run_sol, run_time, run_conv] = ...
            run_algorithm(algoName, n_func, D, lb, ub, max_fe, nr, feasibility_tolerance, master_seed, num_algorithms, n_alg, ps);

        % Use your original process_results function
        [best_val, avg_val, std_val, median_val, feas_rate_alg, avg_viol_alg, avg_time_alg, std_time_alg, best_solution_alg] = ...
            process_results(run_obj, run_feas_obj, run_viol, run_sol, run_time, feasibility_tolerance, D, knownOptimumValue, knownOptimumVector);

        best_feasible_obj(n_alg, n_func) = best_val;
        avg_feasible_obj(n_alg, n_func) = avg_val;
        std_feasible_obj(n_alg, n_func) = std_val;
        median_feasible_obj(n_alg, n_func) = median_val;
        avg_speed(n_alg, n_func) = avg_time_alg;
        feasibility_rate(n_alg, n_func) = feas_rate_alg;
        avg_constraint_violation(n_alg, n_func) = avg_viol_alg;

        all_run_convergence_data{n_func, n_alg} = run_conv; % Keep for plotting if plotfcn > 1

        best_solutions{n_alg, n_func} = best_solution_alg; % Keep for process_results internal use if needed

        std_time(n_alg, n_func) = std_time_alg;
    end

    % Plot convergence for problem n_func if enabled
    if plotfcn == 2
        plot_convergence_overall_best(engineeringProblemNames{n_func}, algorithms, all_run_convergence_data(n_func,:), max_fe, feasibility_tolerance);
    end
end

% ✅ 4. Generate Only Two Excel Files
% 📄 Metric_Results_TopAlgs_<timestamp>.xlsx
% 📄 Statistical_Results_TopAlgs_<timestamp>.xlsx

timestamp = datestr(now, 'yyyy-mm-dd_HHMMSS');  % Current timestamp

%% 📄 Metric_Results_TopAlgs_<timestamp>.xlsx
metric_filename = sprintf('Metric_Results_TopAlgs_%s.xlsx', timestamp);

% One sheet per function
for n_func = 1:fc
    sheetName = sanitize_sheet_name(engineeringProblemNames{n_func}); % ✅ 5. Safe Sheet Names

    % Each sheet contains: | Algorithm | KnownBestObj | BestFeasibleObj | AvgFeasibleObj | StdFeasibleObj | FeasibilityRate | AvgTime |
    rows = cell(num_algorithms, 7); % 7 columns as specified (added KnownBestObj)

    for n_alg = 1:num_algorithms
        rows{n_alg, 1} = algorithms{n_alg};
rows{n_alg, 2} = sprintf('%.5f', knownBestValues(n_func));
rows{n_alg, 3} = sprintf('%.5f', best_feasible_obj(n_alg, n_func));
rows{n_alg, 4} = sprintf('%.5f', avg_feasible_obj(n_alg, n_func));
rows{n_alg, 5} = sprintf('%.5f', std_feasible_obj(n_alg, n_func));
rows{n_alg, 6} = sprintf('%.5f', feasibility_rate(n_alg, n_func));
rows{n_alg, 7} = sprintf('%.5f', avg_speed(n_alg, n_func));
    end

    % Add header row
    header = {'Algorithm', 'KnownBestObj', 'BestFeasibleObj', 'AvgFeasibleObj', 'StdFeasibleObj', 'FeasibilityRate', 'AvgTime'}; % Updated header
    data_to_write = [header; rows];

    writecell(data_to_write, metric_filename, 'Sheet', sheetName);
end

disp(['✅ Metric Results saved to: ', metric_filename]);

%% 📄 Statistical_Results_TopAlgs_<timestamp>.xlsx
statistical_filename = sprintf('Statistical_Results_TopAlgs_%s.xlsx', timestamp);

% --- Sheet: AvgRanks ---
% Recalculate performance ranks for only the top 10 algorithms
performance_ranks_avg_best = rank_performance(best_feasible_obj, knownBestValues);

% Calculate average ranks across problems
avgRanksVec = mean(performance_ranks_avg_best, 2, 'omitnan');

avgRanksTbl = [{'Algorithm', 'AvgRank'}; [algorithms(:), num2cell(avgRanksVec(:))]];
writecell(avgRanksTbl, statistical_filename, 'Sheet', 'AvgRanks'); % ✅ 5. Safe Sheet Names

disp('  Sheet: AvgRanks generated.');

% --- Sheet: Wilcoxon_CTOSO ---
wilcoxon_tbl = wilcoxon_ctoso_vs_others(best_feasible_obj, algorithms);
writetable(wilcoxon_tbl, statistical_filename, 'Sheet', 'Wilcoxon_CTOSO'); % ✅ 5. Safe Sheet Names

disp('  Sheet: Wilcoxon_CTOSO generated.');

% --- Sheet: NemenyiTest ---
nemenyi_tbl = nemenyi_test(best_feasible_obj, algorithms);
writetable(nemenyi_tbl, statistical_filename, 'Sheet', 'NemenyiTest'); % ✅ 5. Safe Sheet Names

disp('  Sheet: NemenyiTest generated.');

% --- Sheet: CriticalDiff ---
k = numel(algorithms);  % number of algorithms
n = size(best_feasible_obj, 2);  % number of problems
alpha = 0.05;
% Re-calculate q_alpha if the number of algorithms changed significantly.
% Using an approximate value for now, precise value depends on k.
% A common value for k=10 (approx) is around 3.029 (from table). Using 3.314 is safer
% if k can be larger, but 3.029 is more accurate for k=10. Let's use 3.029 for k=10.
if k <= 20
    q_alpha_values = [0, 1.960, 2.343, 2.569, 2.728, 2.850, 2.949, 3.029, 3.098, 3.159, 3.214, 3.263, 3.309, 3.351, 3.391, 3.429, 3.464, 3.498, 3.529, 3.559, 3.587]; % for alpha = 0.05 and k=1 to 20
    q_alpha = q_alpha_values(k);
else
     q_alpha = 3.314; % Fallback for k > 20
end

CD = q_alpha * sqrt(k*(k+1)/(6*n));

cdRow = {'k (#Algs)', 'n (#Problems)', 'q_alpha', 'alpha', 'CD'};
cdVals = {k, n, q_alpha, alpha, CD};
writecell([cdRow; cdVals], statistical_filename, 'Sheet', 'CriticalDiff'); % ✅ 5. Safe Sheet Names

disp('  Sheet: CriticalDiff generated.');

disp(['✅ Statistical Results saved to: ', statistical_filename]);


% ✅ 3. Remove All Legacy or Redundant Outputs
% Removed saving to Metric_Results_FEs... and Statiscal_results_FEs...
% Removed Table1, Table2, Table3, Table4 generation.
% Removed raw result sheets, full result dumps, and obsolete summaries.
% Removed generate_filtered_algorithm_table call as filtering is now implicit
% in the selected algorithms list.

% Optional: Auto-format Excel (kept as it is helpful, but could be removed)
try
    e = actxserver('Excel.Application');
    % Use the statistical_filename for formatting as it contains multiple sheets
    wb = e.Workbooks.Open(fullfile(pwd,statistical_filename));
    for s = 1:wb.Sheets.Count
        ws = wb.Sheets.Item(s);
        ws.Rows.Item(1).Font.Bold = true;
        ws.Columns.AutoFit;
    end
    wb.Save;
    wb.Close(false);
    e.Quit;
catch
    warning('Excel formatting skipped. MATLAB might not be able to connect to Excel.');
end

% Additional Plots if plotfcn == 3 (Kept as optional plotting function)
%if plotfcn == 3
if plotfcn == 2
plotBoxplots(avg_feasible_obj, algorithms, engineeringProblemNames);
plotRankHeatmap(best_feasible_obj, algorithms, engineeringProblemNames);
plotCD(avgRanksVec, algorithms, CD);
plotWinCounts(best_feasible_obj, algorithms);

end

%=======================================================================
% Helper Functions (Modified or Kept as needed)
%=======================================================================

function [run_obj, run_feas_obj, run_viol, run_sol, run_time, run_conv] = ...
    run_algorithm(algoName, n_func, D, lb, ub, max_fe, nr, feas_tol, master_seed, num_algs, n_alg, ps)

    % === Initialize outputs ===
    run_obj = NaN(1, nr);
    run_feas_obj = NaN(1, nr);
    run_viol = NaN(1, nr);
    run_sol = cell(1, nr);
    run_time = zeros(1, nr);
    run_conv = NaN(nr, max_fe);

    % === Loop over repetitions ===
    for r = 1:nr
        % Ensure unique seed for each run
        current_seed = master_seed + (n_func-1)*nr*1000 + (n_alg-1)*nr + r; % Modified seed calculation for uniqueness
        rng(current_seed);
        tic;

        % === Run the algorithm ===
        [best_obj, best_sol, conv_trace, ~, final_viol] = ...
            feval(algoName, n_func, D, lb, ub, max_fe, feas_tol, ps, current_seed);

        % === Validation ===
        if isempty(best_obj) || ~isfinite(best_obj) || isnan(best_obj) || ...
           isempty(best_sol) || any(isnan(best_sol)) || any(~isfinite(best_sol))
            warning(['Invalid output from ', algoName, ...
                ' on Problem ', num2str(n_func), ', Run ', num2str(r), ' → Skipping result.']);
            best_obj = NaN;
            best_sol = NaN(1, D);
            conv_trace = NaN(1, max_fe);
            final_viol = Inf;
        end
etime_tmp=toc;
        % === Store results ===
        run_time(r) = etime_tmp;
        run_obj(r) = best_obj;
        run_viol(r) = final_viol;
        run_sol{r} = best_sol;
        run_conv(r,:) = process_convergence_trace(conv_trace, max_fe);

        if final_viol <= feas_tol
            run_feas_obj(r) = best_obj;
        end
    end
end


function conv_trace_fixed = process_convergence_trace(conv_trace, max_fe)
    if isempty(conv_trace)
        conv_trace_fixed = NaN(1, max_fe);
    elseif length(conv_trace) < max_fe
        conv_trace_fixed = [conv_trace repmat(conv_trace(end), 1, max_fe - length(conv_trace))];
    else
        conv_trace_fixed = conv_trace(1:max_fe);
    end
end

function [best_feas, avg_feas, std_feas, median_feas, feas_rate, avg_viol, avg_time, std_time, best_sol] = ...
    process_results(obj, feas_obj, viol, sol, times, feasibility_tolerance, D, knownVal, knownVec)

valid = ~isnan(obj);
feas = viol <= feasibility_tolerance;

if any(feas)
    locs = find(feas);
    % Find the minimum among the feasible objectives
    [best_feas, rel_idx] = min(feas_obj(locs));
    % Get the corresponding solution
    best_sol = sol{locs(rel_idx)};
else
    best_feas = Inf;
    best_sol = NaN(1, D); % Return NaN vector if no feasible solution found
end

% Handle cases where no feasible solutions were found for averages/stds
if isempty(feas_obj(feas))
    avg_feas = NaN;
    std_feas = NaN;
    median_feas = NaN;
else
    avg_feas = mean(feas_obj(feas), 'omitnan');
    std_feas = std(feas_obj(feas), 'omitnan');
    median_feas = median(feas_obj(feas), 'omitnan');
end

feas_rate = 100 * sum(feas) / numel(obj); % Use numel(obj) for total runs
avg_viol = mean(viol, 'omitnan'); % Calculate average violation across all runs (valid or not)
avg_time = mean(times, 'omitnan');
std_time = std(times, 'omitnan');

end


function ranks = rank_performance(avg_obj, knownBest)
    [num_algorithms, fc] = size(avg_obj);
    ranks = NaN(num_algorithms, fc);

    for f = 1:fc
        if abs(knownBest(f)) < 1e-8 % Handle cases where the known optimum is zero
            deviations = abs(avg_obj(:,f) - knownBest(f)); % Use absolute deviation
        else
            % Use relative deviation for non-zero optima
            deviations = abs(avg_obj(:,f) - knownBest(f)) ./ abs(knownBest(f));
        end

        % Handle non-finite deviations (e.g., from Inf or NaN avg_obj)
        deviations(~isfinite(deviations)) = Inf;

        % Tied ranking: smaller deviation is better (rank 1)
        [~, ~, ranks(:,f)] = unique(deviations);
    end
end


function tbl = wilcoxon_ctoso_vs_others(best_feasible_obj, algorithms)
    et_idx = find(strcmp(algorithms, 'CTOSO'));
    % If CTOSO is not in the top 10, skip this test.
    if isempty(et_idx)
        warning('CTOSO is not in the selected top algorithms. Skipping Wilcoxon test.');
        tbl = table({}, {}, {}, {}, 'VariableNames', {'Algorithm1', 'Algorithm2', 'PValue', 'Verdict'});
        return;
    end

    num_algorithms = length(algorithms);

    rows = {};

    for a = 1:num_algorithms
        if a == et_idx
            continue; % skip self
        end
        % Collect paired samples across all problems
        x = best_feasible_obj(et_idx, :);
        y = best_feasible_obj(a, :);

        % Ensure both vectors have data for comparison
        valid_indices = ~isnan(x) & ~isnan(y);
        x_valid = x(valid_indices);
        y_valid = y(valid_indices);

        if numel(x_valid) < 2 % Need at least 2 pairs for signrank
            warning(['Insufficient valid data for Wilcoxon test between CTOSO and ', algorithms{a}, ' → Skipping comparison.']);
            continue;
        end

        [p, h] = signrank(x_valid, y_valid, 'alpha', 0.05);  % Wilcoxon Signed-Rank

        verdict = 'No significant difference';
        if h == 1
            % Check the median of the differences to determine the winner
            if median(x_valid - y_valid) < 0
                verdict = 'CTOSO better';
            else
                verdict = 'Other better';
            end
        end
        rows(end+1,:) = {algorithms{et_idx}, algorithms{a}, p, verdict};
    end

    tbl = cell2table(rows, 'VariableNames', {'Algorithm1', 'Algorithm2', 'PValue', 'Verdict'});
end


function tbl = nemenyi_test(best_feasible_obj, algorithms)
    % Nemenyi post-hoc critical difference test
    fc = size(best_feasible_obj,2);
    num_algorithms = size(best_feasible_obj,1);

    % Rank each problem based on best_feasible_obj
    ranks = zeros(num_algorithms, fc);
    for f = 1:fc
        % Use only finite values for ranking
        current_problem_objs = best_feasible_obj(:,f);
        finite_indices = isfinite(current_problem_objs);

        if sum(finite_indices) < 2 % Need at least two finite values to rank
             ranks(:,f) = NaN; % Cannot rank this problem
             continue;
        end

        [~, idx] = sort(current_problem_objs(finite_indices));

        % Assign ranks only to finite values
        current_ranks = NaN(num_algorithms, 1);
        current_ranks(finite_indices) = tiedrank(current_problem_objs(finite_indices));
        ranks(:,f) = current_ranks;
    end

    % Average ranks, ignoring NaNs (problems that couldn't be ranked)
    avg_ranks = mean(ranks, 2, 'omitnan');

    % Critical Difference (CD) computation
    % Use the number of problems that were actually ranked
    num_ranked_problems = sum(~any(isnan(ranks), 1));

    if num_ranked_problems == 0 || num_algorithms < 2
        warning('Insufficient data to perform Nemenyi test.');
        tbl = table({}, {}, {}, {}, {}, {}, {}, 'VariableNames', ...
        {'Algorithm1','Algorithm2','AvgRank1','AvgRank2','AbsRankDiff','CriticalDifference','Significant'});
        return;
    end


    % Re-calculate q_alpha based on the actual number of algorithms (k)
    k = num_algorithms;
     if k <= 20
        q_alpha_values = [0, 1.960, 2.343, 2.569, 2.728, 2.850, 2.949, 3.029, 3.098, 3.159, 3.214, 3.263, 3.309, 3.351, 3.391, 3.429, 3.464, 3.498, 3.529, 3.559, 3.587]; % for alpha = 0.05 and k=1 to 20
        q_alpha = q_alpha_values(k);
    else
         q_alpha = 3.314; % Fallback for k > 20
    end

    CD = q_alpha * sqrt(k*(k+1)/(6*num_ranked_problems));

    rows = {};
    for i = 1:num_algorithms
        for j = i+1:num_algorithms
            % Only compare if both algorithms have valid average ranks
            if ~isnan(avg_ranks(i)) && ~isnan(avg_ranks(j))
                diff = abs(avg_ranks(i) - avg_ranks(j));
                sig = diff > CD;
                rows(end+1,:) = {algorithms{i}, algorithms{j}, avg_ranks(i), avg_ranks(j), diff, CD, sig};
            else
                 rows(end+1,:) = {algorithms{i}, algorithms{j}, avg_ranks(i), avg_ranks(j), NaN, CD, false}; % Indicate no comparison due to missing data
            end
        end
    end

    tbl = cell2table(rows, 'VariableNames', ...
        {'Algorithm1','Algorithm2','AvgRank1','AvgRank2','AbsRankDiff','CriticalDifference','Significant'});
end

% ✅ 5. Sheet Names Must Be Safe for Excel
function safe_name = sanitize_sheet_name(name)
    % Replace characters not allowed in Excel sheet names with underscores
    safe_name = regexprep(name, '[\\\/\?\*\[\]:]', '_');
    % Ensure name is not longer than 31 characters
    if length(safe_name) > 31
        safe_name = safe_name(1:31);
    end
    % Ensure the name doesn't start or end with an underscore (Excel can be finicky)
     safe_name = regexprep(safe_name, '^_+', ''); % Remove leading underscores
     safe_name = regexprep(safe_name, '_+$', ''); % Remove trailing underscores
     % If after removing underscores it's empty, use a default name
     if isempty(safe_name)
         safe_name = 'Sheet';
     end
end


function plotBoxplots(avg_obj, algorithms, problemNames)
    avg_obj(avg_obj <= 0 | ~isfinite(avg_obj)) = NaN;
    log_avg = log10(avg_obj);

    figure('Name', 'Log Boxplot of Avg Feasible Objectives', 'Position', [100 100 1000 600]);
    hold on;
    boxplot(log_avg', 'Labels', algorithms, 'Whisker', 1.5, 'Symbol', '+', 'Colors', 'k');
    title('Log-Scaled Boxplot of Avg Feasible Objectives', 'FontSize', 18);
    ylabel('log_{10} (Average Feasible Objective)', 'FontSize', 18);
    grid on;

    means = mean(log_avg, 2, 'omitnan');
    plot(1:numel(algorithms), means, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 6);

    ctoso_idx = find(strcmpi(algorithms, 'CTOSO'));
    if ~isempty(ctoso_idx)
        med = median(log_avg(ctoso_idx, :), 'omitnan');
        plot(ctoso_idx, med, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    end

    set(gca, 'FontSize', 18);
    xtickangle(45);
    legend({'Mean', 'CTOSO Median'}, 'Location', 'northeastoutside', 'FontSize', 14);
    hold off;
end

function plotRankHeatmap(obj_matrix, algorithms, problemNames)
    ranks = NaN(size(obj_matrix));
    for p = 1:size(obj_matrix, 2)
        vals = obj_matrix(:, p);
        if all(isnan(vals)), continue; end
        [~, ~, r] = unique(vals, 'sorted');
        ranks(:, p) = r;
    end

    figure('Name', 'Rank-Based Heatmap', 'Position', [100, 100, 1000, 800]);
    imagesc(ranks);
    num_ranks = 10;
    blue_map = [linspace(0.8, 0.1, num_ranks)', linspace(0.9, 0.3, num_ranks)', ones(num_ranks, 1)];
    colormap(blue_map);
    colorbar;
    title('Rank-Based Heatmap of Best Feasible Objectives', 'FontSize', 18);
    xlabel('Problems', 'FontSize', 18);
    ylabel('Algorithms', 'FontSize', 18);
    set(gca, 'XTick', 1:length(problemNames), 'XTickLabel', problemNames, 'FontSize', 18);
    set(gca, 'YTick', 1:length(algorithms), 'YTickLabel', algorithms);
    xtickangle(45);

    max_val = max(ranks(:), [], 'omitnan');
    min_val = min(ranks(:), [], 'omitnan');
    threshold = (max_val + min_val)/2;

    for i = 1:size(ranks, 1)
        for j = 1:size(ranks, 2)
            val = ranks(i, j);
            if isfinite(val)
                txt_color = 'k';
                if val > threshold
                    txt_color = 'w';
                end
                text(j, i, num2str(val), 'HorizontalAlignment', 'center', 'Color', txt_color, 'FontSize', 14);
            end
        end
    end
end

function plotCD(avgRanks, algorithmNames, cd_value)
    [sortedRanks, idx] = sort(avgRanks);
    sortedNames = algorithmNames(idx);

    nAlgs = length(avgRanks);
    figure('Name', 'Critical Difference Plot', 'Position', [100 100 1000 250]);
    hold on;
    ylim([0.3, 0.9]);
    plot([1 nAlgs], [0.6 0.6], 'k', 'LineWidth', 1.5);

    usedRanks = [];
    label_y_positions = ones(nAlgs, 1) * 0.6;

    for i = 1:nAlgs
        rank_i = sortedRanks(i);
        plot(rank_i, 0.6, 'ko', 'MarkerFaceColor', 'k');
        isClose = abs(usedRanks - rank_i) < 0.5;
        if any(isClose)
            offset = 0.1 * (-1)^sum(isClose);
        else
            offset = 0.1;
        end
        label_y_positions(i) = 0.6 + offset;
        usedRanks(end+1) = rank_i;

        text(rank_i, label_y_positions(i), sortedNames{i}, 'HorizontalAlignment', 'center', 'FontSize', 12);
    end

    cd_start = sortedRanks(1);
    cd_end = cd_start + cd_value;
    plot([cd_start cd_end], [0.8 0.8], 'k', 'LineWidth', 2);
    plot([cd_start cd_start], [0.75 0.85], 'k');
    plot([cd_end cd_end], [0.75 0.85], 'k');
    text((cd_start + cd_end) / 2, 0.88, sprintf('CD = %.2f', cd_value), 'HorizontalAlignment', 'center', 'FontSize', 12);

    title('Critical Difference Plot (Friedman + Nemenyi)', 'FontSize', 12);
    xlabel('Average Rank', 'FontSize', 12);
    set(gca, 'YColor', 'none', 'XLim', [min(sortedRanks)-0.5, max(sortedRanks)+0.5], 'XTick', 1:nAlgs, 'FontSize', 12);
    hold off;
end

function plotWinCounts(best_feasible_obj, algorithms)
    if size(best_feasible_obj, 2) == numel(algorithms)
        best_feasible_obj = best_feasible_obj';
    end

    [num_algorithms, num_problems] = size(best_feasible_obj);
    winCounts = zeros(1, num_algorithms);

    for p = 1:num_problems
        col = best_feasible_obj(:, p);
        col(~isfinite(col)) = Inf;
        min_val = min(col);
        winners = find(abs(col - min_val) < 1e-8);
        winCounts(winners) = winCounts(winners) + 1;
    end

    figure('Name', 'Win Count', 'Position', [100 100 800 500]);
    bar(winCounts, 'FaceColor', [0.2 0.5 0.8]);
    set(gca, 'XTick', 1:numel(algorithms), 'XTickLabel', algorithms, 'FontSize', 18);
    xtickangle(45);
    ylabel('Number of Problem Wins', 'FontSize', 18);
    title('Number of Problems Each Algorithm Wins', 'FontSize', 18);
    grid on;

    for i = 1:numel(winCounts)
        text(i, winCounts(i) * 0.5, num2str(winCounts(i)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 14, ...
            'FontWeight', 'bold', ...
            'Color', 'w');
    end

end





function plot_convergence_overall_best(problemName, algorithms, all_run_convergence_data, max_fe, feasibility_tolerance)
    num_algorithms = length(algorithms);
    num_subplots = ceil(num_algorithms / 5);
    if num_subplots == 0; num_subplots = 1; end

    base_height = 300 * num_subplots;
    figure_size = max(900, base_height);
    figure('Name', sprintf('Convergence (Best Overall Feasible): %s', problemName), ...
           'Position', [100 10 figure_size figure_size]);

    colors = lines(num_algorithms);
    markers = {'o', '*', 'x', '+', 's', 'd', '^', 'v', '.', 'p', 'h'};
    line_styles = {'-', '--', ':', '-.'};  % Added line styles

    % === Custom x-axis limits per problem (xlim and xticks)
    custom_xlims = [1000, 1000, 25, 2000, 1000, 2000, 100, 50, 3000, 1000, 500, 1000];
    problem_list = {
        'Speed Reducer';
        'Tension/Compression Spring';
        'Pressure Vessel Design';
        'Welded Beam Design';
        'Himmelblau''s Beam';
        'Cantilever Beam';
        'Tubular Column';
        'Piston Lever Design';
        'Car Side Impact';
        'Corrugated Bulkhead';
        'Three-Bar Truss Design';
        'Reinforced Concrete Beam';
    };

    % Robust name match
    problem_idx = find(strcmpi(strtrim(problemName), strtrim(problem_list)));
    if isempty(problem_idx)
        error('Unknown problem name: %s', problemName);
    end

    % Override max_fe from custom list
    max_fe = custom_xlims(problem_idx);
    marker_interval = max(1, floor(max_fe / 25));

    for s = 1:num_subplots
        subplot(num_subplots, 1, s);
        hold on; grid on;
        set(gca, 'FontSize', 20);

        start_idx = (s-1)*5 + 1;
        end_idx = min(s*5, num_algorithms);
        current_algorithms = algorithms(start_idx:end_idx);
        current_convergence_data = all_run_convergence_data(start_idx:end_idx);

        for i = 1:length(current_algorithms)
            n_alg_global = start_idx + i - 1;
            run_convergence = current_convergence_data{i};

            if ~isempty(run_convergence) && size(run_convergence, 1) > 0
                best_overall_feasible = NaN(1, max_fe);
                min_so_far = Inf(1, size(run_convergence, 1));

                for eval = 1:max_fe
                    current_eval_values = run_convergence(:, eval);
                    update_indices = ~isnan(current_eval_values) & (current_eval_values < min_so_far');
                    min_so_far(update_indices') = current_eval_values(update_indices);
                    best_overall_feasible(eval) = median(min_so_far, 'omitnan');
                end

                marker_symbol = markers{mod(n_alg_global - 1, length(markers)) + 1};
                line_style = line_styles{mod(n_alg_global - 1, length(line_styles)) + 1};
                x_vals = 1:max_fe;
                plot(x_vals, best_overall_feasible, ...
                    'Color', colors(n_alg_global, :), ...
                    'LineStyle', line_style, ...
                    'LineWidth', 2.5, ...
                    'Marker', marker_symbol, ...
                    'MarkerIndices', 1:marker_interval:max_fe);
            end
        end

        xlabel('Function Evaluations', 'FontSize', 20);
        ylabel('Median Feas. Best', 'FontSize', 20);

        xlim([1, max_fe]);
        xticks(linspace(1, max_fe, 5));
        xtickformat('%d');

        if num_subplots > 1
            title(sprintf('%s - Algorithms %d to %d', problemName, start_idx, end_idx), 'FontSize', 20);
        else
            title(sprintf('Convergence (Best Overall Feasible): %s - All Algorithms', problemName), 'FontSize', 20);
        end

        legend(current_algorithms, 'Interpreter', 'none', 'Location', 'best', 'FontSize', 20);
        hold off;
    end
end
