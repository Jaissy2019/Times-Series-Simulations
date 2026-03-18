% =========================================================================
% Directed Firm Network: Node Removals (Averages, Variance, Export & Error Bars)
% =========================================================================
clear; clc; close all;

% =========================================================================
% 1. Initialize Parameters
% =========================================================================
N = 1000;                      % Number of firms (nodes)
remove_pcts = [0.01, 0.02, 0.04]; % Array of removal percentages to test
K = 100;                       % Number of simulations per matrix/percentage
M = 20;                        % Number of distinct adjacency matrices
p_conn = 0.05;                 % Probability of connection between any two firms

R = length(remove_pcts);

% Preallocate arrays to store the results
lambda2_orig = zeros(M, 1);
avg_lambda2_hat = zeros(M, R); 
std_lambda2_hat = zeros(M, R); 
all_sims_raw = zeros(M, K, R); % 3D array to hold every single simulation value

fprintf('Starting simulation across %d matrices...\n', M);
fprintf('Testing removal percentages: 1%%, 2%%, 4%% with %d simulations each.\n\n', K);

% =========================================================================
% 2. Main Nested Loops
% =========================================================================
for m = 1:M
    % Step 1: Generate a single baseline Directed Adjacency Matrix
    A = double(rand(N, N) < p_conn);
    A(1:N+1:end) = 0; % Remove self-loops
    
    % Step 2: Compute baseline lambda2
    lambda2_orig(m) = get_second_eigenvalue(A);
    
    % Step 3: Test each removal percentage on this same matrix
    for r = 1:R
        num_keep = round(N * (1 - remove_pcts(r)));
        temp_sims = zeros(1, K); % Temporary array for the K simulations
        
        for k = 1:K            % Slice the matrix randomly
            keep_idx = randperm(N, num_keep);
            A_sub = A(keep_idx, keep_idx);
            
            % Compute updated lambda2^
            temp_sims(k) = get_second_eigenvalue(A_sub);
        end
        
        % Store the raw K simulations, their average, and standard deviation
        all_sims_raw(m, :, r) = temp_sims;
        avg_lambda2_hat(m, r) = mean(temp_sims);
        std_lambda2_hat(m, r) = std(temp_sims);
    end
end

fprintf('Simulation complete. Generating tables, plots, and files...\n\n');

% =========================================================================
% 3. Console Table Output
% =========================================================================
Matrix_ID = (1:M)';

% Create a clean table incorporating both mean and standard deviation
Results_Table = table(Matrix_ID, lambda2_orig, ...
    avg_lambda2_hat(:, 1), std_lambda2_hat(:, 1), ...
    avg_lambda2_hat(:, 2), std_lambda2_hat(:, 2), ...
    avg_lambda2_hat(:, 3), std_lambda2_hat(:, 3), ...
    'VariableNames', {'Matrix_ID', 'Original_Lambda2', ...
                      'Avg_10pct', 'Std_10pct', ...
                      'Avg_20pct', 'Std_20pct', ...
                      'Avg_30pct', 'Std_30pct'});

disp('--- Summary: Average and Std Dev of \lambda_2\^ ---');
disp(Results_Table);

% =========================================================================
% 4. File Export (Summary and Raw Data)
% =========================================================================
disp('Exporting data to Excel files...');

% Export 1: The Summary Table (Averages and Std Devs)
writetable(Results_Table, 'Varying_Removals_Summary.xlsx');

% Export 2: The Raw Data (100 simulations organized into tabs by percentage)
sim_col_names = arrayfun(@(x) sprintf('Sim_%d', x), 1:K, 'UniformOutput', false);
all_col_names = ['Matrix_ID', 'Original_Lambda2', sim_col_names];

for r = 1:R
    % Flatten the 3D matrix slice into a 2D table for export
    Flat_Data = [Matrix_ID, lambda2_orig, all_sims_raw(:, :, r)];
    Flat_Table = array2table(Flat_Data, 'VariableNames', all_col_names);
    
    % Define the sheet name (e.g., 'Raw_Data_10_pct')
    sheet_name = sprintf('Raw_Data_%d_pct', remove_pcts(r)*100);
    
    % Write to specific sheet in the Excel file
    writetable(Flat_Table, 'Varying_Removals_RawData.xlsx', 'Sheet', sheet_name);
end

disp('Export complete! Check your folder for Summary and RawData .xlsx files.');

% =========================================================================
% 5. Plotting (Updated with Error Bars)
% =========================================================================
figure('Name', 'Eigenvalue Variation by Removal %', 'Position', [150, 150, 800, 600]);
hold on; grid on;

colors = {'b', 'g', 'm'}; % Blue=10%, Green=20%, Magenta=30%
markers = {'o', 's', '^'}; % Circle=10%, Square=20%, Triangle=30%

for r = 1:R
    % Replace scatter with errorbar to show standard deviations vertically
    errorbar(lambda2_orig, avg_lambda2_hat(:, r), std_lambda2_hat(:, r), ...
        markers{r}, 'Color', colors{r}, 'MarkerEdgeColor', colors{r}, ...
        'MarkerFaceColor', colors{r}, 'MarkerSize', 7, ...
        'LineWidth', 1.2, 'CapSize', 5, 'LineStyle', 'none', ...
        'DisplayName', sprintf('Avg \\lambda_2\\^ \\pm 1\\sigma (%.0f%% removed)', remove_pcts(r)*100));
end

% Expand reference line to account for the lowest/highest error bar whiskers
ref_min = min([lambda2_orig; avg_lambda2_hat(:) - std_lambda2_hat(:)]);
ref_max = max([lambda2_orig; avg_lambda2_hat(:) + std_lambda2_hat(:)]);
plot([ref_min, ref_max], [ref_min, ref_max], 'r--', 'LineWidth', 1.5, ...
    'DisplayName', 'Original Baseline (y = x)');

xlabel('Original \lambda_2', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Simulated \lambda_2\^', 'FontSize', 12, 'FontWeight', 'bold');
title('Impact of Node Removal Severity on \lambda_2 with \pm 1\sigma', 'FontSize', 14);
legend('Location', 'best', 'FontSize', 10);
hold off;

% =========================================================================
% Helper Function
% =========================================================================
function val = get_second_eigenvalue(A)
    row_sums = sum(A, 2);
    row_sums(row_sums == 0) = 1;
    P = A ./ row_sums;
    evals = eig(P);
    [~, sort_idx] = sort(abs(evals), 'descend');
    sorted_evals = evals(sort_idx);
    
    if length(sorted_evals) > 1
        val = real(sorted_evals(2));
    else
        val = 0;
    end
end