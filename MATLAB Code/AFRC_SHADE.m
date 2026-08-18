function [Best_score, Best_pos, Optimization_curve] = ...
    AFRC_SHADE(Search, MaxFEs, lowerbound, upperbound, dimension, fitness)
% AFRC-SHADE: Weighted Augmented Forman-Ricci-Curvature-Guided SHADE
%
% FEs-based stopping condition.
%
% Inputs:
%   Search      - Population size
%   MaxFEs      - Maximum number of fitness evaluations
%   lowerbound  - Lower search bound
%   upperbound  - Upper search bound
%   dimension   - Problem dimension
%   fitness     - Fitness function handle
%
% Outputs:
%   Best_score         - Best fitness value
%   Best_pos           - Best solution
%   Optimization_curve - Best value after every fitness evaluation

if isscalar(lowerbound)
    lowerbound = lowerbound .* ones(1, dimension);
end

if isscalar(upperbound)
    upperbound = upperbound .* ones(1, dimension);
end

lb = lowerbound;
ub = upperbound;

%% Parameter settings
N = Search;

% A complete initial population must be evaluated.
if MaxFEs < N
    error('MaxFEs must be greater than or equal to the population size.');
end

H = 6;

p_min = 2 / N;
p_max = 0.20;

arc_rate = 2.0;
Archive_max_size = round(arc_rate * N);
Archive = [];

% Same value as the iteration-based version.
K = min(10, N - 1);

rho_B = 0.5;
rho_P = 0.5;

lambda = 0.20;
F_min = 0.10;

eps_val = 1e-12;

%% Eq. (9): population initialization
Population = initialization(N, dimension, ub, lb);

%% Function-evaluation counter
FEs = 0;

%% Best-so-far curve for every function evaluation
Optimization_curve = zeros(1, MaxFEs);

Best_score = inf;
Best_pos = zeros(1, dimension);

%% Eq. (10): initial population fitness evaluation
Fitness = zeros(N, 1);

for i = 1:N

    Fitness(i) = fitness(Population(i, :));
    FEs = FEs + 1;

    if Fitness(i) < Best_score
        Best_score = Fitness(i);
        Best_pos = Population(i, :);
    end

    Optimization_curve(FEs) = Best_score;
end

%% SHADE memories
M_F  = 0.5 .* ones(1, H);
M_CR = 0.5 .* ones(1, H);
memory_pos = 1;

%% Main loop: FEs-based stopping condition
while FEs < MaxFEs

    %% Eq. (11)-(24): curvature-guided structural signal
    S_kappa = compute_WAFRC_structural_signal( ...
        Population, Fitness, lb, ub, K, rho_B, rho_P, eps_val);

    [~, sorted_idx] = sort(Fitness, 'ascend');

    S_F = [];
    S_CR = [];
    S_df = [];

    NewPopulation = Population;
    NewFitness = Fitness;

    for i = 1:N

        % Stop before exceeding the function-evaluation budget.
        if FEs >= MaxFEs
            break;
        end

        %% SHADE sampling: F_i^0 and CR_i
        r = randi(H);

        F0 = M_F(r) + 0.1 * tan(pi * (rand - 0.5));

        while F0 <= 0
            F0 = M_F(r) + 0.1 * tan(pi * (rand - 0.5));
        end

        if F0 > 1
            F0 = 1;
        end

        CR = M_CR(r) + 0.1 * randn;
        CR = min(1, max(0, CR));

        %% Eq. (25): curvature-guided scale factor
        Fk = F0 * (1 + lambda * S_kappa(i));
        Fk = min(1, max(F_min, Fk));

        %% Eq. (27): pbest pool size
        p = p_min + rand * (p_max - p_min);
        p_num = max(round(p * N), 2);

        pbest_pool = sorted_idx(1:p_num);
        pbest_idx = pbest_pool(randi(numel(pbest_pool)));
        X_pbest = Population(pbest_idx, :);

        %% Select X_r1
        r1 = randi(N);

        while r1 == i
            r1 = randi(N);
        end

        X_r1 = Population(r1, :);

        %% Select X_r2 from population and archive
        PopArc = [Population; Archive];
        total_PA = size(PopArc, 1);

        r2 = randi(total_PA);

        while r2 <= N && (r2 == i || r2 == r1)
            r2 = randi(total_PA);
        end

        X_r2 = PopArc(r2, :);

        %% Eq. (26): current-to-pbest/1 mutation
        Vi = Population(i, :) ...
            + Fk .* (X_pbest - Population(i, :)) ...
            + Fk .* (X_r1 - X_r2);

        %% Eq. (28): midpoint boundary repair
        Vi = boundary_repair_midpoint( ...
            Vi, Population(i, :), lb, ub);

        %% Eq. (29): binomial crossover
        Ui = Population(i, :);
        jrand = randi(dimension);

        for d = 1:dimension

            if rand <= CR || d == jrand
                Ui(d) = Vi(d);
            end
        end

        %% Trial-solution fitness evaluation
        Ui_fit = fitness(Ui);
        FEs = FEs + 1;

        %% Update the global best after this evaluation
        if Ui_fit < Best_score
            Best_score = Ui_fit;
            Best_pos = Ui;
        end

        %% Record best-so-far after every evaluation
        Optimization_curve(FEs) = Best_score;

        %% Eq. (30): greedy selection
        if Ui_fit <= Fitness(i)

            NewPopulation(i, :) = Ui;
            NewFitness(i) = Ui_fit;

            Archive = [Archive; Population(i, :)];

            %% Eq. (31): fitness improvement
            delta_f = abs(Fitness(i) - Ui_fit);

            S_F = [S_F; Fk];
            S_CR = [S_CR; CR];
            S_df = [S_df; delta_f];
        end
    end

    Population = NewPopulation;
    Fitness = NewFitness;

    %% Archive size: |A^t| <= alpha*N
    if size(Archive, 1) > Archive_max_size

        idx = randperm(size(Archive, 1));
        Archive = Archive(idx(1:Archive_max_size), :);
    end

    %% Eq. (32)-(34): SHADE memory update
    if ~isempty(S_F)

        if sum(S_df) == 0
            w = ones(size(S_df)) ./ numel(S_df);
        else
            w = S_df ./ (sum(S_df) + eps_val);
        end

        M_F(memory_pos) = ...
            sum(w .* (S_F .^ 2)) / ...
            (sum(w .* S_F) + eps_val);

        M_CR(memory_pos) = sum(w .* S_CR);

        memory_pos = memory_pos + 1;

        if memory_pos > H
            memory_pos = 1;
        end
    end

    %% Same generation-level best check as the iteration version
    [current_best, best_idx] = min(Fitness);

    if current_best < Best_score
        Best_score = current_best;
        Best_pos = Population(best_idx, :);
    end
end

end

%% Eq. (9): population initialization
function Population = initialization(N, dimension, ub, lb)

Population = zeros(N, dimension);

for i = 1:N
    Population(i, :) = ...
        lb + rand(1, dimension) .* (ub - lb);
end

end

%% Eq. (11)-(24): structural signal
function S_kappa = compute_WAFRC_structural_signal( ...
    Population, Fitness, lb, ub, K, rho_B, rho_P, eps_val)

N = size(Population, 1);

%% Eq. (11): normalized population
Z = (Population - lb) ./ (ub - lb + eps_val);

%% Eq. (12): pairwise distance
Dist = pairwise_distance(Z);

%% Eq. (13): symmetric KNN graph
Adj = build_symmetric_knn_graph(Dist, K);

%% Weighted augmented Forman-Ricci curvature
Kappa = compute_weighted_augmented_forman_ricci_curvature( ...
    Adj, eps_val);

%% Eq. (18)-(19): node-level indicators
P_core = zeros(N, 1);
B_bridge = zeros(N, 1);

for i = 1:N

    neigh_i = find( ...
        Adj(i, :) > 0 & isfinite(Adj(i, :)));

    curv_vals = Kappa(i, neigh_i);
    curv_vals = curv_vals(~isnan(curv_vals));

    if isempty(curv_vals)

        P_core(i) = 0;
        B_bridge(i) = 0;

    else

        P_core(i) = mean(max(0, curv_vals));
        B_bridge(i) = mean(max(0, -curv_vals));
    end
end

%% Eq. (21)-(22): percentile normalization
P_hat = robust_percentile_normalize(P_core, eps_val);
B_hat = robust_percentile_normalize(B_bridge, eps_val);

%% Eq. (20): fitness quality
[~, sorted_idx] = sort(Fitness, 'ascend');

rank_val = zeros(N, 1);

for r = 1:N
    rank_val(sorted_idx(r)) = r;
end

if N == 1
    Q = ones(N, 1);
else
    Q = 1 - (rank_val - 1) ./ (N - 1);
end

%% Eq. (23): raw structural signal
S_raw = rho_B .* B_hat ...
    + rho_P .* (1 - 2 .* Q) .* P_hat;

%% Eq. (24): clipped structural signal
S_kappa = min(1, max(-1, S_raw));

end

%% Weighted augmented Forman-Ricci curvature with triangle faces
function Kappa = compute_weighted_augmented_forman_ricci_curvature( ...
    Adj, eps_val)

N = size(Adj, 1);
Kappa = NaN(N, N);

A = (Adj > 0) & isfinite(Adj);

%% Eq. (14)-(15): edge weights
W = zeros(N, N);
edgeMask = A;

if any(edgeMask(:))

    simVals = 1 ./ (Adj(edgeMask) + eps_val);
    maxSim = max(simVals);

    W(edgeMask) = simVals ./ (maxSim + eps_val);
end

nodeWeight = ones(N, 1);
triangleFaceWeight = 1;

%% Base weighted FRC plus the contribution of every triangle face
for i = 1:N

    neigh_i_all = find(A(i, :));

    for jj = 1:numel(neigh_i_all)

        j = neigh_i_all(jj);

        if j <= i
            continue;
        end

        we = W(i, j);

        if we <= eps_val

            kappa_ij = 0;
            Kappa(i, j) = kappa_ij;
            Kappa(j, i) = kappa_ij;
            continue;
        end

        wi = nodeWeight(i);
        wj = nodeWeight(j);

        neigh_i = neigh_i_all(neigh_i_all ~= j);

        sum_i = 0;

        for neighbor_pos = 1:numel(neigh_i)

            m = neigh_i(neighbor_pos);

            wei = W(i, m);

            if wei > eps_val
                sum_i = sum_i ...
                    + wi / sqrt(we * wei + eps_val);
            end
        end

        neigh_j_all = find(A(j, :));
        neigh_j = neigh_j_all(neigh_j_all ~= i);

        sum_j = 0;

        for neighbor_pos = 1:numel(neigh_j)

            m = neigh_j(neighbor_pos);

            wej = W(j, m);

            if wej > eps_val
                sum_j = sum_j ...
                    + wj / sqrt(we * wej + eps_val);
            end
        end

        base_frc = we * ( ...
            (wi / (we + eps_val)) + ...
            (wj / (we + eps_val)) - ...
            sum_i - ...
            sum_j);

        % Each common neighbor m defines the triangle face (i,j,m).
        % The correction adds the face contribution and restores the two
        % incident-edge terms that are no longer parallel to e once the
        % triangular face is included in the cell complex.
        common_neighbors = intersect(neigh_i, neigh_j);
        triangle_correction = 0;

        for common_pos = 1:numel(common_neighbors)

            m = common_neighbors(common_pos);

            wei = W(i, m);
            wej = W(j, m);

            if wei > eps_val && wej > eps_val
                triangle_correction = triangle_correction ...
                    + (we * we) / ...
                    (triangleFaceWeight + eps_val) ...
                    + we * wi / sqrt(we * wei + eps_val) ...
                    + we * wj / sqrt(we * wej + eps_val);
            end
        end

        kappa_ij = base_frc + triangle_correction;

        Kappa(i, j) = kappa_ij;
        Kappa(j, i) = kappa_ij;
    end
end

end

%% Eq. (12): pairwise Euclidean distance
function Dist = pairwise_distance(X)

N = size(X, 1);
Dist = zeros(N, N);

for i = 1:N

    for j = i+1:N

        d = sqrt(sum((X(i, :) - X(j, :)) .^ 2));

        Dist(i, j) = d;
        Dist(j, i) = d;
    end
end

end

%% Eq. (13): symmetric KNN graph
function Adj = build_symmetric_knn_graph(Dist, K)

N = size(Dist, 1);
Adj = inf(N, N);

for i = 1:N
    Adj(i, i) = 0;
end

for i = 1:N

    [~, idx] = sort(Dist(i, :), 'ascend');

    idx(idx == i) = [];

    neigh = idx(1:min(K, numel(idx)));

    for jj = 1:numel(neigh)

        j = neigh(jj);

        Adj(i, j) = Dist(i, j);
        Adj(j, i) = Dist(i, j);
    end
end

end

%% Eq. (21)-(22): percentile normalization
function x_hat = robust_percentile_normalize(x, eps_val)

x = x(:);

q10 = percentile_value(x, 10);
q90 = percentile_value(x, 90);

if (q90 - q10) < eps_val

    x_hat = zeros(size(x));

else

    x_hat = (x - q10) ./ ...
        (q90 - q10 + eps_val);

    x_hat = min(1, max(0, x_hat));
end

end

%% Percentile value
function q = percentile_value(x, p)

x = sort(x(:));
n = numel(x);

if n == 1
    q = x(1);
    return;
end

pos = 1 + (p / 100) * (n - 1);

lower = floor(pos);
upper = ceil(pos);

if lower == upper

    q = x(lower);

else

    weight = pos - lower;

    q = (1 - weight) * x(lower) ...
        + weight * x(upper);
end

end

%% Eq. (28): midpoint boundary repair
function X = boundary_repair_midpoint(X, Parent, lb, ub)

for d = 1:numel(X)

    if X(d) < lb(d)

        X(d) = (Parent(d) + lb(d)) / 2;

    elseif X(d) > ub(d)

        X(d) = (Parent(d) + ub(d)) / 2;
    end
end

end
