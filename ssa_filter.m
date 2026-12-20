function y_rec = ssa_filter(y, L, comp_idx)
% ssa_filter: Perform Singular Spectrum Analysis (SSA) reconstruction on 1D signal y
%   y        : 1D vector of length N
%   L        : embedding window length (ideally near one full oscillation period)
%   comp_idx : vector of singular component indices to retain (e.g., 1:6 or 1:2)

y = y(:);
N = length(y);

% Boundary check for window length L
if N < 2
    error('Input signal y must contain at least 2 samples.');
end
L = max(1, min(round(L), N));
K = N - L + 1;

% Step 1: Embedding (build L x K trajectory matrix)
X = zeros(L, K);
for j = 1:K
    X(:, j) = y(j:j+L-1);
end

% Step 2: Singular Value Decomposition (SVD)
[U, S, V] = svd(X, 'econ');

% Boundary check for component indices
max_rank = min(size(S));
comp_idx = unique(round(comp_idx(:)'), 'stable');
comp_idx = comp_idx(comp_idx >= 1 & comp_idx <= max_rank);
if isempty(comp_idx)
    warning('ssa_filter:NoValidComponents', ...
        'No valid indices in comp_idx (valid range: 1 to %d). Returning zeros.', max_rank);
    y_rec = zeros(N, 1);
    return;
end

% Step 3: Grouping & rank-1 matrix reconstruction
X_rec = zeros(L, K);
for idx = comp_idx
    X_rec = X_rec + S(idx, idx) * (U(:, idx) * V(:, idx)');
end

% Step 4: Diagonal averaging (hankelization back to 1D series)
y_rec = zeros(N, 1);
for k = 1:N
    i_min = max(1, k - K + 1);
    i_max = min(L, k);
    sum_val = 0;
    count = 0;
    for i = i_min:i_max
        j = k - i + 1;
        sum_val = sum_val + X_rec(i, j);
        count = count + 1;
    end
    y_rec(k) = sum_val / count;
end
end