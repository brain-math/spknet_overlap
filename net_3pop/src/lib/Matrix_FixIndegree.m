% function that generates connection matrix of size <N1 N2>
% with fixed indegree <K2> with weight <J>

% Old code by Xinruo
function matrix = Matrix_FixIndegree(N1,N2,K2,J)
% return a matrix of (N1, N2), every row has K2 nonzero elements = J
matrix = zeros(N1,N2);

  for k = 1:N1
    idx = randsample(N2,K2);
    matrix(k,idx) = J;
  end

end


%{
% New code based on Sonnet 3.6
function matrix = Matrix_FixIndegree(N1, N2, K2, J)
    % Generates connection matrix with fixed in-degree
    % Parameters:
    %   N1: number of presynaptic neurons
    %   N2: number of postsynaptic neurons
    %   K2: fixed in-degree (inputs per neuron)
    %   J:  connection weight
    
    % Preallocate the full matrix
    matrix = zeros(N1, N2);
    
    % Option 1: Vectorized version for moderate-sized networks
    % Generate all random indices at once
    idx = zeros(N1, K2);
    for k = 1:N1
        idx(k,:) = randsample(N2, K2);
    end
    
    % Set all connections at once using linear indexing
    linear_idx = sub2ind([N1, N2], ...
                        repmat((1:N1)', 1, K2), idx);
    matrix(linear_idx) = J;
    
    % Option 2: Simple loop version (might be faster for very large networks)
    % matrix = zeros(N1, N2);
    % for k = 1:N1
    %     idx = randsample(N2, K2);
    %     matrix(k,idx) = J;
    % end
end
%}